# R-120: translated hypergraph rank, petal capacity, and projective-cycle obstruction

## 0. Verdict

This branch treats all translates of all selected shapes as one
one-dimensional uniform hypergraph.  There is a rate-free cross-scale
consequence, but its sign is opposite to an entropy-production argument.

Let one role be aligned at a common anchor and let `P_j` be the other
`r-1` sites of the `j`th shape.  After thinning, the petals can be made
pairwise disjoint and arbitrarily far apart, with no hypothesis on the
growth of the shape diameters.  If every row carries at least `tau` nats of
pure information between its anchor and its petal, then

```text
TC(P_1,...,P_M) >= M tau-H(X_0).                       (0.1)
```

More precisely, there is an exact identity with a nonnegative conditional
total-correlation term; see (2.3).  Thus infinitely many scales really do
force a linear cross-scale invariant.  What they force is dependence among
the **remote blocks**, not entropy and not a two-site dependence.  The
chain-rule form of (0.1) says that a positive fraction of the petals carry
positive conditional mutual information with the preceding petals.

This distinction is sharp.  For `n=2^d-1` there is a cyclic stationary
binary model based on the lines of `F_2^d` with

```text
|E|=n(n-1)/6,
dim(cycle space)=|E|-(n-d),                            (0.2)
```

and `(n-1)/2` disjoint petals at each anchor.  Every distinct coordinate
pair is exactly independent, every line has the same prescribed soft
triple coefficient `rho`, all line syndromes are one latent sign, and the
entropy of the complete `n`-name is only

```text
d+h_2((1+rho)/2)=O(log n).                            (0.3)
```

For `rho=1` this is a representable binary matroid with quadratically many
three-circuits and no two-circuit.  Circuit elimination produces larger
circuits instead of parallel points.  The same model has a Singer-cycle
enumeration by translated one-dimensional shapes, and all but `O(L)` of
the anchored shapes have cyclic gap at least `L`.  It therefore defeats
cycle-space density, edge/vertex ratio, Shearer amplification, matroid
elimination, and entropy per independent syndrome simultaneously.  It is
finite and nonmixing, so it is an audit model, not a counterexample to the
target.

There is one useful soft descent theorem.  If cross-scale redundancy can be
localized to an approximate Laurent relation whose binomial certificate has
cost `K`, then relation error `eta` gives an endpoint error at most `K eta`.
Consequently `K eta<1/2` uniformly produces a remote two-point coefficient
and contradicts mixing.  Generic entropy predictability gives a function of
many preceding syndromes, not such a bounded-cost Laurent relation.

The exact unresolved step is therefore origin-sensitive:

> In one fixed mixing zero-entropy process, turn the linear petal total
> correlation in (0.1), or the vanishing translated-syndrome innovation
> rate, into a two-syndrome approximate functional equation whose
> binomial-certificate cost times its error stays below `1/2`.

The projective cycles show that this is false for stage-dependent finite
recurrences; low-temperature Gibbs chains show that every finite family can
be mixing with arbitrarily small positive entropy; polynomial phases show
that a common zero-entropy completion can store the compatibility in an
eigenphase; and sparse sequence entropy shows that information linear in
the number of chosen scales need have zero density in the integer orbit.

Write

```text
H_2(p)=-p log p-(1-p)log(1-p),       h_2(p)=H_2(p)/log 2.   (0.4)
```

All unmarked entropies use natural logarithms.  The projective theorem in
Section 4 explicitly uses bits.

## 1. Stationary shapes and a rate-free petal extraction

Let `X=(X_t)_(t in Z)` be stationary on a finite alphabet `A`, with
one-site law `pi`.  Let

```text
F_m={a_(m,0),...,a_(m,r-1)} subset Z,
gap(F_m)=min_(i!=j)|a_(m,i)-a_(m,j)| -> infinity.      (1.1)
```

After passing to one of finitely many role orderings and translating every
shape, take `a_(m,0)=0` and put

```text
P_m=F_m\{0}.                                          (1.2)
```

The word `petal` below refers to the random vector `X_(P_m)`, not just to
the set `P_m`.

### Lemma 1.1 (arbitrarily separated anchored petals)

There is a subsequence `(m_j)` such that the sets `P_(m_j)` are pairwise
disjoint.  More strongly, for any prescribed numbers `L_j -> infinity`,
the subsequence can be chosen recursively so that

```text
dist(P_(m_j), {0} union union_(i<j)P_(m_i)) >= L_j.   (1.3)
```

The internal gaps in `P_(m_j)` can simultaneously be required to exceed
`L_j`.

**Proof.**  Every element of `P_m` has modulus at least `gap(F_m)`.  Hence,
for every fixed finite set `Q subset Z`,

```text
dist(P_m,Q)->infinity.                                (1.4)
```

At the `j`th step apply (1.4) to the finite union of the previously selected
petals and the anchor, and also require `gap(F_m)>=L_j`.  This proves (1.3)
and the internal-gap assertion.  QED.

This elementary thinning is important.  Superlacunarity creates no
obstruction to a finite anchored star; it only makes the diameter of the
star uncontrollable as a function of its number of petals.

## 2. The anchored-petal information identity

For finite random vectors `B_1,...,B_M`, define block total correlation by

```text
TC(B_1,...,B_M)=sum_j H(B_j)-H(B_1,...,B_M),          (2.1)

TC(B_1,...,B_M|A)
 =sum_j H(B_j|A)-H(B_1,...,B_M|A).                    (2.2)
```

Conditional total correlation is nonnegative by conditional
subadditivity.

### Theorem 2.1 (exact petal-capacity identity)

For arbitrary finite random vectors `A,B_1,...,B_M`,

```text
TC(B_1,...,B_M)
 =TC(B_1,...,B_M|A)
   +sum_(j=1)^M I(A;B_j)-I(A;B_1,...,B_M).            (2.3)
```

Consequently, if `I(A;B_j)>=tau_j`, then

```text
TC(B_1,...,B_M)>=sum_j tau_j-H(A).                    (2.4)
```

Equivalently, in any ordering,

```text
sum_(j=2)^M I(B_j;B_1,...,B_(j-1))
 >=sum_j tau_j-H(A).                                  (2.5)
```

If `H(B_j)<=L` and every `tau_j>=tau`, then, apart from the first term, at
least

```text
[M tau/2-H(A)]/(L-tau/2)                              (2.6)
```

indices have
`I(B_j;B_1,...,B_(j-1))>=tau/2`, whenever the numerator is positive.

**Proof.**  Subtract (2.2) from (2.1).  The result is

```text
sum_j I(A;B_j)-I(A;B_1,...,B_M),                      (2.7)
```

which proves (2.3).  Use conditional total correlation at least zero and
`I(A;B_1,...,B_M)<=H(A)` for (2.4).  The chain rule for total correlation
gives (2.5).  Each summand in (2.5) is at most `H(B_j)<=L`; if `k` of them
are at least `tau/2`, their sum is at most
`kL+(M-k)tau/2`.  Comparing with (2.4) gives (2.6).  QED.

### 2.1 Application to a persistent pure row

For one row `(A,Z_1,...,Z_(r-1))`,

```text
TC(A,Z_1,...,Z_(r-1))
 =TC(Z_1,...,Z_(r-1))+I(A;Z_1,...,Z_(r-1)).           (2.8)
```

If every proper marginal is product, the first term on the right is zero.
Thus a pure row of total correlation `tau` satisfies

```text
I(A;Z_1,...,Z_(r-1))=tau.                             (2.9)
```

The statement is robust.  On a fixed finite alphabet, total correlation
and mutual information are uniformly continuous in total variation.  If
the proper row laws converge to products and the full-row total
correlations have lower limit `tau>0`, then the anchored petal informations
have lower limit `tau`.

Apply Lemma 1.1 and Theorem 2.1 with

```text
A=X_0,             B_j=X_(P_(m_j)).                  (2.10)
```

After deleting a finite prefix, for every `epsilon>0`,

```text
TC(X_(P_(m_1)),...,X_(P_(m_M)))
 >=M(tau-epsilon)-H(pi).                              (2.11)
```

This is independent of all diameters and all growth rates.  Ordinary
twofold mixing permits the individual sites in the selected petals to have
arbitrarily small pair mutual information.  Formula (2.11) then says that
the dependence has escalated to large remote coalitions.  It gives the
entropy **upper** bound

```text
H(B_1,...,B_M)
 <=sum_j H(B_j)-M(tau-epsilon)+H(pi),                 (2.12)
```

so it cannot by itself imply positive KS entropy.

### 2.2 Exact soft-star model

The direction of (2.11) is not a proof artifact.  Let `lambda` be any pure
row law on `(A,B)` with anchor marginal `pi`, petal marginal product, and
`I(A;B)=tau`.  Sample `A`, and conditionally on `A` sample
`B_1,B_2,...` independently from the row kernel `lambda(dB|A)`.  Then every
anchored row has law `lambda`, and

```text
TC(B_1,...,B_M)
 =M tau-I(A;B_1,...,B_M).                             (2.13)
```

Thus (2.4) is attained up to at most `H(A)`.  Moreover, any selection which
omits at least one scalar coordinate from every petal is product: each such
proper subpetal has a conditional law independent of `A`, and different
petals are conditionally independent.  Even the canonical pure identities
therefore allow all the new dependence to live on complete blocks.

For fair signs the explicit row kernel is

```text
P(a,z_1,...,z_(r-1))
 =2^(-r)[1+rho a product_i z_i],                      (2.14)
```

with `tau=log 2-H_2((1+rho)/2)`.  Two petals have a pure
`2(r-1)`-fold coefficient `rho^2` and no lower coefficient.  Elimination
has raised the interaction order instead of lowering it.

## 3. What hypergraph rank and Shearer count

Take binary variables on a cyclic vertex set `Z/NZ`.  A shape polynomial
`p_m` gives the `N` translated incidence rows `u^t p_m` in

```text
R_N=F_2[u]/(u^N-1).                                   (3.1)
```

For `M` shapes the incidence map is

```text
partial_N:R_N^M -> R_N,
(q_1,...,q_M) |-> sum_m q_m p_m.                      (3.2)
```

Hence

```text
dim ker(partial_N)=MN-rank(partial_N)>=(M-1)N.        (3.3)
```

This lower bound is often an equality up to a bounded gcd defect.  The
cycle space already contains the geometry-free Koszul cycles

```text
p_j e_i+p_i e_j,                                     (3.4)
```

using at most `2r` translated hyperedges.  Thus high cycle density is
automatic and does not measure stochastic independence of the syndrome
variables.

There is a parallel cancellation in Shearer's inequality.  Let `E` be a
finite hypergraph, let every vertex have degree at most `Delta`, and write
`TC(e)` for the total correlation on one edge.  The exact relative-entropy
form of Shearer is

```text
sum_(e in E) TC(e)<=Delta TC(V).                      (3.5)
```

For all translates of `M` `r`-shapes, `|E|` is about `MN` and
`Delta=rM`.  A defect `TC(e)>=tau` therefore gives only

```text
TC(V)/N>=tau/r+o(1).                                  (3.6)
```

The factor `M` cancels.  This is a lower bound on the global entropy
**deficit**, compatible with zero entropy.  Edge multiplicity increases
both sides of (3.5) by the same factor.

If `S_e` is any finite syndrome statistic determined by the edge, then for
any edge ordering

```text
sum_e H(S_e|S_(earlier))=H(S_E)<=H(X_V).              (3.7)
```

Zero KS entropy makes the translated-syndrome innovation rate vanish for
each fixed finite family, but (3.7) predicts a syndrome from all preceding
syndromes.  It supplies neither a one-syndrome predictor nor a Laurent
relation of controlled cost.

## 4. A projective translated-hypergraph obstruction

This section gives the exact finite model announced in (0.2)--(0.3).

Let

```text
G=F_2^d,                  V=G\{0},
n=|V|=2^d-1,              d>=3.                       (4.1)
```

Let `H_d` be the three-uniform hypergraph whose edges are

```text
{a,b,a+b},       a,b in V, a!=b.                     (4.2)
```

These are the projective lines of `PG(d-1,2)`.

### Theorem 4.1 (rank, separated shapes, and one soft syndrome)

The hypergraph `H_d` has the following properties.

1. It has

   ```text
   |E|=n(n-1)/6,             deg(v)=(n-1)/2.          (4.3)
   ```

2. Over `F_2`, its incidence-row span has dimension `n-d`; hence

   ```text
   dim cycle(H_d)=n(n-1)/6-(n-d).                    (4.4)
   ```

3. Fix a nonzero anchor `a`.  The lines through `a` have pairwise disjoint
   two-point petals and partition `V\{a}`.  There are `(n-1)/2` of them.

4. Identify `G` additively with `F_(2^d)` and choose a primitive element
   `gamma`.  Writing the vertices as `gamma^t`, `t in Z/nZ`, multiplication
   by `gamma` is the cyclic shift.  Every line is a translate of a shape

   ```text
   {0,s,t},              1+gamma^s+gamma^t=0.         (4.5)
   ```

   The complete list of `(n-1)/2` anchored shapes and all `n` labeled
   translates has `n(n-1)/2` edge occurrences.  Every geometric line occurs
   exactly three times, once for each choice of its normalized anchor.
   Hence the labeled incidence map has the same rank `n-d` and cycle
   dimension

   ```text
   n(n-1)/2-(n-d).                                   (4.6)
   ```

   Among the `(n-1)/2` shapes anchored at zero, at least

   ```text
   (n-1)/2-6L                                             (4.7)
   ```

   have cyclic internal gap at least `L`.

5. For every `-1<=rho<=1`, there is a cyclic stationary sign law such that
   every distinct coordinate pair is fair product, every edge has law

   ```text
   2^(-3)(1+rho x_1x_2x_3),                            (4.8)
   ```

   every edge syndrome is the same sign, and the entropy of the full name,
   in bits, is

   ```text
   H(X_V)=d+h_2((1+rho)/2).                            (4.9)
   ```

**Proof.**  Each unordered pair of distinct vertices lies in the unique
triple `{a,b,a+b}`, and every triple contains three unordered pairs.  This
gives the edge count.  Pairing `b` with `a+b` gives the degree and the
disjoint-petal assertion.

Define

```text
Sigma:F_2^V -> G,              Sigma(z)=sum_(v in V)z_v v.    (4.10)
```

Every incidence row (4.2) belongs to `ker Sigma`.  Conversely, if
`z in ker Sigma`, choose two support points `a,b`.  Adding the line
`{a,b,a+b}` reduces the support by one when `a+b` was absent and by three
when it was present.  There are no nonzero kernel vectors of weights one or
two, so induction writes `z` as a sum of line rows.  The map `Sigma` is
onto, hence its kernel has dimension `n-d`.  This proves (4.4).

Multiplication by `gamma` preserves addition, proving the translate
description.  For a normalized line write its other vertices as
`alpha=gamma^s` and `1+alpha=gamma^t`.  A cyclic gap below `L` means that
one of `s,t,s-t` lies in the `2L`-point arc about zero.  The three maps

```text
alpha |-> alpha,
alpha |-> 1+alpha,
alpha |-> alpha/(1+alpha)                             (4.11)
```

are injective on their domains.  A union bound therefore discards at most
`6L` anchored lines, proving (4.7).  Translating the full anchored list
counts a line once for each of its three vertices, which proves the labeled
counts in (4.6).

For the probability law, let `U` be uniform on `G`, let `E` be an
independent bit with

```text
E[(-1)^E]=rho,                                       (4.12)
```

and use any nondegenerate bilinear pairing on `G`.  Put

```text
X_v=(-1)^(<U,v>+E).                                  (4.13)
```

Any two distinct nonzero vectors over `F_2` are linearly independent, so
every coordinate pair is uniform, even after conditioning on `E`; averaging
over `E` preserves that law.  On a line,

```text
X_a X_b X_(a+b)=(-1)^E.                              (4.14)
```

This proves (4.8) and shows that all edge syndromes coincide.  For `d>=2`,
the full vector in (4.13) determines `(U,E)`: a nonzero linear functional
cannot be constant one on every nonzero vector.  This gives (4.9).
Using the trace pairing, cyclic shift of the coordinates is implemented by
`U |-> gamma U`, so the law is cyclic stationary.  QED.

### 4.1 What the example rules out

The one-edge defect in bits is

```text
tau(rho)=1-h_2((1+rho)/2)>0       (rho!=0).           (4.15)
```

There are order `n^2` edges and order `n^2` independent incidence cycles,
but the full syndrome vector has entropy only `h_2((1+rho)/2)`: it is the
single bit `E`.  Every incidence dependency contains an even number of
three-rows, so all its syndrome products are identically one.  Thus the
large cycle space is perfectly compatible with stochastic syndrome rank
one.

At `rho=1`, (4.13) is the binary projective-geometry entropy matroid.  Every
line is a three-circuit and there are no parallel points.  Eliminating the
anchor from two lines gives their four-point symmetric difference, not a
two-circuit.  This is an exact representable-matroid obstruction, not a
failure caused by nonmatroidal soft entropy.

The system is finite and is not mixing.  For nondegenerate `E`, the common
syndrome is an invariant factor; for deterministic `E`, the cyclic system
is still periodic.  Its role is sharper: any proposed finite
hypergraph/rank inequality with constants independent of the shapes would
apply to (4.13) and is therefore false.  In a sequence `d->infinity`, the
recurrence order and its period both escape, so no fixed pair obstruction
survives merely by taking finite diagrams.

## 5. Bounded-cost soft functional equations do descend

For a sign process and a Laurent polynomial `p`, write

```text
C_(p,t)=product_(j in supp p)X_(t+j).                 (5.1)
```

### Lemma 5.1 (certificate cost times relation error)

Let `r,q in F_2[u,u^(-1)]` satisfy

```text
q r=1+u^D,              K=|supp q|.                  (5.2)
```

Suppose there is `sigma in {+1,-1}` such that, for every translate,

```text
P(C_(r,t)!=sigma)<=eta.                              (5.3)
```

Then

```text
P(X_t X_(t+D)!=sigma^K)<=K eta,
|E X_tX_(t+D)|>=1-2K eta.                            (5.4)
```

In particular, for a centered mixing sign process, a sequence with
`D_m->infinity` and

```text
K_m eta_m<=(1-c)/2                                  (5.5)
```

for some fixed `c>0` is impossible.

**Proof.**  Laurent multiplication gives the pointwise identity

```text
X_tX_(t+D)=product_(s in supp q) C_(r,t+s).           (5.6)
```

Outside the union of the `K` error events, the right side is `sigma^K`.
The union bound gives the first inequality in (5.4), and the second follows
for a sign.  Mixing makes the centered endpoint coefficient tend to zero,
contradicting (5.5).  QED.

Every nonzero binary Laurent polynomial divides a binomial, so (5.2) always
exists.  The point is that `K` need not be controlled by the arity or the
diameter.

The lemma applies directly to a cross-scale collapse.  If

```text
P(C_(p_i,t)!=epsilon C_(p_j,t+s))<=eta,               (5.7)
```

then `r=p_i+u^s p_j` satisfies (5.3).  Thus a two-syndrome approximate
functional equation descends to a pair relation whenever its binomial cost
beats its error.  By contrast, (3.7) supplies a predictor of one syndrome
from a growing collection of earlier syndromes.  That predictor can be an
arbitrary nonlinear function, and neither a two-syndrome relation nor the
product bound (5.5) follows.

## 6. Adversarial tests

### 6.1 One-variable recurrences and the escaping-order model

In the field realization of Theorem 4.1, the cyclic coordinate process is
a primitive linear-feedback shift-register name.  Every normalized line
polynomial `p` obeys `p(gamma)=0`, so the degree-`d` minimal polynomial
`h_d` of `gamma` divides every selected `p`.  Also

```text
h_d divides 1+u^(2^d-1).                              (6.1)
```

A fixed exact recurrence on an infinite stationary process therefore has a
finite periodic solution fiber and cannot support a nonconstant mixing
law.  The finite obstruction evades this conclusion only because `d` and
`2^d-1` escape together.  In the soft setting Lemma 5.1 is the exact
available statement: the recurrence violation must beat the weight of the
moving binomial quotient.  Small violation density without this product
bound is insufficient.

### 6.2 Superlacunary shapes

Lemma 1.1 and (2.11) are completely insensitive to superlacunarity.  But if
`D_M` is the diameter of the first `M` selected petals, the hypotheses put
no lower bound on `M/D_M`; it can tend to zero faster than any prescribed
rate.  Likewise, the shortest quotient in (5.2) can grow faster than any
available relation-error decay.  Cycle dimension (3.3) still grows by
about `N` for every added scale, but its normalization by edge count says
nothing about stochastic innovations.  Arbitrary scale geometry therefore
survives exactly at the passage from block total correlation to orbit-local
information density or bounded certificate cost.

### 6.3 Low-temperature finite Gibbs chains

The projective filters also give a mixing audit, one finite family at a
time.  Fix `d`, choose any `M` line polynomials `p_1,...,p_M` from (4.5),
and on the full binary shift use the finite-range potential

```text
Phi_beta(x)=beta sum_(j=1)^M C_(p_j,0),       beta>0. (6.2)
```

Its equilibrium law `mu_(beta,M)` is a unique primitive finite-state Markov
chain, hence mixing.  Equivalently, since the interaction is
one-dimensional, finite-range, and has no hard constraints, it is the
unique DLR Gibbs law.  If

```text
b_j=int C_(p_j,0) dmu_(beta,M),                       (6.3)
```

then the variational principle, tested on the all-zero configuration, gives

```text
h(mu_(beta,M))+beta sum_j b_j>=beta M.
```

Since `h<=log 2`,

```text
b_j>=1-(log 2)/beta               for every j.        (6.4)
```

All nonempty proper moments of every selected triple are exactly zero.  To
see this, every `p_j` is divisible by the primitive polynomial `h_d`, so
the full Gibbs specification is invariant under addition of the finite
recurrence kernel `ker Phi_(h_d)`.  Addition by a nonconstant recurrence
word need not commute with the shift, so uniqueness merely among invariant
equilibrium measures would not suffice here.  Uniqueness of the
one-dimensional DLR law does: translating the law by any kernel word gives
another DLR law for the same specification.  Hence the Gibbs law is
invariant under the kernel.  Its Fourier coefficients vanish outside the
ideal `(h_d)`.  A
proper subpolynomial of a triple is a monomial or a binomial.  The primitive
`h_d` divides `1+u^k` only when `2^d-1` divides `k`, which does not occur for
two distinct representatives in one period.

Finally, `Phi_(p_1)` is finite-to-one and therefore preserves entropy.  Its
one-site syndrome has mean `b_1`, so

```text
h(mu_(beta,M))
 <=H_2((1+b_1)/2)->0                 as beta->infinity. (6.5)
```

Thus for every finite number of scales there are mixing, full-support laws
with exact proper rows, top coefficients arbitrarily close to one, no
eigenfactor, and arbitrarily small **positive** entropy.  Their mixing
constants and interaction ranges deteriorate with `d,M,beta`.  Exact zero
entropy and one common infinite family are indispensable; no finite-prefix
compactness argument can retain mixing in the limit.

### 6.4 Polynomial-phase zero-entropy models

The affine toral construction in R-112 supplies the complementary common
infinite test.  For every `r>=3`, one ergodic zero-entropy system has fixed
centered finite-valued observables and infinitely many arithmetic-progression
shapes whose proper row correlations vanish while the top coefficient stays
nonzero along a subsequence.  The system is not mixing: a fixed Kronecker
eigenphase synchronizes all scales.  Laurent cancellation in that model is
exactly a constant relation or a nontrivial eigencharacter.

The petal identity (2.11) holds there, but information theory alone does not
identify the Kronecker coordinate.  Extracting such a fixed phase from
block total correlation in an arbitrary process would be a new inverse
theorem, not a Shannon or matroid equality case.

### 6.5 Sparse sequence entropy

Let `T` be any mixing transformation and `P` a finite partition.  For every
`K` and `epsilon>0`, times

```text
0=t_1<t_2<...<t_K                                    (6.6)
```

can be selected recursively so that

```text
H(join_(j=1)^K T^(-t_j)P)>=K H(P)-epsilon.            (6.7)
```

At each step the preceding join is one fixed finite partition, so ordinary
mixing and finite-alphabet entropy continuity choose the next time.  If
`h(T,P)=0`, (6.7) forces `K/t_K->0` along any such selection with
`epsilon=o(K)`.  Otherwise the interval name up to `t_K` would have a
positive entropy density.

Hence even genuinely independent information linear in the number of
selected remote blocks is compatible with mixing and zero KS entropy when
the blocks are sparse.  The upper-density input missing from (2.11) cannot
be recovered from pairwise separation or from arbitrary scale geometry.

## 7. Strongest conclusion and origin-sensitive next step

The unconditional hypergraph conclusion is (2.11): persistent pure
anchor-petal information forces a linear amount of remote **block total
correlation**, at arbitrary scales and with no geometric rate.  Combined
with (2.5), it gives a positive density of conditional-information links
between whole petals.  This is stronger than an edgewise Shearer ledger,
but it does not point toward positive entropy.  The projective model proves
that the resulting dependence can remain entirely above order two while
the incidence cycle space has maximal density and the complete source has
only logarithmic entropy.

The exact sufficient descent mechanism is Lemma 5.1.  A binary version of
the missing statement can be isolated as follows.

> **R-120-M (origin-local redundancy).**  Let one fixed centered mixing
> zero-entropy sign process have separated `r`-filters `p_m` with pure top
> coefficients bounded away from zero.  From the translated syndrome
> array, produce either
>
> 1. syndrome innovations of at least `c>0` on a set of translates whose
>    lower density in the integer orbit is at least `c'>0`; or
> 2. oriented approximate Laurent relations `r_j`, with binomial
>    certificates `q_j r_j=1+u^(D_j)`, such that `D_j->infinity` and
>
>    ```text
>    |supp q_j| P(C_(r_j,0) has the wrong sign)<=(1-c)/2.   (7.1)
>    ```

The first alternative gives positive KS entropy by the entropy chain rule;
the second contradicts twofold mixing by Lemma 5.1.  For a general finite
alphabet, the second branch would use a fixed finite quantization of the
row likelihood and an approximate finite-state recurrence decoder.

What is currently proved is weaker in exactly two places.  Zero entropy
and (3.7) make most syndromes predictable only from a growing, moving
collection of other syndromes, with no spatial-density bound.  The petal
identity makes the cross-scale dependence linear but gives no bounded-input
or Laurent form for that predictor.  Turning either fact into R-120-M is
not a request for a uniform mixing rate: it is a localization theorem for
the redundancy of one fixed graph-origin process.

The finite projective model fails the required origin in a precise way.
At stage `d` all syndromes collapse to one bit and the recurrence does give
a binomial, but its order and endpoint period are `d` and `2^d-1`; both
move with the stage, and the endpoint wraps around the finite cycle.  The
Gibbs chains retain mixing only before the zero-entropy/infinite-scale
limit.  The polynomial-phase completion retains one fixed system but
exhibits the forbidden eigenphase.  These are the exact failure modes that
an origin-local redundancy theorem must separate.

No rank, Shearer, conditional-mutual-information, entropy-matroid, cycle
space, boundary/volume, or generic approximate-functional-equation theorem
proved here closes that final localization step.  Replacing it by the claim
that high-order dependence must create a pair edge would simply restate the
least-order multiple-mixing problem.
