# R-027: asymptotic morphisms, normal weights, and correspondence fusion

Let `A=L^infinity(X,mu)`, let `tau` be integration, and let `theta` be the
automorphism induced by `T`.  For separated integer pairs `(a_m,b_m)`, the
maps

```text
phi_m(f tensor g)=theta^(a_m)(f) theta^(b_m)(g)        (1)
```

are exact unital star-homomorphisms on the minimal C-star tensor product.
Twofold mixing says that they are asymptotically trace preserving relative
to the product trace.  This note tests whether abelian nuclearity,
normal-state domination, or Connes fusion upgrades that one state limit to
all fixed normal weighted states.

There is one exact normal-state repackaging: every fixed normal weighted
cluster state becomes normal on the spatial von Neumann tensor product,
despite the singularity of every finite graph state.  Its Radon--Nikodym densities form
a positive equivariant Markov channel with scalar marginals.  Nuclearity
does not force this channel to have rank one.  An explicit shift-equivariant
Bernoulli construction gives normal star-homomorphisms for which the
unweighted state is exactly product and every fixed weighted marginal
decorrelates, while one fixed bounded normal weight has a persistent XOR
interaction.  Connes fusion loses continuity even more starkly: remote
graph correspondences fuse with their inverses to the identity
correspondence.

## 1. The C-star graph maps and their singularity

Regard the abelian von Neumann algebra `A` also as a unital C-star algebra
and put

```text
B=A tensor_min A.
```

The two ranges `theta^(a_m)(A)` and `theta^(b_m)(A)` commute.  Hence the
algebraic formula (1) extends through the maximal tensor product.  Since
`A` is abelian and therefore nuclear, maximal and minimal tensor products
coincide, proving that

```text
phi_m:B->A
```

is an exact contractive unital star-homomorphism.

Let

```text
lambda_m=tau o phi_m.
```

For elementary tensors, invariance of `tau` and twofold mixing give

```text
lambda_m(f tensor g)
 =tau(f theta^(b_m-a_m)g) -> tau(f)tau(g).             (2)
```

The algebraic tensor product is norm dense in `B`, and all the functionals
have norm one.  Therefore

```text
lambda_m -> lambda=tau tensor tau                     (3)
```

weak-star on all of `B`.

The use of `tensor_min` is essential.  If the mixing system is nontrivial,
its probability algebra is atomless.  The joining `lambda_m` is the
pushforward of `mu` by

```text
x |-> (T^(a_m)x,T^(b_m)x),                            (4)
```

and is supported on a measurable graph of `T^(b_m-a_m)`, a `mu tensor mu`
null set.  Thus `lambda_m` is singular relative to the product normal
representation.  If `phi_m` extended to a normal star-homomorphism

```text
A bar_tensor A -> A,
```

then `tau o phi_m` would be a normal functional on `A bar_tensor A`, which
contradicts this singularity.  Each leg of (1) is normal separately, but
the joint representation is not spatially normal.  Nuclearity identifies
C-star tensor norms; it does not turn a singular graph representation into
a normal representation of the von Neumann tensor product.

## 2. Fixed normal weights do acquire normal cluster densities

Fix a nonprincipal ultrafilter `omega` (the same argument applies to any
chosen convergent subnet).  For `h in L^1(A)` define on `B`

```text
Psi_h(z)=lim_omega tau(h phi_m(z)).                    (5)
```

This is a bounded linear functional and

```text
||Psi_h||<=||h||_1.                                   (6)
```

The following is the strongest automatic normal-state result.

**Lemma 2.1 (normalization after the singular limit).**  There is a unique
positive contraction

```text
R_omega:L^1(A)->L^1(A bar_tensor A)                   (7)
```

such that

```text
Psi_h(z)=(tau tensor tau)(R_omega(h) z),       z in B. (8)
```

It has all of the following properties:

```text
R_omega(h)>=0 if h>=0,
||R_omega(h)||_1=||h||_1 if h>=0,
R_omega(1)=1,
(tau tensor tau)(R_omega(h))=tau(h),                  (9)

(id tensor tau)R_omega(h)=tau(h)1,
(tau tensor id)R_omega(h)=tau(h)1,                   (10)

R_omega(theta h)=(theta tensor theta)R_omega(h).      (11)
```

Moreover, if `h in L^infinity(A)`, then

```text
||R_omega(h)||_infinity<=||h||_infinity.              (12)
```

**Proof.**  First take `0<=h<=C`.  For every positive `z in B`, commutativity
of `A` and positivity of `phi_m` give

```text
0<=tau(h phi_m(z))<=C lambda_m(z).
```

Passing to the limit and using (3),

```text
0<=Psi_h<=C lambda.                                   (13)
```

The GNS von Neumann closure of `B` for `lambda=tau tensor tau` is precisely
`A bar_tensor A`.  The Radon--Nikodym theorem for dominated positive
functionals therefore gives a unique density `R_omega(h)` with
`0<=R_omega(h)<=C`.  Linear decomposition handles bounded complex `h`.
The resulting restriction `L^infinity(A)->L^infinity(A bar_tensor A)` is
positive and unital, hence contractive; this proves (12).

For general `h in L^1`, truncate its positive and negative parts.  Formula
(6) shows that the resulting bounded densities are Cauchy in `L^1`; their
limit gives (7)--(8).  Positivity, the norm statements, and (9) follow by
evaluating at the unit.

For `f in A`, pairwise separation and twofold mixing give

```text
(tau tensor tau)(R_omega(h)(f tensor 1))
 =lim_omega tau(h theta^(a_m)f)=tau(h)tau(f),
```

first for bounded `h` and then by `L^1` approximation.  The other leg is
identical, proving (10).  Finally, the exact covariance

```text
phi_m((theta tensor theta)z)=theta(phi_m(z))
```

and invariance of `tau` give (11).  QED.

Equivalently, the adjoint of `R_omega` is a normal unital positive Markov
map from `A bar_tensor A` to `A`.  The desired weighted-state upgrade is
exactly the additional assertion

```text
R_omega(h)=tau(h)1             for every h in L^1(A). (14)
```

Thus normality of every fixed weighted limit is proved; productness is not.

This normality is not extra graph-origin information.  If an arbitrary
threefold joining `Lambda` has `(x_1,x_2)` marginal `mu tensor mu`, then for
`0<=h(x_0)<=C` its weighted projection satisfies directly

```text
nu_h(E)=integral h(x_0)1_E(x_1,x_2) dLambda
       <=C (mu tensor mu)(E).                          (14a)
```

Thus it has the same bounded normal density, and `L^1` weights follow by
truncation.  Lemma 2.1 is useful because it derives this fact directly from
the singular C-star graph states, but its conclusion is exactly the generic
operator form of the product remote marginal.  Any genuine progress would
have to impose an additional identity on `R_omega` beyond (9)--(12).

## 3. A fully normal Bernoulli obstruction

The failure of (14) is compatible with substantially more normality and
equivariance than the original graph maps possess.

Let

```text
K={-1,1}^(Z times N)
```

with coordinatewise multiplication and Haar probability, and let `S` shift
the `Z` coordinate.  Partition `N` into infinite sets

```text
I_H,I_1,I_2,...
```

and use fixed bijections with `N` to obtain independent Haar, `K`-valued,
`S`-equivariant coordinate blocks

```text
H,X_1,X_2,... .
```

Put

```text
Y_m=X_m H                                             (15)
```

coordinatewise.  Since `(x,h)|->(x,xh)` preserves Haar measure on
`K times K`, the pair `(X_m,Y_m)` has product Haar law.  With
`A=L^infinity(K)`, define

```text
Phi_m:A bar_tensor A -> A,
Phi_m(f tensor g)=f(X_m)g(Y_m).                        (16)
```

Each `Phi_m` is now a **normal** unital star-monomorphism, it satisfies

```text
Phi_m(theta f tensor theta g)=theta Phi_m(f tensor g), (17)
```

and

```text
tau o Phi_m=tau tensor tau                            (18)
```

exactly for every `m`.

It also has the strongest available weighted marginal convergence.  For
every fixed `k in L^1(K)` and `f in L^infinity(K)`,

```text
tau(k f(X_m))->tau(k)tau(f),
tau(k f(Y_m))->tau(k)tau(f).                          (19)
```

To prove this, approximate `k` in `L^1` by a cylinder depending on finitely
many coordinate blocks.  For all large `m`, `X_m` is a fresh independent
Haar block.  Conditional on `H` and the old blocks, `X_mH` is also fresh
Haar.  The cylinder calculation is exact, and the approximation error is
at most `||k-k_0||_1||f||_infinity`.

Nevertheless fix a nontrivial sign character `chi` of `K`, choose
`0<|rho|<1`, and take the one fixed bounded normal density

```text
h_0=1+rho chi(H).                                      (20)
```

Then `h_0>=0`, `tau(h_0)=1`, and for `f=g=chi`,

```text
tau(h_0 Phi_m(chi tensor chi))
 =tau((1+rho chi(H))chi(X_m)chi(X_mH))
 =rho                                                 (21)
```

for every `m`, while both weighted one-coordinate means are zero.  Relative
to the product law of `(X_m,Y_m)`, this weighted state has the fixed bounded
density

```text
D_rho(x,y)=1+rho chi(x)chi(y).                         (22)
```

It has product marginals and is nonproduct.

This model uses the same abelian algebra on both sides, is shift
equivariant, and its morphisms are jointly normal.  Its deliberate missing
property is that the two legs are moving independent Bernoulli subalgebras,
not two powers `theta^(a_m)(A),theta^(b_m)(A)` of the entire same algebra.
It therefore refutes every proposed implication using only nuclearity,
normality, equivariance, product trace behavior, and weighted marginal
mixing.

## 4. The normal noisy-XOR Markov channel

The obstruction is not limited to one density.  On the fair Bernoulli shift,
write `chi_F` for the Walsh character indexed by a finite subset `F of Z`.
For `|rho|<1`, the formula

```text
R_rho(chi_F)=rho^|F| chi_F tensor chi_F               (23)
```

extends to a normal unital positive map

```text
R_rho:A->A bar_tensor A.                              (24)
```

Indeed, let `X,Y` be independent fair sign processes, let `N` be iid sign
noise of mean `rho`, and put `Z=XYN`.  The conditional channel from `X` to
the product pair `(Y,Z)` has (23) as its Walsh formula.  Hence positivity
and normality are automatic.  It also satisfies

```text
(id tensor tau)R_rho(h)=tau(h)1,
(tau tensor id)R_rho(h)=tau(h)1,
R_rho(theta h)=(theta tensor theta)R_rho(h),           (25)
```

and preserves the integral.  It is nonconstant on every nonempty Walsh
level.  Thus all structural conclusions (9)--(12), including normality and
shift covariance, admit a non-rank-one positive model.

The corresponding threefold noisy-XOR law is singular relative to the
threefold product, but every fixed bounded weighting in one coordinate
produces a bounded normal density on the other two.  This is exactly the
normal/singular distinction in Lemma 2.1, not a contradiction to it.

As an adversarial graph-origin test, the moving-partition construction of
R-017 realizes precisely this `R_rho` on its moving Bernoulli copy inside
the ultrapower of one fixed Bernoulli automorphism, while retaining actual
internal hyperpowers.  Hence positivity, normal weighted densities, and the
Walsh diagonal formula survive that stronger test.  The present argument
does not rely on R-017: the jointly normal model in Section 3 already makes
the abstract operator implication false.  R-017 only locates the remaining
distinction at fixed versus moving observables.

## 5. Why nuclearity and finite-dimensional approximation stop here

Nuclearity supplies completely positive factorizations of the identity on
`B` through finite-dimensional algebras, in point-norm topology.  For a
fixed `z in B`, the approximation error is uniform over all states:

```text
|Psi(z)-Psi(eta_i theta_i z)|
 <=||z-eta_i theta_i z||.                             (26)
```

What it does not supply is information about the weighted states on the
finite-dimensional range.  Two product marginals do not determine a state
even on the four-point algebra

```text
C^2 tensor C^2.
```

Density (22), restricted to the algebra generated by the one sign
character, is already a positive nonproduct state with exact product
marginals.  Therefore the obstruction survives every finite-dimensional
factorization with zero approximation error on that subalgebra.

In particular:

```text
min=max tensor norm                 controls representations;
injectivity/semidiscreteness        controls CP approximation;
domination Psi_h<=||h|| lambda      controls normality of the limit;
```

none of these controls the value of a normal interaction density orthogonal
to both one-coordinate algebras.  Assertion (14) is a state-selection
statement, not a tensor-norm consequence.

## 6. Graph correspondences and discontinuity of Connes fusion

The same loss appears in correspondence language.  For `n in Z`, let

```text
H_n = _A L^2(A)_A
```

have its usual left action and right action twisted by `theta^n`:

```text
f . xi . g = f xi theta^n(g).                         (27)
```

With distinguished vector `1`, its coefficient state is

```text
<f . 1 . g,1>=tau(f theta^n g).                       (28)
```

Mixing says that as `|n|->infinity`, these pointed coefficient states tend
on `A tensor_min A` to the vacuum coefficient of the coarse correspondence.

Connes fusion is nevertheless not continuous for this convergence.  There
is an exact unitary

```text
H_n bar_tensor_A H_k  ~=  H_(n+k),
xi tensor eta |-> xi theta^n(eta).                    (29)
```

In particular, for any `n_m->infinity`, both `H_(n_m)` and `H_(-n_m)` have
coarse limiting vacuum coefficients, but

```text
H_(n_m) bar_tensor_A H_(-n_m) ~= H_0                 (30)
```

with the fused vacuum mapping to `1`.  Its coefficient is the diagonal
state `tau(fg)`, not the product state.  The fusion of two coarse
correspondences has product vacuum coefficient.  Thus weak convergence of
pointed coefficients cannot be passed through fusion, even for diffuse
abelian `A`.

Amenability of `A` gives weak-containment statements among
correspondences, but weak containment neither identifies distinguished
vectors nor preserves cancellation in (30).  Hence it cannot promote (2)
to a higher coefficient limit.

For the original two-time morphism, after conjugating the first leg by
`theta^(-a_m)`, the underlying correspondence is `H_(b_m-a_m)`, while the
vector representing the fixed codomain weight `h` becomes

```text
theta^(-a_m)(sqrt(h)).                                 (31)
```

This is a moving vector.  Twofold mixing controls (28) for fixed vectors;
it supplies no uniform coefficient estimate for (31).  Fusion merely
repackages that moving-vector problem.

## 7. Where singular graph support loses continuity

At every finite stage, `lambda_m` and its bounded weighted version are
supported on the graph (4), and neither has a density relative to
`tau tensor tau` on `A bar_tensor A`.  In the limit, (3) is normal, and
Lemma 2.1 makes every fixed weighted cluster normal as well.  The density
`R_omega(h)` is therefore created only **after** the singular supports have
moved to infinity.

Radon--Nikodym derivatives, disintegrations, relative tensor products, and
Connes fusion are not continuous under this singular-to-normal weak-star
passage.  Equations (29)--(30) are an exact graph example: two individually
remote graph states have a fixed diagonal fusion because their moving
singular supports cancel.

Consequently one cannot first replace the graph states by their product
limit and then compose, fuse, or condition them.  Conversely, performing
those operations before the limit retains moving graph data and produces
no estimate from ordinary twofold mixing.

## 8. Exact outcome

The operator-algebraic route proves more than bare pairwise marginals:

1. every fixed normal codomain weight has a normal cluster density on the
   product von Neumann algebra;
2. these densities form a positive, integral-preserving, shift-equivariant
   channel with scalar one-coordinate conditional expectations; and
3. bounded weights give uniformly bounded densities.

The desired conclusion would say that this channel is the scalar rank-one
channel.  The normal Bernoulli construction (15)--(22) and the noisy-XOR
channel (23)--(25) satisfy every listed operator property and are
non-rank-one.  Nuclearity and amenability do not distinguish them.  The
remaining distinction is the singular graph origin from two powers of the
entire same automorphism, but fusion and Radon--Nikodym operations lose that
origin precisely at the noncontinuous step (29)--(31).
