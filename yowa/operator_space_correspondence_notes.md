# R-077: operator-space multiplication and correspondence fusion

## 0. Verdict

The crossed product has a completely bounded encoding of every signed
separated word, but that fact does not give the missing weak continuity.
There are two mutually incompatible natural completions.

* Multiplication is a complete contraction on the (normal, module)
  Haagerup tensor product and is bounded on the appropriate projective
  `L^p` tensor products.  In those norms the diagonal tensors which are
  weakly null in Hilbert space have norm exactly one and are not weakly
  null.  Testing their weak convergence by the continuous multiplication
  functional is already the desired higher correlation.
* The Hilbert and Connes-fusion completions retain the weak `l^2`
  compactness supplied by twofold mixing, but raw multiplication is not
  merely unbounded: it is nonclosable, already on the centered
  `B`-correspondence of a Bernoulli crossed product.

The sharp witness is a sequence of Rademacher graph words `q_n`.  The
tensors `q_n tensor_B q_n` are orthonormal while their products are all
one.  Their Cesaro averages have fusion norm `N^(-1/2)` and product one.
The `q_n` may themselves be fixed-arity, fully separated words made from
powers of one fixed Bernoulli sign.  Thus neither bounded arity nor the
internal one-orbit graph tag repairs the contraction.  If coincident tags
between the two copies are forbidden, the proposed space is not closed
under the square/composition needed to turn the two-step remainder into a
normal square-zero operator.

There is consequently no affirmative Rokhlin proof here.  The strongest
result is an exact norm dichotomy excluding Hilbert, Connes-fusion,
Haagerup, normal operator-space `L^p`, and invariant rigged-Hilbert
implementations of the **raw** diagonal contraction.  A route remains
logically possible only if it constructs a new origin-sensitive operation
defined on globally separated graph configurations and separately proves
its compatibility with diagonal composition.  That last compatibility is
the original diagonal-versus-iterated gap, not a consequence of tensor
norm technology.

## 1. Crossed-product normalization and all signed words

Let

```text
A=L^infinity(X,mu),       alpha(a)=a o T,
M=A crossed_product_alpha Z,       u a u^*=alpha(a),
B=W^*(u)=L(Z),            E_B(a u^j)=tau(a)u^j.
```

Take arbitrary integer positions `s_0,...,s_(k-1)`, in any chosen order,
and bounded functions `a_j`.  Adjoint signs cause no change: replace `a_j`
by `a_j^(epsilon_j)`, where `epsilon_j` is either `1` or `*`.  Put

```text
d_j=s_j-s_(j-1)  (1<=j<k),       d_k=s_0-s_(k-1).
```

Then `sum_j d_j=0`, all `d_j` may have either sign, and

```text
W_s=a_0 u^(d_1)a_1 u^(d_2)...a_(k-1)u^(d_k),            (1.1)

tau(W_s)
 =int_X product_(j<k) alpha^(s_j-s_0)(a_j)dmu
 =int_X product_(j<k) alpha^(s_j)(a_j)dmu.               (1.2)
```

The last equality uses invariance under the common shift `-s_0`.  Thus
(1.1) recovers every signed separated word, including negative times and
an arbitrary permutation of the positions.  Full separation is precisely

```text
min_(i!=j)|s_i-s_j| -> infinity.                         (1.3)
```

For centered `a,b in A`, define the bounded map

```text
K_(a,b):L^2(B)->L^2(B),       K_(a,b)z=E_B(azb).         (1.4)
```

Conditional expectation and bounded left/right multiplication give
`||K_(a,b)||<=||a||_infinity||b||_infinity`, and on the Fourier basis

```text
K_(a,b)(u^n)=tau(a alpha^n(b))u^n.                       (1.5)
```

Twofold mixing makes the diagonal in (1.5) tend to zero, so `K_(a,b)` is
compact.  This is the exact positive two-letter input.  It is ordinary
Hilbert-space compactness for each **fixed** pair; it is not a uniform
compactness statement when an outer factor becomes a moving partial word.

For completeness, the same calculation proves that `B subset M` is a
mixing inclusion.  If `x=a u^p`, `y=b u^q`, `a,b` are centered, and
`v_i=sum_n c_(i,n)u^n` is a bounded net converging weakly to zero, then

```text
||E_B(xv_i y)||_2^2
 =sum_n |c_(i,n)|^2 |tau(a alpha^(p+n)(b))|^2.           (1.6)
```

Mixing makes the last factor uniformly small off a fixed finite set, and
weak convergence makes each coefficient on that finite set tend to zero.
Finite Fourier approximation gives the assertion for all
`x,y in M minus B`.  Conversely, applying inclusion mixing to `v_i=u^(n_i)`
recovers twofold mixing.  Equation (1.6) also shows exactly why the result
is fixed-coefficient rather than uniform over moving partial words.

## 2. The semisimplicity target

If `pi:G->U(H)` is a unitary representation of an abelian group, every
weak-operator cluster `P` of `pi(G)` belongs to the abelian von Neumann
algebra `pi(G)''`.  Hence `P` is normal, and

```text
P^2=0  implies  P=0.                                    (2.1)
```

Indeed, in an abelian von Neumann algebra `P` is multiplication by a
bounded function `p`; `p^2=0` gives `p=0`.  This is the attractive
semisimplicity observation behind this branch.  At a least failed order,
twofold/lower-order mixing gives a two-step annihilation statement for
directional joining remainders.  If the singular diagonal joining and its
coordinate action admitted a faithful weakly continuous Hilbert
linearization, (2.1) would kill the remainder.

The difficulty is not (2.1).  It is constructing a Hilbert space on which
the diagonal functional is bounded while the weak convergence supplied by
twofold mixing is retained.  The next sections show an exact incompatibility.

## 3. Haagerup multiplication is bounded, but has the wrong weak topology

For an operator algebra `C`, the Haagerup norm on `C odot C` is

```text
||z||_h=inf ||[x_1 ... x_l]||_(M_(1,l)(C))
             ||[y_1 ... y_l]^t||_(M_(l,1)(C)),           (3.1)
```

where the infimum is over `z=sum_i x_i tensor y_i`.  Row-column
multiplication proves directly that

```text
m_h:C tensor_h C -> C,       m_h(sum_i x_i tensor y_i)=sum_i x_i y_i
```

is a complete contraction.  Iterating (3.1) gives a complete contraction
`m_h^(l):C tensor_h ... tensor_h C -> C`.  In particular, if the factors
of (1.1) are placed in an elementary Haagerup tensor, `tau o m_h^(2k)`
recovers (1.2), with norm at most the product of the norms of the `a_j`.
This is an explicit bounded encoding of every signed word.

Multiplication is `B`-balanced, so it also descends to a complete
contraction

```text
m_(hB):M tensor_(hB) M -> M,                            (3.2)
```

where `M tensor_(hB)M` is the quotient of `M tensor_h M` by the closed
span of `xb tensor y-x tensor by`.  Thus balancing over the distinguished
masa does not cost boundedness.

For the dual operator space `M`, multiplication is separately ultraweakly
continuous and completely contractive.  By the defining universal
property of the normal Haagerup product it induces an ultraweakly
continuous complete contraction

```text
m_(sigma h):M tensor_(sigma h)M -> M.                   (3.3)
```

This use of “normal” is important: the resulting tensor weak-star topology
is stronger along the diagonal than the spatial product-measure topology.
It does not make the singular diagonal into a normal functional on
`A bar_tensor A`.

### The exact Haagerup norm witness

Let `T` be the two-sided Bernoulli shift on `{+1,-1}^Z`, and write
`r_j(x)=x_j=alpha^j(r_0)`.  Put

```text
q_n=r_0 r_n=r_0 u^n r_0 u^(-n),       n>=1.             (3.4)
```

The `q_n` are centered self-adjoint unitaries and
`tau(q_n q_m)=delta_(nm)`.  Define

```text
z_N=N^(-1) sum_(n=1)^N q_n tensor q_n.                  (3.5)
```

The factorization with row entries `N^(-1/2)q_n` and column entries
`N^(-1/2)q_n` gives `||z_N||_h<=1`.  On the other hand

```text
m_h(z_N)=1,
```

so contractivity gives the reverse inequality.  Therefore

```text
||z_N||_h=||z_N||_(hB)=1.                               (3.6)
```

The same conclusion holds in the normal Haagerup product.  In particular,
`q_n tensor q_n` is not weakly (or normal-Haagerup weak-star) null, since
the continuous functional `tau o m` has value one on every term.  Any
weak-star cluster `Z` in the normal Haagerup unit ball satisfies
`m_(sigma h)(Z)=1`.

By contrast, in the Hilbert tensor product

```text
||z_N||_(L^2 tensor_2 L^2)=N^(-1/2),                    (3.7)
```

and the individual tensors `q_n tensor q_n` form an orthonormal, hence
weakly null, sequence.  Equations (3.6)--(3.7) are the precise price of
making multiplication continuous.

## 4. A general norm incompatibility lemma

The Bernoulli calculation is independent of the name of the tensor norm.

**Lemma 4.1 (bounded contraction versus Hilbert weak nullity).**  Let `E`
be any normed completion of `A odot A` for which pointwise multiplication
extends to a bounded map

```text
mu_E:E->L^q(A),       ||mu_E||<=C,                       (4.1)
```

for some `1<=q<=infinity`.  For the tensors (3.5),

```text
||z_N||_E >= C^(-1).                                   (4.2)
```

Consequently the identity from the Hilbert tensor norm to `E` is
unbounded.  More generally, in any locally convex completion on which
`tau o mu_E` is continuous, the orthonormal diagonal tensors
`q_n tensor q_n` cannot be weakly null.

**Proof.**  `mu_E(z_N)=1` and `||1||_q=1`, so (4.2) follows from (4.1).
The Hilbert norm in (3.7) tends to zero.  The final assertion follows by
applying the continuous functional `tau o mu_E`.  QED.

There is also a partition form which isolates normality.  For an equal
`N`-set partition `(E_j)`, put

```text
F_N=sum_(j=1)^N 1_(E_j) tensor 1_(E_j).                 (4.3)
```

Then `||F_N||_(L^2 tensor_2 L^2)=N^(-1/2)` and
`m(F_N)=1`.  In the spatial von Neumann product, `0<=F_N<=1` and
`||F_N||_(L^1(mu^2))=1/N`, so `F_N->0` ultraweakly, whereas the diagonal
functional has value one.  Hence

```text
D(a tensor b)=tau(ab)                                   (4.4)
```

has no normal extension to `A bar_tensor A` when `A` is nonatomic.
Normal Haagerup multiplication avoids this statement only by using a
different, stronger predual topology in which `(F_N)` is not weak-star
null.

## 5. Normal operator-space `L^p` does not change the scalar obstruction

For exponents `p_1,...,p_l,q` with

```text
1/q=sum_i 1/p_i <=1,
```

noncommutative Holder gives the explicitly defined map

```text
mu_p:L^(p_1)(M) odot ... odot L^(p_l)(M)->L^q(M),
mu_p(x_1 tensor ... tensor x_l)=x_1...x_l,               (5.1)

||mu_p(x_1 tensor ... tensor x_l)||_q
 <=product_i ||x_i||_(p_i).                             (5.2)
```

Thus (5.1) extends with norm at most one to the Banach projective tensor
product.  Taking `q=1` and composing with `tau` recovers all scalar word
products.  The standard normal operator-space structures
`L^p(M)=[M,L^1(M)]_(1/p)` may refine this construction by operator
projective or module-Haagerup norms, but any claimed complete bound includes
the scalar bound (5.2), so Lemma 4.1 applies before matrix norms enter.

For example, with two `L^2` legs the projective tensor in (3.5) has norm
exactly one: the displayed decomposition gives the upper bound and
`tau o mu_2` gives the lower bound.  Its Hilbert tensor norm is
`N^(-1/2)`.  With `L^4,L^4->L^2`, or any other Holder exponents, the
Rademacher unitaries have norm one in every `L^p` and the same lower bound
persists.  Therefore operator-space `L^p` can make the product bounded or
can inherit Hilbert weak compactness, but not both on the raw diagonal.

## 6. Connes fusion over `B`: multiplication is nonclosable

Let

```text
H=L^2(M,tau),       H^0=H minus L^2(B),                  (6.1)
```

with the left and right actions of `B`.  For bounded vectors
`x,y,x',y' in M`, the tracial Connes fusion is the completion of the
balanced algebraic tensor product for the inner product

```text
<x tensor_B y, x' tensor_B y'>
  =tau(y^* E_B(x^*x') y').                              (6.2)
```

Formula (6.2) proves balance and positivity; it is the definition used
here, not an assumed continuity of multiplication.  Before completing and
quotienting null vectors, algebraic multiplication is the balanced rule

```text
mu_0:M odot_B M -> L^2(M),       mu_0(x tensor_B y)=xy. (6.3)
```

It recovers (1.1) after grouping its alternating factors into any desired
number of fused blocks.  The calculation below is made on an explicit
orthonormal subspace, so it does not assume that (6.3) descends on every
possible fusion null vector.  It proves that no descent agreeing with raw
multiplication on that subspace can be closable.

For the Bernoulli `q_n` in (3.4), `E_B(q_n)=0` and

```text
E_B(q_n^*q_m)=delta_(nm)1.                              (6.4)
```

Thus `t_n=q_n tensor_B q_n` belongs to `H^0 tensor_B H^0`, and (6.2)
gives

```text
<t_n,t_m>=delta_(nm),          mu_0(t_n)=1.              (6.5)
```

Consequently

```text
w_N=N^(-1)sum_(n=1)^N t_n,
||w_N||_(H tensor_B H)=N^(-1/2),       mu_0(w_N)=1.      (6.6)
```

More formally, let `K_0` be the closed span of the orthonormal sequence
`(t_n)` and define on its dense finite span

```text
mu_R(sum_n c_n t_n)=(sum_n c_n)1.                        (6.6a)
```

The coordinates are unique, so `mu_R` is well defined and is exactly raw
multiplication there.  A densely defined operator is closable only if
`x_N->0` and `Tx_N->y` imply `y=0`.  Equation (6.6) therefore proves:

```text
Every fusion multiplication extending the raw rule on this centered
graph-word span is nonclosable.                           (6.7)
```

The identical computation works in the Hilbert `B`-module completion with
`B`-valued inner product: the `t_n` are `B`-orthonormal and the module norm
of their average is `N^(-1/2)`.

This also clarifies why the compact maps (1.4) do not compose into the
desired contraction.  The compact coefficient identity (6.4) creates an
`l^2` family, while multiplication contracts its entire diagonal back to
the same unit vector.  Inserting `E_B` between two blocks would make a
bounded composition, but changes `xy` into a different word and discards
exactly the centered remainder one is trying to detect.

### Every fixed fusion arity fails

The obstruction is not caused by allowing a growing number of factors.
Fix `l>=2`.  Choose, for each `n`, distinct Bernoulli coordinates
`t_(n,1),...,t_(n,l-1)`, disjoint between different `n`, and set

```text
x_(n,j)=r_(t_(n,j))                    (j<l),
x_(n,l)=product_(j<l)r_(t_(n,j)).                       (6.8)
```

All factors are centered unitaries in `H^0`, their product is one, and the
fused tensors

```text
x_(n,1) tensor_B ... tensor_B x_(n,l)                   (6.9)
```

are orthonormal: for `n!=m`, the first `B`-valued coefficient is zero and
the recursive fusion inner product vanishes.  Their averages again have
norm `N^(-1/2)` and product one.  Hence raw `l`-fold multiplication is
nonclosable for every fixed `l>=2`.

## 7. The graph tag and bounded arity do not evade the witness

The two factors in (3.4) already form a separated one-orbit word.  More
generally, fix `d>=2`, distinct signed integers `c_0,...,c_(d-1)`, and choose
`N_n->infinity` so that the finite coordinate sets below are distinct.  Put

```text
Q_n=product_(j<d) alpha^(c_j N_n)(r_0).                 (7.1)
```

Then

```text
min_(i!=j)|(c_i-c_j)N_n|->infinity,
tau(Q_n)=0,       Q_n^2=1,       tau(Q_nQ_m)=delta_(nm) (7.2)
```

after harmless thinning (a common coordinate, if present, cancels in the
last inner product).  Each `Q_n` is a fixed-arity closed alternating word
in powers of the single implementing unitary `u`, with arbitrary signed
gaps.  Replacing `q_n` by `Q_n` in Sections 3 and 6 changes none of the
norm calculations.  Thus the internal off-diagonal graph provenance and a
fixed arity are both present in the adversary.

There is one honest limitation.  The product `Q_n Q_n=1` repeats every
graph coordinate between the two tensor copies.  If a proposed domain
allows only configurations that are globally collision-free across both
copies, this particular contraction is excluded.  For Bernoulli Walsh
characters this is sharp: a product in which every coordinate occurs once
cannot equal one.

But the collision-free restriction is not stable under the operation the
route needs.  Squaring/composing the same directional remainder identifies
the two graph tags.  Keeping independent indices gives the already-proved
iterated limit; setting the indices equal is the missing diagonal limit.
Hence there is an exact dichotomy:

```text
allow repeated tags:  multiplication is nonclosable;
forbid repeated tags: the space has no square representing P^2.           (7.3)
```

Calling the latter restriction “off diagonal” therefore does not prove the
continuity needed for the normal square-zero argument.

## 8. Graph correspondences: fusion is unitary, but limits do not fuse

There is a related construction where fusion itself is perfectly bounded.
It shows why that fact is still insufficient.  Let `G_n=L^2(A)` be the
`A`--`A` graph correspondence

```text
a . xi . b = a xi alpha^n(b).                           (8.1)
```

On bounded vectors its right `A`-valued inner product is
`<xi,eta>_A=alpha^(-n)(xi^*eta)`.  Define

```text
V_(n,m):G_n tensor_A G_m -> G_(n+m),
V_(n,m)(xi tensor_A eta)=xi alpha^n(eta).                (8.2)
```

Balance follows from (8.1).  Moreover

```text
||xi tensor_A eta||^2
 =tau(|eta|^2 alpha^(-n)(|xi|^2))
 =||xi alpha^n(eta)||_2^2,                              (8.3)
```

and vectors `zeta tensor_A 1` map to `zeta`.  Thus (8.2) extends to a
surjective unitary; continuity of this fusion has been proved explicitly.

The distinguished coefficient is

```text
<1,a . 1 . b>=tau(a alpha^n(b)).                         (8.4)
```

Mixing sends (8.4) to the product coefficient as `|n|->infinity`, but

```text
G_n tensor_A G_(-n) is unitarily G_0.                   (8.5)
```

At the equivalent Markov-operator level, `U^n->P_1` weakly while
`U^nU^(-n)=I`, whereas `P_1P_1=P_1`.  Thus coefficient convergence of
graph correspondences is not a topology in which paired fusion is jointly
continuous.  This is the exact off-diagonal graph version of the
diagonal-versus-iterated problem, not a defect in the definition of fusion.

## 9. Invariant and rigged Hilbert spaces

Two natural invariant Hilbertizations illustrate the same alternatives.

First, the diagonal quotient

```text
J_D:A odot A -> L^2(A),       J_D(a tensor b)=ab         (9.1)
```

makes `D(F)=<1,J_DF>` bounded after the quotient norm is imposed.  But its
kernel is not invariant under independent coordinate shifts.  Indeed,
`a tensor 1-1 tensor a` lies in `ker J_D`, while applying shifts `(p,q)`
and then (9.1) gives `alpha^p(a)-alpha^q(a)`, generally nonzero.  Hence
(9.1) supports only the common diagonal action, not the root-coordinate
action whose multi-parameter clusters are required.

Second, one can retain every graph exactly.  For two coordinates set

```text
K=direct_sum_(g in Z)L^2(A),
m_g(a tensor b)=a alpha^g(b),
(pi(F)xi)_g=M_(m_g(F))xi_g.                              (9.2)
```

Every `m_g` is a star homomorphism on the minimal C-star tensor product,
so `||pi(F)||<=||F||_min`.  If `beta_h=id tensor alpha^h` and

```text
(V_h xi)_g=xi_(g+h),                                    (9.3)
```

then a direct calculation gives

```text
V_h pi(F)V_h^*=pi(beta_h F).                            (9.4)
```

Writing `e_g` for the unit vector `1` in the `g`-summand,

```text
tau(a alpha^g(b))=<pi(a tensor b)e_g,e_g>.              (9.5)
```

Thus this invariant Hilbert space recovers all graph correlations and the
implementing shifts form an abelian regular representation.  But the
`e_g` are orthonormal and tend weakly to zero, while their quadratic vector
states in (9.5) may have nonzero weak-star limits.  The passage
`e_g -> <pi(.)e_g,e_g>` is not weakly continuous.  For `r` coordinates,
replace `Z` by `Z^(r-1)` and

```text
m_g(a_0 tensor ... tensor a_(r-1))
 =a_0 product_(j>=1)alpha^(g_j)(a_j);                   (9.6)
```

the same proof recovers every signed word.

For a mixing action, distinct graph joining measures are mutually singular:
an intersection would require a positive-measure fixed set of a nonzero
power of `T`.  Their orthogonality in (9.2) is therefore intrinsic, not an
artificial choice of tags.

A rigged Hilbert triple can place the diagonal in a distribution dual, but
then weak-operator cluster products on the central Hilbert space do not act
continuously on that distribution.  If the norm is strengthened until the
diagonal becomes a Hilbert vector, Lemma 4.1 says the Rademacher tensors
cease to be weakly null.  If the original Hilbert norm is retained, the
diagonal remains outside the space and multiplication is nonclosable.
These are the only two conclusions used here; no blanket impossibility is
claimed for a new nonlinear origin-sensitive construction.

## 10. Exact gap strength, tests, and objections

The proved results exclude any argument with all three properties:

1. twofold mixing is transferred through the ordinary Hilbert/fusion weak
   topology;
2. the raw alternating multiplication or diagonal functional is bounded
   (or merely closable);
3. composition of directional clusters is represented by multiplication in
   one abelian von Neumann algebra.

The obstruction occurs for a Bernoulli shift, which is mixing of all
orders.  It is therefore a no-go for a functional-analytic inference, not a
counterexample to Rokhlin's conjecture.  Equal partitions test spatial
normality; Rademacher graph words test one-orbit provenance, signed gaps,
fixed arity, centered `B`-fusion, and weak `l^2` compactness.  The graph
correspondences test the case where fusion is genuinely unitary rather than
formally assumed continuous.

The only surviving formulation is a map defined on globally separated
tagged words which is not an extension of raw multiplication across the
collision diagonal.  To use normal semisimplicity, one must then prove a
new theorem identifying its independently iterated composition with the
coupled diagonal cluster.  At a least failed order that identification
would make the bad separated correlation vanish, so its strength is the
target implication unless an additional one-generator identity is supplied.

## 11. Comparison with earlier registry mechanisms

This comparison is made only after the independent norm audit above.

* **R-014.**  The exact word formula and fixed compact maps (1.1)--(1.5)
  are the R-014 starting point.  R-077 strengthens its Hilbert-tensor
  warning to an exact dichotomy: module Haagerup multiplication is a
  complete contraction with diagonal norm one, while multiplication on the
  actual centered `B`-Connes fusion is nonclosable.  Thus neither choosing a
  stronger operator-space norm nor balancing over `B` supplies the missing
  joint compactness.
* **R-065.**  R-065 finds an exact higher Poisson cumulant but proves a
  two-block `L^2` capacity barrier using rare spikes.  R-077 needs no spikes,
  unbounded variables, or integrability endpoint: bounded Rademacher
  unitaries already make the raw two-copy contraction nonclosable.  The
  common geometry is the impossible contraction of an infinite `l^2`
  diagonal to one fixed vector.
* **R-066.**  R-066 proves all finite tangent/graph-cube contractions and
  shows that their ordered iterated limits do not control the diagonal.
  R-077 explains why packaging those contractions into one normal abelian
  Hilbert algebra fails at the tensor norm: allow diagonal tag collisions
  and multiplication is nonclosable; forbid them and the square is absent.
  It does not rule out the genuinely new fixed-observable, one-orbit
  compatibility identity demanded by R-066.

## 12. Registry diagnosis

The strongest lemma is (6.5)--(6.7), with the fixed-arity and separated
graph refinements (6.8)--(7.2).  The positive bounded candidate is the
module/normal Haagerup multiplication (3.2)--(3.3), whose exact norm
incompatibility is (3.6)--(3.7).  The route is blocked for raw
operator-space, normal `L^p`, Connes-fusion, graph-correspondence, and
rigged-Hilbert contractions.  Reopen only with a non-diagonal operation
whose continuity is proved from one-generator off-diagonal provenance and
which has a separately proved composition law; merely renorming the tensor
product cannot provide it.
