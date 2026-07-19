# R-374 — Crossed-product mixing masas and the multiletter word boundary

## 0. Verdict

Let

```text
A=L^infinity(X,mu),        alpha(a)=a o T,
M=A crossed_product_alpha Z,
uau^*=alpha(a),            B=W^*(u)=L(Z),
E_B(a u^k)=tau_A(a)u^k.
```

There are three exact facts.

1. Twofold mixing of `T` is equivalent both to the asymptotic-homomorphism
   identity for `E_B` along the distinguished powers `u^n` and to strong
   mixing of the inclusion `B subset M` for every bounded weakly-null
   sequence in `B`.  The quantifiers are **fixed** `x,y in M`; no uniformity
   over moving outer coefficients follows.
2. Every `r`-correlation at arbitrary signed pairwise-separated integer
   positions is the trace of one closed alternating `A-B` word.  For ordered
   positions, the intervening positive powers are exactly the adjacent gaps
   and the last power closes the word.  Vanishing of all such words for fixed
   centered letters is precisely ordinary mixing of order `r`, not a known
   multiletter consequence of masa mixing.
3. Hyperfiniteness, abstract `B`-bimodule mixing, Haagerup or projective
   `L^p` multiplication, Connes fusion, and Popa asymptotic orthogonality do
   not bridge the fixed-coefficient/diagonal-word quantifier.  The sharp
   abstract stress is the Ledrappier `Z^2` algebraic action: it gives a
   hyperfinite finite factor with a strongly mixing masa and an exact
   nonzero separated three-letter word.  It retains a Cartan crossed-product
   origin and loses only the **marked monothetic** requirement that every
   translation in the word be a power of one implementing unitary.

Thus this round gives an exact translation and a negative theorem audit, not
an all-orders proof.  The unresolved statement is still a one-generator,
fixed-letter joint-continuity theorem.  R-077 already contains the
Haagerup/Connes-fusion nonclosability gap; R-374 does not rename it.

## 1. The exact two-letter equivalence

Write `M minus B={x in M:E_B(x)=0}`.  Since mixing implies ergodicity, `B`
is a masa: if `x=sum_k a_k u^k` commutes with `u`, then
`alpha(a_k)=a_k` for every `k`, hence every `a_k` is scalar.  For a
nontrivial standard mixing system the action is free, so `M` is a finite
factor.  Since `A` is abelian and `Z` is amenable, `M` is injective and hence
hyperfinite.

### Proposition 1.1 (mixing, asymptotic homomorphism, strong mixing)

The following are equivalent.

```text
(Mix_2)  For every a,c in A,
         tau_A(a alpha^n(c))-tau_A(a)tau_A(c) -> 0
         as |n|->infinity.

(AH_u)   For every x,y in M,
         ||E_B(xu^n y)-E_B(x)u^nE_B(y)||_2 -> 0
         as |n|->infinity.

(SM_B)   For every bounded net (v_i) in B with v_i -> 0 weakly and
         every fixed x,y in M,
         ||E_B(xv_i y)-E_B(x)v_iE_B(y)||_2 -> 0.
```

It is enough in `(SM_B)` to quantify over weakly-null unitary sequences;
the bounded-net form follows here from the same Fourier calculation.  Thus
the masa is strongly mixing in the standard operator-algebraic terminology.
The property `(AH_u)` is the usual asymptotic-homomorphism property for the
conditional expectation and the chosen Haar generator.

**Proof.**  First take `x=a u^p`, `y=c u^q`, and write in `L^2(B)`

```text
v=sum_(k in Z) vhat(k)u^k,
Delta_(a,c)(j)=tau_A(a alpha^j(c))-tau_A(a)tau_A(c).
```

The crossed-product relations and `B`-bimodularity of `E_B` give the exact
formulas

```text
E_B(xvy)-E_B(x)vE_B(y)
  =sum_k vhat(k) Delta_(a,c)(p+k)u^(p+k+q),              (1.1)

||E_B(xvy)-E_B(x)vE_B(y)||_2^2
  =sum_k |vhat(k)|^2 |Delta_(a,c)(p+k)|^2.              (1.2)
```

With `v=u^n`, (1.1) proves `(Mix_2) iff (AH_u)` first on algebraic
monomials.  For `(Mix_2) implies (SM_B)`, fix `epsilon>0`.  Mixing supplies
a finite `F subset Z` such that

```text
sup_(k notin F)|Delta_(a,c)(p+k)|<epsilon.
```

Weak convergence gives `vhat_i(k)=tau(v_i u^(-k))->0` for each `k in F`,
while Parseval gives `sum_k|vhat_i(k)|^2<=sup_i||v_i||_2^2`.  Splitting
(1.2) over `F` and its complement proves the limit.  Conversely take
`v_i=u^(n_i)` for an arbitrary sequence `|n_i|->infinity`.  Kaplansky
density and

```text
||E_B((x-x')vy)||_2<=||x-x'||_2||v||_infinity||y||_infinity
```

(and its right-hand analogue) extend the formulas to all fixed `x,y in M`.
This proves the proposition.  `QED`

For fixed centered `a,c in A`, the two-letter coefficient operator

```text
K_(a,c):L^2(B)->L^2(B),       K_(a,c)(z)=E_B(azc)       (1.3)
```

is diagonal on the Fourier basis:

```text
K_(a,c)(u^n)=tau_A(a alpha^n(c))u^n.                    (1.4)
```

Hence `(Mix_2)` makes `K_(a,c)` compact.  This fixed-pair compactness is the
complete positive two-letter conclusion.

### No moving-outer-factor uniformity

Let `w in A` be a centered unitary in a nonatomic mixing system and put

```text
x_n=alpha^n(w^*),       y=w.
```

Then `E_B(x_n)=E_B(y)=0`, but

```text
E_B(x_nu^n y)=tau_A(alpha^n(w^*)alpha^n(w))u^n=u^n,
||E_B(x_nu^n y)||_2=1.                                 (1.5)
```

Consequently

```text
sup_{||x||,||y||<=1; E_Bx=E_By=0}||E_B(xu^ny)||_2=1    (1.6)
```

for every `n`.  Any multiletter argument that groups the other letters into
`x_n` or `y_n` has left the quantifiers of `(AH_u)` and `(SM_B)`.

## 2. One trace for every ordered or signed separated tuple

Fix `r>=2`, `a_0,...,a_(r-1) in A`, and arbitrary distinct integers
`s_0,...,s_(r-1)`.  Choose a permutation `pi` and write

```text
t_j=s_(pi(j)),
d_j=t_j-t_(j-1)                         (1<=j<r),
d_r=t_0-t_(r-1)=-sum_(j=1)^(r-1)d_j.                    (2.1)
```

Define the closed alternating word

```text
W_s=a_(pi(0))u^(d_1)a_(pi(1))u^(d_2)...
       a_(pi(r-1))u^(d_r).                              (2.2)
```

Its total `B`-degree is zero.  Direct multiplication gives

```text
W_s=a_(pi(0)) product_(j=1)^(r-1)
          alpha^(t_j-t_0)(a_(pi(j))) in A,

tau_M(W_s)
 =int_X product_(i=0)^(r-1)alpha^(s_i)(a_i)dmu.         (2.3)
```

The last equality is invariance under the common translation `-t_0` and
commutativity of `A`.  Adjoint signs are included by replacing any `a_i`
by `a_i^*`.  Since `W_s in A`, one also has the exact scalar expectation

```text
E_B(W_s)=tau_M(W_s)1.                                   (2.3a)
```

If the positions are ordered,

```text
s_0<s_1<...<s_(r-1),       g_j=s_j-s_(j-1),             (2.4)
```

then (2.2) is exactly

```text
W_s=a_0u^(g_1)a_1u^(g_2)...u^(g_(r-1))a_(r-1)
        u^(-sum_j g_j).                                 (2.5)
```

For an ordered family, pairwise separation is equivalent to

```text
min_(1<=j<r) g_j -> infinity.                           (2.6)
```

For arbitrary signed tuples, sort each row.  There are only `r!`
permutations, so a failed sequence has a subsequence with one fixed `pi`;
no positivity or one-sided-time assumption is inserted.

For fixed letters, ordinary order-`r` mixing is exactly

```text
lim_(R->infinity)
 sup_{s in Z^r, min_(i!=j)|s_i-s_j|>=R}
 |tau_M(W_s)-product_i tau_A(a_i)|=0.                   (2.7)
```

Equivalently, the absolute value in (2.7) is

```text
||E_B(W_s)-product_i tau_A(a_i)1||_2.                   (2.7a)
```

The supremum in (2.7) is only over the integer tuple for the **fixed**
letters.  It is equivalent to convergence along every separated sequence;
it is not the false unit-ball supremum in (1.6).

For measurable sets `E_i`, take `a_i=1_(E_i)`.  Then (2.3) is

```text
mu(intersection_i T^(-s_i)E_i),                         (2.8)
```

up to the harmless opposite convention for `alpha`, and (2.7) becomes the
usual indicator formulation.  Centering `f_i=1_(E_i)-mu(E_i)` gives the
top alternating word.  At a least failed order every proper centered
subword tends to zero by the induction hypothesis, so expansion leaves
exactly the all-centered word.

The passage from indicators or simple functions to bounded signed or
complex functions is uniform over all signed tuples.  If `||f_i||_infinity,
||g_i||_infinity<=C_i`, then telescoping gives

```text
|int product_i alpha^(s_i)(f_i)-int product_i alpha^(s_i)(g_i)|
 <=sum_i ||f_i-g_i||_1 product_(j!=i) C_j.              (2.9)
```

For indicators the right side is at most
`sum_i mu(E_i triangle F_i)`.  Thus no approximation step changes the
ordinary or arbitrary-signed quantifier.

## 3. The genuine positive multiletter consequence is only iterated

Put, after a common shift,

```text
C_(r-1)(s_1,...,s_(r-1))
 =int a_0 product_(j=1)^(r-1)alpha^(s_j)(a_j)dmu.       (3.1)
```

For each **fixed** `s_1,...,s_(r-2)`, twofold mixing gives

```text
lim_(|s_(r-1)|->infinity) C_(r-1)(s_1,...,s_(r-1))
 =tau_A(a_(r-1))C_(r-2)(s_1,...,s_(r-2)).              (3.2)
```

Iterating (3.2), in any prescribed order of the coordinates, yields

```text
lim_(|s_1|->infinity) lim_(|s_2|->infinity) ...
 lim_(|s_(r-1)|->infinity) C_(r-1)(s_1,...,s_(r-1))
 =product_i tau_A(a_i),                                 (3.3)
```

with nested limits read from right to left.  The same statement holds for
indicators and for arbitrary signs by (2.8)-(2.9).

Equation (3.3) is not the diagonal limit (2.7).  For example, at three
letters put

```text
y_h=a_1u^h a_2u^(-h)=a_1alpha^h(a_2) in A.
```

Then

```text
tau(a_0u^g y_hu^(-g))
 =int a_0 alpha^g(a_1)alpha^(g+h)(a_2)dmu.              (3.4)
```

Applying `(AH_u)` as `g->infinity` would require `y_h` fixed.  On a
simultaneous separated row, `h=h_m` and `y_(h_m)` moves.  Separate
compactness of the maps (1.3), even together with all iterated limits, has
exactly this diagonal gap.

## 4. A hyperfinite strongly-mixing-masa word stress

This construction disproves every proposed multiletter theorem whose only
input is a finite algebra, a strongly mixing masa, amenability or
hyperfiniteness, and escape of the marked masa unitaries.

Let

```text
X_2={x in F_2^(Z^2):
       x_(i,j)+x_(i+1,j)+x_(i,j+1)=0 for all (i,j)},    (4.1)
```

with Haar probability, and let `G=Z^2` act by shifts.  The character module
is

```text
R=F_2[s^(+-1),t^(+-1)]/(1+s+t),                         (4.2)
```

which embeds in `F_2(s)` by `t=1+s`.  The action is mixing.  Indeed, if two
fixed nonzero characters correlate at two distinct translations, division
of the resulting equalities in the domain `R` gives

```text
s^p(1+s)^q=1                                            (4.3)
```

for a nonzero `(p,q)`.  The valuations at `s=0` and `s=1` force `p=q=0`,
a contradiction.  Hence a pair of fixed nontrivial characters correlates at
at most one translation, and character density proves mixing.

Form

```text
M_2=L^infinity(X_2) crossed_product G,       B_2=L(G).  (4.4)
```

The proof of Proposition 1.1 works verbatim with Fourier sums over `G`, so
`B_2 subset M_2` is strongly mixing.  It is a masa: a Fourier coefficient
of an element commuting with every `u_g` is invariant under the ergodic
`G`-action and hence scalar.  The action is free, and `G` is amenable, so
`M_2` is the hyperfinite `II_1` factor.

Let

```text
f(x)=(-1)^(x_(0,0)),
g_m=2^m e_1,             k_m=2^m(e_2-e_1).             (4.5)
```

The character `f` is centered.  Frobenius in characteristic two gives

```text
(1+s+t)^(2^m)=1+s^(2^m)+t^(2^m),                        (4.6)
```

and therefore, pointwise almost everywhere,

```text
f alpha_(g_m)(f) alpha_(g_m+k_m)(f)=1.                  (4.7)
```

All of `g_m`, `k_m`, `g_m+k_m`, and every difference between the three
positions `0,g_m,g_m+k_m` escape finite subsets of `G`.  Nevertheless the
closed alternating word satisfies

```text
W_m=f u_(g_m) f u_(k_m) f u_(-(g_m+k_m)),
E_(B_2)(W_m)=tau(W_m)1=1.                               (4.8)
```

The product of the three means is zero.  Thus a strongly mixing masa in a
hyperfinite factor can have an exact bad pairwise-separated three-letter
word.

This stress retains:

* a finite tracial hyperfinite factor;
* a Cartan algebra `L^infinity(X_2)` and a group-measure-space origin;
* a diffuse amenable strongly mixing masa `B_2`;
* commuting marked unitaries, zero total degree, and escape of every proper
  position difference.

It does **not** retain the marked monothetic origin of the target.  The
unitaries in (4.8) are translations in two independent group directions and
are not powers of one canonical implementing unitary.  Abstractly
`L(Z^2)` is a separable diffuse abelian algebra and can be generated by one
measurable unitary after an isomorphism; that is irrelevant.  What is
missing is one group homomorphism `n |-> u^n` whose integer labels are the
actual ordered gaps and whose conjugation on the Cartan algebra is the same
fixed automorphism `alpha^n` at every scale.  Hence (4.8) is not a
counterexample to the `Z` problem; it isolates its last operator-algebraic
datum.

## 5. Audit of the proposed operator mechanisms

### 5.1 Hyperfiniteness and finite sections

The target `M` is already hyperfinite, and the bad abstract model (4.4) is
also hyperfinite, so no theorem phrased only in terms of hyperfiniteness and
masa mixing can imply (2.7).

There is also an exact finite-section obstruction.  For a word (2.2), let
`p_0=0`, `p_j=sum_(ell<=j)d_ell`, `p_r=0`, and let `P_F` compress the
regular crossed-product representation to a finite `F subset Z`.  If every
factor is compressed, then

```text
tr_F(W_(s,F))
 =|intersection_(j=0)^r(F+p_j)|/|F| tau_M(W_s).         (5.1)
```

For `F={0,...,H-1}` and
`D=max_j p_j-min_j p_j=max_i s_i-min_i s_i`, this is

```text
tr_F(W_(s,F))=(1-D/H)_+ tau_M(W_s).                     (5.2)
```

A separated row has `D->infinity`.  Every fixed matrix stage therefore
eventually sees zero, even if the uncompressed trace is one; taking
`H>>D` after seeing the row recovers the trace but exchanges the two limits.
Hyperfiniteness supplies no stage uniform over the moving powers.

### 5.2 `B`-bimodules

The correspondence

```text
H^0=L^2(M) minus L^2(B)                                 (5.3)
```

has vanishing fixed `B`-valued matrix coefficients in the sense of
Proposition 1.1.  Standard mixing-inclusion theorems consequently control
normalizers, finite right-`B`-dimensional subbimodules, corners and matrix
amplifications.  They do not say that raw multiplication of several moving
vectors in `H^0` is jointly weakly continuous.  The model (4.4) has all the
abstract mixing-bimodule consequences and still violates (4.8), so no
inclusion invariant of this kind can be the missing multiletter theorem.

Even if fusion of suitable mixing correspondences is again mixing, the
desired trace is not an ordinary fixed coefficient of the fused module.  It
requires contracting a synchronized diagonal by raw multiplication, which
is the next obstruction.

### 5.3 Haagerup products, noncommutative `L^p`, and Connes fusion

The obstruction here is already R-077, and it occurs inside a genuine
one-generator hyperfinite Bernoulli crossed product.  Let `r_j=alpha^j(r_0)`
be independent Rademacher signs and put

```text
q_n=r_0r_n=r_0u^nr_0u^(-n),       n>=1.                 (5.4)
```

Then `q_n` are centered self-adjoint unitaries and

```text
E_B(q_n^*q_m)=delta_(n,m)1.                              (5.5)
```

In the relative tensor product `H^0 tensor_B H^0`, the vectors

```text
t_n=q_n tensor_B q_n                                    (5.6)
```

are orthonormal, but algebraic multiplication has

```text
m(t_n)=q_n^2=1.                                         (5.7)
```

Thus for `z_N=N^(-1)sum_(n<=N)t_n`,

```text
||z_N||_(fusion)=N^(-1/2) -> 0,       m(z_N)=1.          (5.8)
```

Raw multiplication on Connes fusion is nonclosable, not merely unbounded.

On the other hand, multiplication is a complete contraction on the
Haagerup and balanced Haagerup products.  For the corresponding algebraic
tensor

```text
z_N=N^(-1)sum_(n<=N)q_n tensor q_n,
```

row-column factorization and (5.7) give exactly

```text
||z_N||_h=||z_N||_(hB)=1.                               (5.9)
```

The normal Haagerup topology likewise cannot make this diagonal weakly
null because `tau o m` is continuous and equals one.  Noncommutative
Holder multiplication on projective `L^p` products has the same
dichotomy: norms which make the product bounded retain the collision
diagonal; Hilbert/fusion norms which retain its weak nullity lose the
product.  This is the exact R-077 fusion gap, not a new R-374 gap.

### 5.4 Popa asymptotic orthogonality

One common form of Popa's AOP for `B subset M` states that

```text
x^(1)y_1 is orthogonal to y_2x^(2) in L^2(M^omega)       (5.10)
```

when `x^(i) in B' intersection M^omega` have
`E_(B^omega)(x^(i))=0` and fixed `y_i in M minus B`.
The moving partial product in (3.4) need not lie in
`B' intersection M^omega`; membership would require its one-step
`alpha`-difference to tend to zero in `L^2`, an additional assertion not
provided by mixing.  Thus AOP does not accept the word as input under the
stated hypotheses.

Forcing centrality by Cesaro averaging destroys the ordinary coefficient.
For a bounded `x_m in A`, set

```text
C_N(x_m)=N^(-1)sum_(k=0)^(N-1)u^k x_m u^(-k).           (5.11)
```

Then

```text
||uC_N(x_m)u^*-C_N(x_m)||_2<=2||x_m||_2/N,              (5.12)
```

but for every fixed centered anchor `a_0 in A`,

```text
|tau(a_0C_N(x_m))|
 <=||N^(-1)sum_(k=0)^(N-1)alpha^(-k)(a_0)||_2||x_m||_2
 ->0                                                    (5.13)
```

uniformly over bounded `x_m`, by the mean ergodic theorem.  Centralizing
the moving word therefore changes ordinary diagonal convergence into a
coefficient-erasing average.

There is also a structural reason not to import AOP from mixing.  A
singular masa with Popa AOP is maximal injective, and strong mixing implies
singularity.  Here `M` itself is an injective algebra strictly containing
`B`.  Hence the AOP hypotheses used in maximal-injectivity theorems cannot
follow from ordinary mixing of this hyperfinite crossed-product masa.
Ultrapower asymptotic-orthogonalization theorems which **choose** some
conjugating unitary have the wrong quantifier as well: the required
unitaries are the prescribed powers `u^(s_i(m))`.

## 6. Exact comparison with the earlier operator rounds

* **R-073.**  Gram symmetrization changes the oriented product `NN` into
  the positive square `N^*N`.  Equations (5.6)-(5.8) are the corresponding
  crossed-product manifestation: the synchronized algebraic product is
  not the Hilbert/fusion inner product.  No positive-square identification
  is gained here.
* **R-077.**  It already proves the Haagerup-versus-fusion norm
  incompatibility and nonclosability using (5.4)-(5.9), including fixed
  arity words from one Bernoulli observable.  R-374 invokes that theorem
  unchanged.  Its new content is the exact `(Mix_2)/(AH_u)/(SM_B)`
  equivalence, the strong-mixing-masa stress (4.8), and the hyperfinite/AOP
  quantifier audit.
* **R-142.**  Moving powers of one fixed mixing Koopman unitary can generate
  a faithful multivariable `C(T^k)` in a norm sequence algebra, and moving
  ultrapower observables can carry a pure top law.  This shows that cyclic
  functional calculus alone is not restrictive.  R-374 keeps the sharper
  distinction: the target letters are fixed standard elements, whereas
  both the R-142 top cell and any cancellation such as (1.5) use moving
  outer elements.
* **R-230.**  Even an all-orders-mixing Bernoulli triple correlation can
  lie in `c_0(Z^2) minus B(Z^2)`.  Hence no global Fourier--Stieltjes,
  Herz--Schur, or bounded Hilbert coefficient lift may be inserted to make
  the multiletter word normal.  Masa mixing does not repair that global
  Hilbertization failure.
* **R-246.**  The WAP product `p^*p` is an independent-index iterated limit,
  while same-index inverse cancellation is a different operation.  Connes
  fusion gives a legitimate categorical adjoint square, but (5.8) proves
  that raw same-index multiplication cannot be identified with it by
  continuity.
* **R-250.**  The full graphical WAP hull has literal two-step
  annihilation, yet its abstract stress lacks simultaneous realization by
  powers of one fixed automorphism.  The Ledrappier stress is stronger on
  finite-algebra, Cartan, hyperfinite, and mixing-masa structure, but has
  exactly the same final absence: common cyclic spatialization.
* **R-256.**  Pure-top joining strata admit weak Hilbert embeddings, but
  these do not glue continuously to the singular graph boundary.  Here the
  `B`-correspondence retains fixed coefficient decay, but synchronized
  multiplication across the boundary is nonclosable.  Both statements are
  the same endpoint mismatch, not two separate fusion gaps.

## 7. Exact remaining assertion and strength

For each `r>=3`, the first unavailable operator assertion is

```text
For every fixed a_0,...,a_(r-1) in A and every sequence
s(m) in Z^r with min_(i!=j)|s_i(m)-s_j(m)|->infinity,

tau_M(W_(s(m))) -> product_i tau_A(a_i).                 (7.1)
```

Equivalently, for fixed centered letters the left side tends to zero.
By (2.3), (7.1) is ordinary order-`r` mixing.  Calling it a multiletter
asymptotic-homomorphism theorem does not weaken it.

A genuinely new sufficient lemma would have to use simultaneously:

```text
all B-letters are prescribed powers of one marked u;
Ad(u^n)|_A=alpha^n for the same fixed alpha;
all A-letters are fixed standard elements, not moving representatives;
the partial sums, not merely the total B-degree, remain visible before
raw multiplication.
```

None of strong mixing, hyperfiniteness, abstract bimodule structure,
Haagerup/projective `L^p`, Connes fusion, or Popa AOP supplies that
four-part origin invariant.  The route is closed as an exact negative
audit and may be reopened only with such a new one-generator,
constant-letter joint-continuity identity.

## 8. Standard operator-algebra references checked

The terminology and theorem boundary above agree with the following
primary sources; no search for the Rokhlin conjecture itself was used.

* P. Jolissaint and Y. Stalder,
  [Strongly singular MASAs and mixing actions in finite von Neumann
  algebras](https://arxiv.org/abs/math/0602158).
* J. Cameron, J. Fang and K. Mukherjee,
  [Mixing subalgebras of finite von Neumann algebras](https://arxiv.org/abs/1001.0169),
  especially the equivalence between a mixing group action and mixing of
  its group algebra in the crossed product, and the fixed-coefficient
  bounded weak-null extension.
* A. Sinclair and R. Smith,
  [The Laplacian masa in a free group factor](https://arxiv.org/abs/math/0107076),
  for the conditional-expectation asymptotic-homomorphism terminology.
* P. Jolissaint,
  [Maximal injective and mixing masas in group factors](https://arxiv.org/abs/1004.0128),
  for the strong-mixing/AOP hypotheses and their maximal-injectivity
  consequence.

## 9. Quantifier checklist

* All displayed word formulas allow negative times and arbitrary adjoints.
* Sorting an arbitrary tuple uses only a finite-permutation subsequence;
  ordered adjacent-gap escape is exactly pairwise escape.
* The only supremum used positively is over time tuples for fixed letters,
  as in (2.7).  No estimate is uniform over moving `x,y`.
* Iterated limits (3.3), Cesaro limits (5.13), and ordinary diagonal limits
  (2.7) are kept distinct.
* The Ledrappier word is a counterexample only to abstract mixing-masa
  multiletter claims; its missing marked `Z` origin is explicit.
* Indicator extension uses the tuple-uniform `L^1` bound (2.9), so it covers
  arbitrary signed pairwise-separated rows without a hidden rate.

**Status:** completed exact translation and negative operator-algebraic
audit; no multiple-mixing conclusion.
