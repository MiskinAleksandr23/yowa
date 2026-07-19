# R-584: sparse decimation renormalization and affine-semigroup limits

## 0. Verdict

Let `nu` be the law of one stationary mixing binary process on
`Omega={-1,1}^Z`, and put

```text
lambda_L=(D_L)_*nu,             (D_L x)_j=x_(Lj).       (0.1)
```

For a divisibility scale chain `L_(N+1)=a_N L_N`, the exact
renormalization identity is

```text
lambda_(N+1)=(D_(a_N))_*lambda_N.                       (0.2)
```

Every cluster law of `lambda_(L_N)`, with `|L_N| -> infinity`, is
stationary and has product two-coordinate marginals.  When `a_N=a` is
constant, an **ordinary full limit** is `D_a`-invariant.  An arbitrary
subsequence cluster need not be invariant: its successor is the possibly
different cluster `D_a lambda`.  Scale-Cesaro cluster laws are invariant,
by the exact telescoping identity

```text
D_a[(1/M) sum_(N<M) lambda_N]-(1/M) sum_(N<M) lambda_N
                  =(lambda_M-lambda_0)/M.              (0.3)
```

The principal conclusion of this round is that these exact properties are
not rigid enough.  There is an explicit law `alpha` on `{-1,1}^Z` with all
of the following properties simultaneously:

```text
alpha is shift stationary;
(D_a)_*alpha=alpha                 for every nonzero integer a;
every two distinct coordinates are independent fair signs;
the joint shift--decimation semigroup action is ergodic;
E_alpha X_0 X_1 X_2=1/8.                               (0.4)
```

It is obtained from Haar `(x,t) in T^2` by

```text
X_n=f(x+nt),                                             (0.5)
```

for an explicit balanced eight-cell sign function `f`.  Thus translation
invariance, invariance under **all** multiplicative decimations, pairwise
product marginals, and even ergodicity of the whole affine semigroup do not
force the product law or a zero top coefficient.  In particular,

```text
E_alpha X_0 X_(2^N) X_(2^(N+1))
=E_alpha X_0 X_(5^N) X_(2*5^N)=1/8                    (0.6)
```

at every scale.  The model is not shift mixing, and it is not asserted to
be a decimation orbit limit of one fixed mixing source.  It therefore does
not give a counterexample to multiple mixing.  It exactly identifies the
information lost when one retains only the affine-semigroup limit law.

There is nevertheless a quantitative surviving lemma.  If `p` is a fixed
nonzero Laurent polynomial over `F_2`, and `q` is a finite polynomial with

```text
p q=1+u^ell,       w=wt(q),                             (0.7)
```

then every stationary fair pairwise-independent law satisfies

```text
|E chi_p| <= 1-1/w.                                    (0.8)
```

For `h=1+u+u^2`, take `q=1+u` and `ell=3`; hence

```text
|E X_0X_1X_2| <= 1/2.                                  (0.9)
```

Consequently twofold mixing gives the genuine uniform restriction

```text
limsup_(|L|->infinity)
 |E_nu X_0 X_L X_(2L)| <= 1/2.                         (0.10)
```

This excludes hard periodic XOR limits, but not soft limits such as (0.4).
No legal iteration upgrades (0.10) to zero.  In particular, the full law
does not close under a scalar top-coefficient recursion.

The extra common-source requirement is infinite-depth: all `lambda_N` in
(0.2) must arise from one mixing `nu`.  It is invisible to every fixed
finite scale window.  Indeed every stationary finite-alphabet law is a
weak limit of mixing regenerative laws.  Hence, for each fixed `K`, the
first `K` decimation levels of the affine model can be approximated
simultaneously by the first `K` levels of a mixing source.  What is not
obtained is one source working for all levels.  An origin-specific theorem
must therefore use unbounded scale depth or a uniform mixing/locality
estimate; compactness at finitely many scales cannot supply the missing
contradiction.

---

## 1. Exact rescaled laws

### 1.1 Sequence conventions

Let `sigma` be the left coordinate shift,

```text
(sigma x)_j=x_(j+1).
```

For every nonzero `L in Z`, define `D_L` by (0.1).  Direct substitution
gives

```text
D_a D_L=D_(aL),
sigma D_L=D_L sigma^L.                                  (1.1)
```

Thus if `nu` is `sigma`-invariant, then `(D_L)_*nu` is also
`sigma`-invariant.  If `nu` is mixing, then `(D_L)_*nu` is mixing: it is a
factor of `(Omega,nu,sigma^L)`, and every nonzero power of a mixing
automorphism is mixing.  This last fact is a property of every finite
level; it is not closed under weak limits.

For a finite Laurent polynomial

```text
p(u)=sum_k p_k u^k in F_2[u,u^(-1)],
chi_p(x)=product_(k:p_k=1) x_k,                         (1.2)
```

one has the exact pullback formula

```text
chi_p(D_Lx)=chi_(p(u^L))(x),
widehat(lambda_L)(p)=widehat(nu)(p(u^L)).               (1.3)
```

This is the precise connection between a fixed rescaled filter `p` and a
sparse physical filter `p(u^L)`.

An intercept does not change the law.  If

```text
(D_(L,b)x)_j=x_(b+Lj),                                  (1.4)
```

then `(D_(L,b))_*nu=(D_L)_*nu` by stationarity.  Equivalently, multiplying
`p(u^L)` by a monomial changes only the common physical translate of its
support.

### 1.2 Pairwise-product cluster marginals

The statement is not special to signs.  Let `nu` be the stationary law of
a finite-alphabet mixing process with one-coordinate marginal `m`.  If
`|L_N| -> infinity` and `lambda_(L_N) -> lambda`, then for `i!=j` and
one-coordinate events `A,B`,

```text
lambda{x_i in A,x_j in B}
=lim_N nu{x_(L_N i) in A,x_(L_N j) in B}
=m(A)m(B),                                               (1.5)
```

because `|L_N(i-j)| -> infinity`.  Hence all two-coordinate marginals of
`lambda` equal `m tensor m`.

For a fair sign source this says

```text
E_lambda X_i=0,
E_lambda X_iX_j=0                 (i!=j).               (1.6)
```

It says nothing by itself about a three-coordinate cylinder.  This is
exactly the first nontrivial multiple-mixing issue, not its resolution.

### 1.3 The two sparse divisibility chains

Put `h(v)=1+v+v^2`.  Over `F_2`,

```text
h(v^2)=h(v)^2,                                           (1.7)
h(v^5)=h(v) [1+v+v^3+v^4+v^5+v^7+v^8].                 (1.8)
```

Thus both

```text
P_N=h(u^(2^N)),       P_N=h(u^(5^N))                    (1.9)
```

are weight-three divisibility chains.  Their rescaled laws satisfy,
respectively,

```text
lambda_(N+1)=D_2 lambda_N,
lambda_(N+1)=D_5 lambda_N.                              (1.10)
```

Here and below `D_a lambda` abbreviates `(D_a)_*lambda`.

Divisibility alone must not be confused with decimation.  For a general
chain `P_(N+1)=P_NQ_N`, the syndrome maps obey

```text
Phi_(P_(N+1))=Phi_(Q_N) Phi_(P_N),                      (1.11)
```

but there need not be integers `a_N,b_N` for which

```text
P_(N+1)(u)=u^(b_N) P_N(u^(a_N)).                        (1.12)
```

Only a substitution relation such as (1.12) produces a coordinate
decimation law.  Bounded weight of the `P_N` does not repair this typing
gap, and cancellations can make the weights of the quotients `Q_N`
unrelated to the displayed row weights.

---

## 2. Ordinary, subsequential, and Cesaro scale limits

Let `K` be the compact metrizable space of stationary laws on the full
shift.  Each `D_a:K->K` is continuous.

### Proposition 2.1 (the exact constant-ratio ledger)

Suppose `lambda_(N+1)=D_a lambda_N` for one fixed nonzero integer `a`.

1. If the full ordinary sequence `lambda_N` converges to `lambda`, then
   `D_a lambda=lambda`.
2. If only `lambda_(N_k)->lambda`, then

   ```text
   lambda_(N_k+1)->D_a lambda.                           (2.1)
   ```

   No equality between these two cluster laws follows.
3. Every weak cluster of

   ```text
   bar(lambda)_M=(1/M)sum_(N=0)^(M-1)lambda_N            (2.2)
   ```

   is `D_a`-invariant.

**Proof.**  Continuity proves the first two assertions.  For the third,
(0.3) holds as an identity of signed measures.  Against any continuous
test `F` of sup norm at most one, its right side has absolute value at most
`2/M`.  Pass to a cluster subsequence.  QED.

The distinction in item 2 is real even inside stationary process laws.
Let `eta_w` be the uniform law on the seven shifts of the periodic word

```text
w=0000011.
```

Decimation by two cycles three distinct necklace laws:

```text
0000011 -> 0001001 -> 0000101 -> 0000011                (2.3)
```

up to cyclic rotation.  Each subsequential limit is sent to the next; none
is individually fixed.  The Cesaro law of the three-cycle is fixed.  This
example is only a limit-exchange stress, not a mixing or pairwise-product
model.

### 2.1 What positivity survives averaging

Let `c_N=int chi_p d lambda_N`.  If

```text
c_N>=rho>0               for every sufficiently large N, (2.4)
```

then every scale-Cesaro cluster has `p`-coefficient at least `rho`.  If one
knows only `|c_N|>=rho`, cancellation may destroy the averaged coefficient;
if badness occurs only on a sparse subsequence, Cesaro averaging may dilute
it to zero.  Thus (2.4), often obtained from a Fourier-square or sign
normalization, is essential for retaining the defect in an invariant
Cesaro law.

Even under (2.4), the output is an invariant **averaged** law.  It does not
prove ordinary convergence of `c_N`, and it cannot replace the ordinary
correlation limit required by multiple mixing.

### 2.2 Varying ratios

Suppose the ratios `a_N` lie in a finite set `A`.  Along a common
subsequence of Cesaro endpoints, define subprobability measures

```text
Theta_a=lim_M (1/M)sum_(N<M:a_N=a) lambda_N.            (2.5)
```

Then the only unconditional balance identity is

```text
bar(lambda)=sum_(a in A)Theta_a
           =sum_(a in A)D_a Theta_a.                    (2.6)
```

Indeed, the second sum is the Cesaro average of `lambda_(N+1)`, whose
difference from the first is `(lambda_M-lambda_0)/M`.  Formula (2.6) does
not imply `D_a bar(lambda)=bar(lambda)` for any individual label `a`.
Equivalently, empirical edge laws on

```text
{(eta,a,D_a eta):eta in K,a in A}                       (2.7)
```

have equal incoming and outgoing marginals, but their conditional endpoint
laws may depend on `a`.  For infinitely many ratios there is not even a
finite-label decomposition without an additional tightness or
compactification argument.

---

## 3. Signed scales and affine maps

Let `R` denote reflection, `(Rx)_j=x_(-j)`.  Then

```text
D_(-L)=R D_L=D_L R.                                     (3.1)
```

Stationarity does not imply reflection invariance.  Hence a general filter
and its reversed filter can have different cluster coefficients.  For the
palindromic `h`,

```text
h(u^(-L))=u^(-2L)h(u^L),                                (3.2)
```

so stationarity removes the monomial and the scalar triple coefficient is
orientation independent.  For a nonpalindromic filter one must retain the
reflection or pass to fixed-sign subsequences and then verify both signs.

Shift and dilation generate the integer affine maps

```text
(A_(a,b)x)_n=x_(an+b),       a!=0.                      (3.3)
```

Their composition is

```text
A_(a,b) A_(c,d)=A_(ca,cb+d)                             (3.4)
```

with the displayed operator convention.  A law invariant under the shift
and every `D_a` is invariant under all `A_(a,b)`.  Section 5 shows that even
this full affine invariance is insufficient.

---

## 4. Hard-root exclusion and a quantitative soft gap

The hard endpoint can be excluded with only pairwise independence.  The
following form is useful for every fixed rescaled filter.

### Theorem 4.1 (binomial multiple bound)

Let `lambda` be a stationary law of fair signs with product
two-coordinate marginals.  Let `p` be a nonzero Laurent polynomial which
is not a monomial.  Since multiplying `p` by a monomial only translates its
character, first normalize its lowest exponent to zero.  Choose a finite
polynomial `q` and `ell>=1` such that

```text
p q=1+u^ell,
w=wt(q).                                                 (4.1)
```

Then

```text
|widehat(lambda)(p)| <= 1-1/w.                          (4.2)
```

Such a `q` always exists.  The normalized `p` has constant term one, so the
class of `u` is a unit in the finite ring `F_2[u]/(p)` and some positive
power of it equals one.

**Proof.**  Put

```text
Y_j=chi_(u^j p),             rho=E Y_j.                 (4.3)
```

Stationarity makes the mean independent of `j`.  Polynomial multiplication
and (4.1) give the pointwise identity

```text
product_(j:q_j=1)Y_j=X_0X_ell.                          (4.4)
```

The right side is a fair sign, because the two coordinates are independent,
so the product on the left equals `-1` with probability `1/2`.  If
`rho>=0`, that event is contained in the union of the `w` events
`{Y_j=-1}`.  Therefore

```text
1/2 <= w(1-rho)/2.
```

If `rho<0`, replace every `Y_j` by `-Y_j`; its product still has mean zero,
and the same argument applies to `-rho`.  This proves (4.2).  QED.

For `h=1+u+u^2`,

```text
h(1+u)=1+u^3.                                           (4.5)
```

Thus `w=2` and (0.9) follows.  There is also a particularly transparent
local proof.  With

```text
Y_n=X_nX_(n+1)X_(n+2),
```

one has

```text
Y_nY_(n+1)=X_nX_(n+3),       E Y_nY_(n+1)=0.            (4.6)
```

Positivity of `P(Y_n=Y_(n+1)=-1)` and
`P(Y_n=Y_(n+1)=1)` gives `-1/2<=E Y_n<=1/2`.

### Corollary 4.2 (a legal restriction on sparse correlations)

Let `nu` be a stationary fair mixing sign law and `|L_N|->infinity`.
Then, for every `p,q,ell,w` as in Theorem 4.1,

```text
limsup_N |widehat(nu)(p(u^(L_N)))| <= 1-1/w.            (4.7)
```

**Proof.**  Extract a subsequence attaining the limsup and then a weak
cluster of its rescaled laws.  Section 1.2 gives pairwise-product
marginals, (1.3) identifies the coefficient, and Theorem 4.1 applies.
QED.

This is a strict hard-root exclusion.  It cannot be iterated to zero:
Theorem 5.1 supplies a fixed point of every decimation with a nonzero soft
coefficient.

### 4.1 Periodic XOR is exactly the forbidden hard endpoint

Choose independent fair signs `A,B` and repeat the length-three word

```text
(A,B,AB).
```

The resulting law is stationary and satisfies

```text
X_nX_(n+1)X_(n+2)=1,
X_(n+3)=X_n.                                            (4.8)
```

It is invariant under `D_a` whenever `gcd(a,3)=1`, in particular under
`D_2` and `D_5`.  The three coordinates in one period are pairwise
independent, but coordinates at distance three are equal.  Hence it fails
the required product two-coordinate marginals.  A convex mixture of this
law with iid fair signs has lag-three correlation equal to the mixture
weight, so pairwise independence kills the hard component completely.

More generally, if `|E chi_p|=1`, then `chi_(u^n p)` is deterministic at
every translate.  Multiplying the finitely many translated relations in a
binomial certificate (4.1) makes `X_nX_(n+ell)` deterministic, contradicting
pairwise-product marginals.  This is the qualitative hard-root argument;
Theorem 4.1 records its quantitative content.

---

## 5. A pairwise-independent affine fixed point with a soft top moment

Let `T=R/Z` with Haar measure.  Split it into the eight half-open cells
`I_j=[j/8,(j+1)/8)`, and define the balanced sign function

```text
f=+1 on I_2 union I_5 union I_6 union I_7,
f=-1 on I_0 union I_1 union I_3 union I_4.              (5.1)
```

For Haar-independent `(x,t) in T^2`, set

```text
X_n=f(x+nt),       n in Z,                              (5.2)
```

and denote its law by `alpha`.

### Theorem 5.1 (exact affine stress)

The law `alpha` has all the properties in (0.4).

**Stationarity and decimation invariance.**  The shift corresponds on the
parameter torus to

```text
S(x,t)=(x+t,t),                                         (5.3)
```

which preserves Haar measure.  Decimation by `a!=0` corresponds to

```text
delta_a(x,t)=(x,at).                                    (5.4)
```

Multiplication by a nonzero integer is a surjective endomorphism of the
circle and preserves Haar measure.  Therefore `alpha` is shift invariant
and `D_a alpha=alpha` for every nonzero integer `a`.

**Pairwise independence.**  For `n!=m`, the homomorphism

```text
(x,t) |-> (x+nt,x+mt)                                   (5.5)
```

has integer determinant `m-n`, is surjective on `T^2`, and sends Haar
measure to Haar measure.  Its two outputs are independent Haar points.
Since `f` is balanced, `(X_n,X_m)` is a pair of independent fair signs.

**The top moment.**  Write

```text
x=(J+s)/8,       t=(K+r)/8,
J,K in Z/8Z,     0<=s,r<1.                              (5.6)
```

The two carries are

```text
c_1=floor(s+r),            c_2=floor(s+2r).             (5.7)
```

The four nonempty carry regions all have area `1/4`.  For the sign vector
`epsilon_j=f|I_j`, the corresponding discrete averages are

```text
(c_1,c_2)       (0,0)   (0,1)   (1,1)   (1,2)
(1/64)sum_(J,K) epsilon_J epsilon_(J+K+c_1)
                         epsilon_(J+2K+c_2)
                    1/4      0       0       1/4.       (5.8)
```

Hence

```text
integral_(T^2) f(x)f(x+t)f(x+2t) dxdt=1/8.             (5.9)
```

The checker evaluates both the rational polygon areas and all 256 discrete
terms.  A Fourier form of the same identity is

```text
sum_(k in Z) fhat(k)^2 conjugate(fhat(2k))=1/8.         (5.10)
```

**Joint affine-semigroup ergodicity.**  It is enough to use `S` and one
`delta_a` with `|a|>=2`.  If `F(x,t)` is invariant under `S`, then for
almost every irrational `t`, ergodicity of the rotation `x |-> x+t` makes
`F(x,t)=G(t)`.  Invariance under `delta_a` gives `G(at)=G(t)`.  The map
`t |-> at` is Haar ergodic: the Fourier coefficient of a nonconstant
invariant function is forced successively to indices divisible by every
power of `a`, hence is zero.  Thus `F` is constant.  Every jointly invariant
set in the process factor pulls back to such a set, so the induced affine
semigroup action on `(Omega,alpha)` is ergodic.  QED.

### 5.1 Why this does not supply a mixing source

The additive shift of `alpha` is not ergodic.  Indeed, for irrational `t`,
the Birkhoff average of the local triple observable is

```text
G(t)=integral_T f(y)f(y+t)f(y+2t)dy.                    (5.11)
```

Translation continuity in `L^1` makes `G` continuous.  It satisfies
`G(0)=integral f=0`, whereas `integral G(t)dt=1/8`; hence it is nonconstant.
The limit (5.11) is a nonconstant shift-invariant observable of the coded
process.  Thus `alpha` is not shift mixing and is not a candidate
counterexample to the original problem.

It is, however, an exact countermodel to each of the implications

```text
pairwise independent + D_2-invariant               => iid,
pairwise independent + all-D_a-invariant           => iid,
the preceding hypotheses + affine-semigroup ergodic => iid.  (5.12)
```

The extra adjective “ergodic” must specify the acting semigroup: joint
affine ergodicity does not imply ergodicity of its additive subgroup.

### 5.2 Soft mixtures

Let `beta` be iid fair Bernoulli measure and put

```text
alpha_theta=(1-theta)beta+theta alpha,       0<=theta<=1. (5.13)
```

Every `alpha_theta` is stationary, invariant under every nonzero
decimation, and has pairwise product coordinate marginals, while

```text
E_(alpha_theta) X_0X_1X_2=theta/8.                     (5.14)
```

For `0<theta<1` this law is not affine-semigroup extreme; the endpoint
`alpha` already shows that extremality under the joint semigroup does not
remove the soft moment.

### 5.3 A false scalar renormalization closure

The canonical noisy `h`-recurrence provides a useful algebra audit.  Take
an iid sign syndrome of mean `b`; over each syndrome sequence choose the
uniform one of the four solutions of the two-sided recurrence
`X_nX_(n+1)X_(n+2)=E_n`.  Equivalently, average uniformly on the fibers of
the surjective cellular map `Phi_h`.  The resulting stationary law has
Fourier coefficients

```text
widehat(nu_b)(hq)=b^(wt(q)),
widehat(nu_b)(p)=0 if h does not divide p,       0<b<1. (5.15)
```

At the top filter,

```text
widehat(D_2 nu_b)(h)=widehat(nu_b)(h(u^2))=b^3.         (5.16)
```

It is tempting to declare `D_2 nu_b=nu_(b^3)`.  This is false.  Test
`h(1+u)`:

```text
[h(1+u)](u^2)=h(u^2)(1+u^2)
             =h [h(1+u^2)],
wt(h(1+u^2))=4.                                        (5.17)
```

Thus the left law has coefficient `b^4`, whereas `nu_(b^3)` would have
coefficient `b^6`.  The top scalar does not parametrize the renormalized
law.  Any claimed soft-to-hard iteration must control the full law and all
overlap cancellations, not only one Fourier coefficient.

---

## 6. What remains of the common mixing origin

For constant ratio `a`, the exact origin property is

```text
lambda_N=D_(a^N)nu
```

for one fixed **shift-mixing** `nu`.  Each finite-level law is mixing, all
levels are linked by the same deterministic decimation, and the target
coefficient is evaluated without scale averaging.  Weak passage to an
invariant cluster loses the first and third facts:

* mixing is not weakly closed;
* an invariant Cesaro law remembers only the average orbit balance;
* a subsequential cluster need not be invariant;
* even all finite cross-scale copies are determined merely by
  `(x,D_ax,D_(a^2)x,...)`, which the affine fixed point already satisfies.

The simple two-state Markov chains with flip probability tending to zero
are mixing at every stage and converge to the nonergodic mixture of the two
constant sequences.  Thus “weak limit of mixing laws” alone adds no
ergodicity.

There is a stronger finite-depth statement.

### Proposition 6.1 (mixing finite-depth approximation)

Let `lambda` be any stationary law on a finite alphabet.  Given finitely
many cylinder tests, `epsilon>0`, and finitely many decimations
`D_(b_1),...,D_(b_K)`, there is a stationary shift-mixing law `nu` such that

```text
|int F d(D_(b_j)nu)-int F d(D_(b_j)lambda)|<epsilon     (6.1)
```

for every selected test and every `j`.  In particular, if `D_a lambda` is
`lambda`, the first `K` laws

```text
nu,D_a nu,...,D_(a^K)nu                                 (6.2)
```

can be made simultaneously arbitrarily close to `lambda` on any prescribed
finite windows.

**Proof.**  It suffices to prove that mixing laws are weakly dense among
stationary finite-alphabet laws, since every `D_b` is continuous.  Fix a
large `M`.  Take an iid bi-infinite sequence of renewal blocks whose lengths
are `M` and `M+1`, both with positive probability.  Conditional on a block
length `ell`, mark that block by an independent word sampled from the
`ell`-coordinate marginal of `lambda`.  Use the equilibrium renewal version:
the block containing the origin is length-biased and the origin is uniform
inside it.

This marked renewal process is stationary.  It is mixing because successive
blocks are independent and the interarrival distribution is aperiodic
(`gcd(M,M+1)=1`); the standard renewal coupling separates two fixed windows
with an error tending to zero as their distance grows.  A fixed radius-`R`
window crosses a renewal boundary with probability at most
`(2R+1)/M`.  Conditional on not crossing a boundary, its law is exactly the
corresponding marginal of `lambda`, by stationarity of `lambda`.  Letting
`M->infinity` proves weak density and hence (6.1).  QED.

Apply this to the affine law `alpha`.  Every fixed finite-scale argument can
be stressed by a genuinely mixing source whose displayed scale laws and
top moments are as close to (0.4) as desired for as many predetermined
levels as desired.  The approximation source depends on the depth.  Taking
one source valid for all depths would produce the very persistent sparse
correlation that the route is trying to exclude; Proposition 6.1 does not
perform that illicit diagonalization.

---

## 7. Exact frontier for a renormalization proof

For the chains `h(u^(2^N))` and `h(u^(5^N))`, the rigorous implications are

```text
one fixed mixing source
  => an exact one-sided D_2- or D_5-orbit of mixing laws
  => pairwise-product marginals in every scale cluster
  => a hard top gap |rho|<=1/2;

uniform nonnegative bad coefficients
  => a D_2- or D_5-invariant scale-Cesaro law
     with the same soft lower bound.                              (7.1)
```

The affine model satisfies everything on the right side, simultaneously
for `2` and `5`, with `rho=1/8`.  It also satisfies all deterministic
finite cross-scale identities and is jointly affine-semigroup ergodic.
Therefore a successful continuation must use a property not contained in
the right side of (7.1).

One sufficient new statement would be an **infinite-depth mixing-ancestor
exclusion**: prove that no shift-mixing `nu` can have a decimation orbit
whose fixed top coefficient stays bounded away from zero forever.  For
`h`, that assertion is exactly decay of

```text
E_nu X_0X_(a^N)X_(2a^N)                                (7.2)
```

along the lacunary arithmetic progressions.  It is a genuine ordinary
correlation assertion, not a consequence of affine invariance or of the
hard gap.  Even if established for these configurations, a separate
local-to-global mechanism would still be required for arbitrary
pairwise-separated time tuples and all finite orders.

The route should be reopened only with a mechanism that uses unbounded
scale depth while retaining the one fixed source—for example, a uniform
entropy increment, a fixed local detector extracted from all depths, or an
ordinary (not Cesaro) contraction of the full renormalized law.  Replacing
that mechanism by “pairwise-independent affine fixed points are product” is
invalid by Theorem 5.1.

---

## 8. Quantifier and limit audit

1. **Pairwise separation.**  A fixed rescaled coordinate pair `i!=j`
   corresponds to the physical gap `|L_N(i-j)|`, which tends to infinity in
   both signs.  No assumption that all physical times are positive is used.

2. **Common translations.**  Monomial factors and intercepts are removed
   only by stationarity.  Reflection is retained for negative scales unless
   the filter is palindromic up to a monomial.

3. **Ordinary versus Cesaro.**  Invariance of a full ordinary limit and
   invariance of a scale-Cesaro limit are separate statements.  Neither
   gives ordinary convergence of the original correlations.  A lone
   subsequence cluster is not declared invariant.

4. **Constant versus varying substitutions.**  The telescoping fixed-point
   identity uses one fixed `D_a`.  Varying ratios yield only the labelled
   balance (2.6).  Plain polynomial divisibility yields a syndrome factor,
   not a coordinate decimation.

5. **Hard versus soft.**  Pairwise-product marginals exclude deterministic
   polynomial recurrences and give the quantitative bound (4.2).  No
   equality case or Jensen argument is available for a coefficient strictly
   inside the unit ball.

6. **Ergodicity.**  The affine stress is ergodic for the joint semigroup but
   not for the additive shift.  Weak limits of the mixing finite-level laws
   need not preserve either mixing or shift ergodicity.

7. **Limit exchange.**  Conditional expectations, invariant projections,
   and ergodic decompositions of the limit law are not pulled back through
   `lambda_N -> lambda` without a uniform estimate.  The top coefficient is
   continuous; invariant sigma-fields are not.

8. **Finite-depth approximation.**  Proposition 6.1 permits one mixing
   approximant for each prescribed depth.  It does not produce one source
   for all depths and is not diagonalized into such a source.

9. **Scope.**  Formula (7.2) concerns one restricted three-term
   configuration.  Its decay, even if proved, would not by itself establish
   arbitrary configurations or all orders.

## 9. Status

The sparse-renormalization identities, the binomial hard gap, the periodic
and scalar-closure audits, the exact affine-semigroup countermodel, and the
finite-depth mixing approximation are complete.  They classify the
invariant-limit route and isolate the common-source information it loses.
No order descent is claimed.

Checker: `verify_r584_sparse_decimation.py`.
