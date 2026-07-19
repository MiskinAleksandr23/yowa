# R-428: asymptotic abelianness and the multi-clustering quantifier

## 0. Outcome

Let `(A,alpha,omega)` be a state-preserving `Z`-C-star dynamical system.
There are three very different assertions which are often called strong
clustering or asymptotic independence:

```text
two-point clustering:
  omega(a alpha_n(b))->omega(a)omega(b) for fixed a,b;        (0.1)

two-cluster/repeated-time clustering:
  one fixed word at time 0 separates from one fixed word at time n; (0.2)

unrestricted multi-clustering:
  omega(product_i alpha_(n_i(m))(a_i))->product_iomega(a_i)
  whenever min_(i!=j)|n_i(m)-n_j(m)|->infinity.       (0.3)
```

Norm-asymptotic abelianness upgrades (0.1) to (0.2): it permits all letters
at the same remote time to be commuted together, after which ordinary
two-point clustering applies.  It does **not** supply the induction from
(0.2) to (0.3).  In a classical system `A=L^infinity(X,mu)` all commutators
vanish identically, so any such formal induction would already prove the
Rokhlin multiple-mixing conjecture.

The exact failure is visible at three distinct times.  After ordering and
translating an arbitrary signed row to

```text
0<a_m<b_m,
a_m->infinity,        b_m-a_m->infinity,              (0.4)
```

one has

```text
omega(A alpha_(a_m)(B) alpha_(b_m)(C))
 =omega((alpha_(-a_m)(A)B) alpha_(b_m-a_m)(C)).       (0.5)
```

The first factor in the last pairing moves with `m`.  Two-point clustering
has the quantifiers `for fixed x,y, then n->infinity`; it cannot be applied
to `x_m=alpha_(-a_m)(A)B`.  At a least failed order the two factors in the
analogous last-gap split are weakly null, but a diagonal pairing of two
weakly null sequences need not vanish.

The primary asymptotic-abelian multiple-mixing results checked here are
averaged results.  They prove Cesaro/Folner weak mixing of all orders along
fixed homomorphisms such as `n |-> m_j n`, using van der Corput.  They do not
assert the pointwise limit (0.3) along an arbitrary triangular row.  A
multi-time paper also states a literal equivalence between a repeated-two-
time condition and a hyper-clustering limit.  In the commutative case its
former condition reduces to (0.1), while its latter condition is (0.3).
The displayed regrouping proof is valid for repeated equal-time letters;
at three distinct moving times its next clustering step is exactly (0.5).
Accordingly the target-strength phrase “by a similar argument” is not used
as a theorem here.

Abelian nuclearity and von Neumann injectivity do not add a missing state
identity.  For a separated row the graph pullbacks are star-homomorphisms

```text
Phi_m:A^(tensor_min r)->A,
Phi_m(a_0 tensor ... tensor a_(r-1))
  =product_i alpha_(n_i(m))(a_i).                     (0.6)
```

Two-point mixing says that every two-coordinate marginal of
`omega o Phi_m` tends to product.  Pairwise product marginals do not
determine an `r`-fold state, even on `(C^2)^(tensor r)`: the pure-top parity
states are positive, finite dimensional, nuclear, injective, and nonproduct.
Completely positive finite-rank factorizations approximate fixed elements;
they do not select the product state on their finite-dimensional ranges.

Nor is there a hidden Hilbert-tensor argument.  Pointwise multiplication
from `L2 tensor_2 L2` to `L2` is not closable on a nonatomic probability
space.  On an equal `N`-atom partition, a diagonal tensor has Hilbert norm
`N^(-1/2)` while its product is the constant one.  Nuclearity identifies
C-star tensor norms, not this Hilbert/projective diagonal discontinuity.

Three stresses make the boundary sharp.

1. In every nontrivial mixing system, a centered unitary gives moving
   centered unit vectors whose two-point pairing is identically one.  Thus
   no uniform moving-observable version of (0.1) follows from mixing.
2. The regenerative construction of R-414 gives one all-orders-mixing
   stationary process with exact independence of every proper coordinate
   subfamily and prescribed nonzero, arbitrarily slowly vanishing top
   correlations on separated arithmetic rows.  Hence no finite-stage
   inequality from proper correlations, commutators, positivity, or CP
   approximation can kill the top term.
3. The classical Ledrappier `Z^2` action is twofold mixing, exactly
   commutative, nuclear, and injective, but has a persistent three-point
   parity relation on pairwise escaping group rows.  This is not a one-`Z`
   counterexample; it refutes group-general formal claims.

There are genuine positive statements.  Twofold mixing gives every
**iterated** gap limit.  The averaged asymptotic-abelian theorems give
Cesaro multiple clustering along fixed arithmetic shapes.  Finally, a
uniform past/future mixing coefficient gives unrestricted multi-clustering
by a legal block induction.  That uniform coefficient is strictly stronger
than ordinary two-point mixing and fails when the supremum is taken over the
whole moving unit ball.

Status: the exact signed-row induction, literature quantifiers, tensor/CP
obstructions, and the uniform sufficient theorem are proved.  No
unrestricted order descent is claimed.

---

## 1. Definitions and signed tuple normalization

Let `A` be a unital C-star algebra, `alpha` an automorphism, and `omega` an
`alpha`-invariant state.  We distinguish the following hypotheses.

### 1.1 Three abelianness conditions

Norm asymptotic abelianness is

```text
||[a,alpha_n(b)]|| ->0 as |n|->infinity
for every fixed a,b in A.                             (1.1)
```

A weaker state-strong form, used in parts of the quantum-dynamics
literature, is

```text
omega(s* [a,alpha_n(b)]* [a,alpha_n(b)] s)->0
for every fixed a,b,s in A.                           (1.2)
```

Weak state asymptotic abelianness only tests matrix coefficients of the
commutator.  Condition (1.1) implies (1.2), but the converse is not part of
this audit.

For a classical probability system,

```text
A=L^infinity(X,mu),       alpha(f)=f o T,              (1.3)
```

one has

```text
[a,alpha_n(b)]=0                                          (1.4)
```

for every `a,b,n`.  Thus the classical system satisfies the strongest
possible abelianness before any mixing assumption is made.  This is why
commutator estimates alone cannot solve the remaining problem.

### 1.2 Clustering conditions

Pointwise two-point clustering means

```text
omega(a alpha_n(b))->omega(a)omega(b)                 (1.5)
```

for every fixed `a,b` as `|n|->infinity`.  The sandwich form is

```text
omega(x alpha_n(y) z)->omega(xz)omega(y).             (1.6)
```

For `r>=2`, unrestricted order-`r` clustering means

```text
omega(product_(i=0)^(r-1) alpha_(n_i(m))(a_i))
 ->product_iomega(a_i)                                (1.7)
```

for every sequence satisfying

```text
sep(n(m))=min_(i!=j)|n_i(m)-n_j(m)|->infinity.        (1.8)
```

The product in (1.7) is kept in its displayed order in a noncommutative
algebra.

### 1.3 Arbitrary signed tuples

There are finitely many orderings of an `r`-tuple.  Every subsequence of an
arbitrary signed row has a further subsequence on which one permutation
`pi` orders the times.  Relabel the observables by the same `pi`, then use
state invariance to subtract the least time.  The result is

```text
0=t_0(m)<t_1(m)<...<t_s(m),       s=r-1,
q_j(m)=t_j(m)-t_(j-1)(m)->infinity.                   (1.9)
```

In a noncommutative system, permuting the time labels also permutes the
letters and therefore changes their multiplication order; this must be
recorded rather than silently sorted.  Proving the appropriate limit for
every fixed-order subsequence proves it for the original signed row.  The
classical case is insensitive to the final word order but still requires
the same quantifier argument.

---

## 2. The valid two-cluster theorem

Norm asymptotic abelianness has one clean pointwise consequence.

### Proposition 2.1 (fixed repeated-time words cluster)

Assume (1.1) and (1.5).  For fixed
`x_0,...,x_k,y_1,...,y_k in A`, every word whose letters have only the two
time labels `0,n` has, as `|n|->infinity`, the product of the expectations
of the two time-ordered subwords.  In particular,

```text
omega(X alpha_n(Y) Z alpha_n(S) T)
 ->omega(XZT)omega(YS).                               (2.1)
```

The same conclusion follows under the state-strong condition (1.2) when
the commutator moves used in the fixed word are justified one at a time by
Cauchy--Schwarz.

#### Proof

For the displayed word,

```text
X alpha_n(Y) Z alpha_n(S) T
 =XZ alpha_n(YS)T
   +X[alpha_n(Y),Z]alpha_n(S)T.                       (2.2)
```

The norm of the error is at most

```text
||X||||S||||T|| ||[alpha_n(Y),Z]|| ->0.               (2.3)
```

One more commutator move gives

```text
omega(XZ alpha_n(YS)T)
 =omega(XZT alpha_n(YS))+o(1).                        (2.4)
```

Apply (1.5) to the two fixed elements `XZT` and `YS`.  A finite repeated-
time word is handled by finitely many identical commutator moves.  QED.

In the classical algebra, Proposition 2.1 is simply

```text
int A_0 (B_0 o T^n)dmu -> int A_0 dmu int B_0 dmu,    (2.5)
```

after multiplying all time-zero letters into the fixed function `A_0` and
all time-`n` letters into the fixed function `B_0`.  It is exactly a
two-point statement, regardless of how many repeated letters were used.

### 2.2 Fixed internal shapes

The same proof permits two clusters with fixed bounded internal shapes.  If
`u_i,v_j` are fixed integers and the two cluster centers differ by `n`, then

```text
omega(product_i alpha_(u_i)(a_i)
      product_j alpha_(n+v_j)(b_j))
 ->omega(product_i alpha_(u_i)(a_i))
   omega(product_j alpha_(v_j)(b_j)).                 (2.6)
```

The internal products in (2.6) are fixed observables.  It does not cover a
row in which the internal shapes themselves diverge.

---

## 3. The exact three-time and all-order induction gap

### Proposition 3.1 (the three-distinct-times calculation)

Let `0<a_m<b_m` with both gaps in (0.4) tending to infinity.  In every
state-preserving system,

```text
C_m:=omega(A alpha_(a_m)(B) alpha_(b_m)(C))
 =omega(alpha_(-a_m)(A) B alpha_(b_m-a_m)(C)).        (3.1)
```

If `A,B,C` are centered and (1.5) holds, then

```text
x_m:=alpha_(-a_m)(A)B and x_m* ->0 weakly in the GNS space,
y_m:=alpha_(b_m-a_m)(C)->0 weakly,                    (3.2)
```

but

```text
C_m=omega(x_m y_m)                                   (3.3)
```

is a diagonal pairing of the two moving weakly null sequences.  Neither
(1.1) nor (1.2) makes one of them fixed.

#### Proof

Apply `alpha_(-a_m)` to the product inside the invariant state to obtain
(3.1).  For every fixed `D in A`,

```text
omega(D x_m)=omega(DB alpha_(-a_m)(A))->omega(DB)omega(A)=0, (3.4)
```

using two-point clustering with the fixed element `DB`.  The adjoint case
is identical, and the second weak convergence is ordinary mixing against
every fixed GNS test.  Since `omega(x_my_m)=<x_m*,y_m>` in the GNS
convention, (3.3) is a diagonal Hilbert pairing.  QED.

The Hilbert-space model

```text
x_m=y_m=e_m in l2(N),
e_m weakly ->0,       <e_m,e_m>=1                     (3.5)
```

shows why (3.2) cannot be multiplied.  In the commutative probability
algebra the commutator between `x_m` and `y_m` is already zero, so stronger
abelianness changes nothing in (3.3).

### 3.2 General last-gap split

For the ordered tuple (1.9), write

```text
I_m=omega(a_0 alpha_(t_1)(a_1)...alpha_(t_s)(a_s)).   (3.6)
```

Translation by `-t_(s-1)` gives

```text
I_m=omega(B_m alpha_(q_s(m))(a_s)),                   (3.7)

B_m=alpha_(-t_(s-1))(a_0)
    alpha_(t_1-t_(s-1))(a_1)...a_(s-1).              (3.8)
```

The induction hypothesis at all proper orders may determine
`omega(B_m)`, and at a least failed order it makes `B_m-omega(B_m)1` weakly
null against every fixed test.  It does not make the bounded set `(B_m)`
norm precompact and does not provide a mixing threshold uniform over it.
Applying (1.5) to (3.7) is therefore the missing assertion, not an induction
step.

### Proposition 3.2 (what two-point mixing does prove: iterated gaps)

In a classical mixing system, for fixed bounded `f_0,...,f_s`, every nested
limit obtained by sending the gaps to infinity one at a time equals the
product of the means.  For example,

```text
lim_(q_1->infinity)...lim_(q_(s-1)->infinity)
lim_(q_s->infinity)
 int f_0 product_(i=1)^s T^(q_1+...+q_i)f_i dmu
 =product_i int f_i dmu.                              (3.9)
```

#### Proof

Hold `q_1,...,q_(s-1)` fixed.  The product through `f_(s-1)` is then one
fixed bounded observable, and the last factor is a translate of one fixed
observable.  Two-point mixing sends `q_s` to infinity and extracts
`int f_s`.  Repeat with `q_(s-1),...,q_1`.  QED.

The nested quantifiers in (3.9) permit each new threshold to depend on all
previously fixed gaps.  An arbitrary diagonal `q_j=q_j(m)` permits no such
choice.  This is the precise distinction between iterated/consecutive
clustering and unrestricted multi-clustering.

---

## 4. Audit of the asymptotic-abelian literature

The terminology is not uniform, so the formulas matter more than the
names.

### 4.1 Averaged weak mixing of all orders

Beyers, Duvenhage, and Stroh prove weak mixing of all orders for
asymptotically abelian C-star systems over suitable amenable groups.  Their
model classical conclusion for `G=Z` is

```text
1/N sum_(n=1)^N
 |omega(a_0 product_(j=1)^k alpha_(m_j n)(a_j))
    -product_(j=0)^komega(a_j)| ->0,                  (4.1)
```

for fixed distinct nonzero integers `m_j`.  The hypotheses and conclusion
are explicitly relative to a Folner sequence, and the proof uses a Hilbert-
space van der Corput lemma.  Their more general formula replaces `m_j n`
by distinct fixed group homomorphisms evaluated at the one averaged group
variable.  This is Cesaro weak mixing along fixed arithmetic shapes, not
pointwise convergence and not an arbitrary triangular row.

The earlier theorem of Niculescu, Stroh, and Zsido has the same multiple
weak-mixing/Furstenberg-average character for `Z`.  Duvenhage's Bergelson
paper studies another nonconventional ergodic average.  Strong two-point
mixing implies the weak-mixing hypotheses in the commutative setting, but
removing the average is a separate, unavailable step.

Primary sources:

* [Beyers--Duvenhage--Stroh, The Szemeredi property in ergodic W-star
  dynamical systems](https://arxiv.org/abs/0709.1557), especially the
  displayed classical formula (1.1) and Theorem 4.6.
* [Niculescu--Stroh--Zsido, Noncommutative extensions of classical and
  multiple recurrence theorems](https://math.ucv.ro/~niculescu/articles/2003/NSZ%20JOT%202003.pdf).
* [Duvenhage, Bergelson's theorem for weakly mixing C-star dynamical
  systems](https://arxiv.org/abs/math/0611310).

### 4.2 The repeated-time/hyper-clustering claim

Andries, Benatti, De Cock, and Fannes distinguish the following displayed
conditions.  In present notation their weak clustering is a sandwich limit

```text
omega(X alpha_t(Y) Z)->omega(XZ)omega(Y),             (4.2)
```

their strong clustering is the repeated-two-time limit

```text
omega(X alpha_t(Y) Z alpha_t(S) T)
 ->omega(XZT)omega(YS),                               (4.3)
```

and their hyper-clustering formula lets all distinct time labels and all
their pairwise differences tend to infinity.  The paper states an
equivalence of (4.3) with that hyper formula and sketches commutator
regrouping under the state-strong asymptotic abelianness condition (1.2).

The steps through (4.3) are valid: Proposition 2.1 gives them under norm
asymptotic abelianness, and the paper's Cauchy--Schwarz argument uses (1.2).
The displayed sketch with several letters carrying the **same** remote time
also validly collects them into `alpha_t(YS...)`.

For three distinct labels, however, the required next step is exactly
(3.1):

```text
omega(A alpha_(a_m)(B) alpha_(b_m)(C))
 =omega(x_m alpha_(b_m-a_m)(C)),
x_m=alpha_(-a_m)(A)B.                                (4.4)
```

Condition (4.2) or (4.3) only accepts fixed `X,Z,T,...`; it is not uniform
over `x_m`.  Commutator regrouping can change the order of the three time
blocks but cannot turn two independent moving gaps into one translate of a
fixed block.

This logical boundary is already conclusive in the commutative case.  There
(4.2) and (4.3) both reduce exactly to ordinary twofold mixing, because all
same-time letters multiply.  The literal hyper formula is unrestricted
multiple mixing.  Hence importing the stated equivalence with its full
simultaneous-limit meaning would import the target theorem.  The “similar
argument” after the repeated-time calculation does not prove that diagonal
limit and is not used here.

Source: [Andries--Benatti--De Cock--Fannes, Multi-time correlations in
relaxing quantum dynamical systems](https://arxiv.org/abs/quant-ph/9811064),
formulas (4)--(8) in the arXiv version.

### 4.3 Quantifier classification

The valid conclusions can be summarized as follows.

| Input | Valid conclusion | Missing from (0.3) |
|---|---|---|
| two-point clustering + norm/state-strong asymptotic abelianness | fixed two-time words, including repeated interleavings | a third independently moving time |
| weak mixing + asymptotic abelianness in Folner density | Cesaro multiple weak mixing along fixed homomorphisms | pointwise and arbitrary-row control |
| two-point clustering alone | iterated gap limits | simultaneous diagonal limit |
| uniform past/future clustering | unrestricted multi-clustering | this is an extra uniform hypothesis |

No distinction between minimal and maximal C-star tensor norms changes any
entry in this table.

---

## 5. Nuclear tensor products classify representations, not top states

### 5.1 Exact classical graph homomorphisms

Let `A=L^infinity(X,mu)` and `omega=mu`.  As a C-star algebra, `A` is
abelian and hence nuclear.  For an ordered row define on elementary tensors

```text
Phi_m(a_0 tensor ... tensor a_s)
 =a_0 alpha_(t_1(m))(a_1)...alpha_(t_s(m))(a_s).      (5.1)
```

The ranges commute exactly, so (5.1) is a unital star-homomorphism on the
minimal tensor product.  Nuclearity says that the minimal and maximal
C-star completions agree.  The state

```text
lambda_m=omega o Phi_m                                (5.2)
```

is the law of the graph map

```text
x |-> (x,T^(t_1(m))x,...,T^(t_s(m))x).                (5.3)
```

Twofold mixing gives, for every `i!=j`,

```text
(pr_(i,j))_*lambda_m -> mu tensor mu.                 (5.4)
```

At a least failed order, lower-order mixing gives product on every proper
marginal.  The missing assertion is that these marginal identities force

```text
lambda_m -> mu^(tensor r).                            (5.5)
```

They do not do so in the state space of a nuclear algebra.

### Proposition 5.1 (finite nuclear pure-top states)

For `r>=3` and `-1<=delta<=1`, define on `{-1,1}^r`

```text
lambda_delta(y)=2^(-r)[1+delta product_(i=0)^(r-1)y_i]. (5.6)
```

This is a state on `(C^2)^(tensor r)`.  Every proper marginal is the product
fair-sign state, but

```text
int product_i y_i dlambda_delta=delta.                (5.7)
```

The algebra is finite dimensional, abelian, nuclear, and injective.

#### Proof

Nonnegativity follows from `|delta|<=1`, and the masses sum to one.  Summing
over any omitted sign kills the top character, proving every proper
marginal is uniform.  Equation (5.7) follows by Walsh orthogonality.  QED.

Thus min=max tensor norm says that all star-representations use one C-star
norm; it does not say that a state with product coordinate marginals is the
product state.  The obstruction already lives in the smallest possible
finite-dimensional tensor factor.

For a noncommutative asymptotically abelian system, the ordered product
analogue of (5.1) is only asymptotically multiplicative on fixed algebraic
tensors when the required commutators vanish.  Nuclearity by itself neither
makes the ranges commute nor turns that approximate product map into a
state-selection theorem.  The exactly commutative case is already the
strongest test.

### 5.2 Von Neumann injectivity and graph singularity

As a von Neumann algebra, classical `L^infinity(X,mu)` is injective.  This
provides conditional expectations and semidiscrete completely positive
approximations.  It does not make (5.3) a normal representation of

```text
A bar_tensor ... bar_tensor A=L^infinity(X^r,mu^r).  (5.8)
```

On an atomless space, each finite graph measure `lambda_m` is singular with
respect to `mu^r`.  Even if a cluster state happens to be normal, Proposition
5.1 shows that normality plus all proper product marginals still permits a
top interaction.  Injectivity controls approximation of the algebra, not
uniqueness of a joining state.

---

## 6. Completely positive factorizations and the diagonal map

### Proposition 6.1 (a non-rank-one CP parity channel)

Let `D=C({-1,1})`, give it the fair trace, and define

```text
K_delta:D^(tensor(r-1))->D,

(K_delta g)(x)
 =2^(-(r-1)) sum_(y in {-1,1}^(r-1))
      [1+delta x product_jy_j]g(y).                   (6.1)
```

For `|delta|<=1`, `K_delta` is unital and completely positive.  It sends
every nonconstant proper Walsh character to zero, while

```text
K_delta(product_(j=1)^(r-1)y_j)=delta x.              (6.2)
```

#### Proof

For each `x`, the bracket in (6.1) is a probability density on the finite
set of `y`'s.  Hence `K_delta` is a unital positive map between commutative
C-star algebras and is automatically completely positive.  Summation over
an unused sign kills every proper character.  Direct summation gives (6.2).
QED.

The state `omega(f K_delta(g))` is exactly (5.6).  Therefore a CP
factorization may preserve scalar values on every proper coordinate algebra
and still carry the whole top parity.  Complete positivity is not a
replacement for independence.

Nuclearity gives nets of finite-dimensional ucp factorizations

```text
A --theta_i--> M_(d_i) --eta_i--> A,
eta_i theta_i(a)->a in norm                            (6.3)
```

for each fixed finite test set.  This makes the approximation error uniform
over states, but it supplies no information about which state occurs on
`M_(d_i)`.  Proposition 6.1 is already a zero-error finite-dimensional
factorization with the wrong top state.  Making the factorization depend on
the row also reintroduces the moving-observable threshold from (3.7).

### Proposition 6.2 (Hilbert multiplication is not closable)

On a nonatomic probability space, pointwise multiplication

```text
m:L2(mu) tensor_alg L2(mu)->L2(mu),
m(f tensor g)=fg                                      (6.4)
```

is not closable for the Hilbert tensor norm.

#### Proof

Let `I_(N,1),...,I_(N,N)` be an equal partition and put

```text
F_N=sum_(j=1)^N 1_(I_(N,j)) tensor 1_(I_(N,j)).       (6.5)
```

Then

```text
||F_N||_(L2(mu^2))^2=sum_j mu(I_(N,j))^2=1/N,
m(F_N)=sum_j1_(I_(N,j))=1.                            (6.6)
```

Thus `F_N->0` in the proposed domain while `m(F_N)->1` in the range.  QED.

For `A=C(K)`, diagonal restriction is a contractive star-homomorphism

```text
C(K times K)->C(K),       F |-> [x |-> F(x,x)].       (6.7)
```

This sup-norm fact does not contradict Proposition 6.2: the tensors in
(6.5) have sup norm one.  Nuclear C-star norms therefore give no smallness
in the Hilbert topology in which mixing produces weak-null vectors.

The multilinear correlation form is continuous on the Banach projective
tensor product because

```text
|omega(a_0...a_s)|<=product_i||a_i||.                 (6.8)
```

But pair mixing controls only fixed two-leg slices.  It supplies no decay
in the projective norm of the moving top tensor.  Passing from weak or
injective/Hilbert control to (6.8) would require exactly the missing compact
diagonal estimate.

---

## 7. Moving-block, parity, and regenerative stresses

### 7.1 Uniform mixing over moving observables is false

Let a nontrivial classical mixing system contain a centered unimodular
`h`, so `int h dmu=0` and `|h|=1`.  Put

```text
x_n=alpha_n(conjugate(h)),       y=h.                 (7.1)
```

Both `x_n` and `alpha_n(y)` are centered and weakly null, but

```text
omega(x_n alpha_n(y))=omega(alpha_n(|h|^2))=1.        (7.2)
```

Consequently

```text
sup_(||x||,||y||<=1; omega(x)=omega(y)=0)
 |omega(x alpha_n(y))|=1                              (7.3)
```

whenever such a unitary exists.  The choice `x=x_n` is moving, exactly as
`B_m` moves in (3.7).  This stress is not itself a separated bad higher
row; it proves that the uniformization required by the proposed induction
is unavailable even in Bernoulli systems.

### 7.2 A one-`Z` regenerative finite-stage stress

R-414 constructs, for every `r>=3`, one stationary sign process which is
mixing of every finite order and has these properties:

```text
every set of fewer than r distinct coordinates is iid fair;

E product_(j=0)^(r-1) X_(j m_k)=a_k                  (7.4)
```

on prescribed `m_k->infinity`, for arbitrary nonzero signed `a_k` with
`sum_k|a_k|<infinity`.  The rows are pairwise separated, and by placing
`m_k` far enough out the top correlations can decay more slowly than any
proposed universal distance rate.

For this one actual `Z`-system:

```text
all commutators =0,
all proper coordinate correlation defects =0,
the top defect at row k =a_k !=0.                     (7.5)
```

The process is itself multiple mixing because `a_k->0`.  Thus (7.5) is not
a counterexample.  It sharply rules out every finite-stage inequality of
the form

```text
|top defect| <=F(proper defects, commutator defects),
F(0,0)=0,                                             (7.6)
```

as well as a universal rate derived only from nuclearity, injectivity, or
finite-dimensional CP approximation.

### 7.3 A group-action counterexample to the purely formal theorem

Let `K` be the compact subgroup of `{-1,1}^(Z^2)` defined by

```text
x_(i,j)x_(i+1,j)x_(i,j+1)=1                           (7.7)
```

and let `Z^2` act by shifts on Haar measure.  This action is twofold mixing.
One character proof identifies its dual module with

```text
F_2[s^(+-1),t^(+-1)]/(1+s+t).                         (7.8)
```

Distinct translates of two fixed nonzero characters cannot agree
infinitely often in this integral-domain realization, which gives mixing
by character density.  But Frobenius in characteristic two gives

```text
(1+s+t)^(2^k)=1+s^(2^k)+t^(2^k),                     (7.9)
```

and hence for the coordinate sign `f(x)=x_(0,0)`,

```text
f alpha_(2^k,0)(f) alpha_(0,2^k)(f)=1.               (7.10)
```

The three group positions and all their pairwise differences escape, while
the triple correlation stays one.  The coefficient algebra is classical,
exactly abelian, nuclear, and injective.  Therefore no theorem based only on
these properties and twofold mixing can hold for arbitrary abelian group
actions.

This is a `Z^2` action, not a counterexample for powers of one
transformation.  Restricting to one cyclic subgroup loses the displayed
two-direction relation.  The single-generator provenance is exactly the
remaining Rokhlin boundary.

---

## 8. A genuine classical sufficient theorem: uniform block mixing

The legal induction becomes short once the needed uniformity is stated
explicitly.

Let a stationary process have local algebras `A_[u,v]`, with their union
dense in `L1`, and define the uniform past/future coefficient

```text
beta(R)=sup |omega(ab)-omega(a)omega(b)|,              (8.1)
```

where the supremum is over

```text
a in A_(-infinity,0],   b in A_[R,infinity),
||a||_infinity,||b||_infinity<=1.                     (8.2)
```

### Theorem 8.1 (uniform block mixing implies all orders)

If

```text
beta(R)->0,                                           (8.3)
```

then the shift is mixing of every finite order along every arbitrary signed
pairwise-separated tuple.

#### Proof

First take local bounded observables `f_0,...,f_s`, all supported in
`[-L,L]`, and order/translate their signed row as in (1.9).  Split before the
last time.  The product of the first `s` shifted observables is measurable
to the left of `t_(s-1)+L`; the last is measurable to the right of
`t_s-L`.  After translation, (8.1) gives

```text
|omega(product_(i=0)^s alpha_(t_i)f_i)
 -omega(product_(i=0)^(s-1)alpha_(t_i)f_i)omega(f_s)|
 <=beta(q_s-2L) product_i||f_i||_infinity.            (8.4)
```

The error tends to zero uniformly over the moving first block.  Induction
on `s` gives the product limit.  For arbitrary fixed bounded observables,
approximate each in `L1` by a uniformly bounded local conditional
expectation.  A telescoping product estimate makes the correlation error at
most the sum of the `L1` approximation errors times the other sup norms,
uniformly in all times.  Let the approximation error tend to zero.  Section
1.3 restores the arbitrary signed tuple.  QED.

The theorem is genuinely classical and unrestricted.  Its hypothesis is
not ordinary two-point mixing: (8.1) takes a supremum over whole moving
past/future unit balls.  Equation (7.2) shows why the analogous supremum
over the whole algebra cannot decay for an invertible automorphism.  Useful
versions require a specified local past/future structure and amount to
strong mixing-coefficient, absolute-regularity, `K`, or related uniform
inputs.

One can restate (8.3) operatorially as a uniform norm estimate for the
past-to-future conditional channel.  That is the kind of CP estimate which
does imply multi-clustering.  Semidiscreteness or injectivity alone supplies
approximating CP maps but no decay of this channel norm.

---

## 9. Final classification

1. **Exact formal consequence.**  Norm asymptotic abelianness plus fixed
   two-point clustering proves clustering of arbitrary fixed words carrying
   only two remote time labels.  State-strong asymptotic abelianness supports
   the same fixed-word commutator calculation.

2. **Exact induction obstruction.**  At three distinct times, translation
   gives (3.1), in which the first input to two-point clustering moves.  At
   every higher order the last-gap split is (3.7)--(3.8).  Commutativity can
   reorder this moving block but cannot freeze it.

3. **Known averaged results.**  The checked asymptotic-abelian theorems prove
   Folner/Cesaro weak mixing of all orders along fixed homomorphisms or other
   nonconventional averages.  They do not give pointwise convergence on an
   arbitrary separated triangular row.

4. **Hyper-clustering warning.**  A published repeated-time/hyper-clustering
   equivalence, read literally with a simultaneous `inf|t_i-t_j|->infinity`
   limit, specializes in the commutative case to the target implication.
   Its repeated-time regrouping is valid; the step to three distinct moving
   times requires the unavailable uniform use of clustering in (4.4).

5. **Tensor and CP boundary.**  Abelian nuclearity gives exact graph
   homomorphisms and a unique C-star tensor norm.  Injectivity gives CP
   approximation.  Neither makes a state with all proper product marginals
   product; finite pure-top parity states and the CP channel (6.1) are sharp
   countermodels.

6. **Multiplication boundary.**  The diagonal multiplication map is not
   closable from the Hilbert tensor product to `L2`.  Hence separate weak
   convergence, Hilbert tensor estimates, and finite-rank approximations
   cannot be multiplied without an additional compactness bound.

7. **Realizability audit.**  Moving observables destroy every full-unit-ball
   uniform mixing estimate.  R-414's one all-orders-mixing regenerative
   process rules out finite-stage proper-face inequalities and universal
   rates.  Ledrappier's `Z^2` action refutes the group-general formal claim.
   A persistent bad row for one mixing `Z`-automorphism is not produced.

8. **Positive frontier.**  Two-point mixing proves iterated gap limits;
   van der Corput proves averaged arithmetic-shape limits; uniform
   past/future block mixing proves unrestricted multi-clustering by Theorem
   8.1.  The last hypothesis is the precise extra uniformity, not a
   consequence of commutativity, nuclearity, or injectivity.

No unrestricted multi-clustering theorem is claimed.
