# R-336 — Equivariant atomless Latin shears: factor paths, secret-sharing powers, and the exact origin boundary

## 0. Scope and outcome

Let `(X,B,mu,T)` be a standard invertible probability system and let

```text
F:X times X -> X                                             (0.1)
```

be jointly measurable.  Assume, modulo product-null sets, that

```text
F(Tx,Ty)=T F(x,y),                                          (0.2)
```

and that almost every row and almost every column of `F` is a
measure-preserving mod-zero isomorphism of `(X,mu)`.  Thus `F` is a
measured full Latin operation and `T` is an automorphism of it.  No
associativity, commutativity, mediality, topology on `X`, or finite coding
is assumed.

This note proves the following exact consequences.

1. The Latin shear

   ```text
   S_F(x,y)=(x,F(x,y))                                      (0.3)
   ```

   is a triangular element of the centralizer of `T times T`.  Its orbit
   of the second-coordinate factor is a bi-infinite path of invariant
   factors: every path vertex is independent of and complementary to the
   first-coordinate factor, and every two adjacent path vertices are
   independent complements.  Bare Latin structure says nothing of this
   kind about nonadjacent vertices.

2. Writing `L_x(y)=F(x,y)`, the section map `x |-> L_x` is a mod-zero
   isomorphism from `(X,mu,T)` onto its invariant law in the weak Polish
   space `Aut(X,mu)` under conjugation by `T`.  Evaluation at almost every
   point is also a mod-zero isomorphism.  This is the exact sharply
   transitive structure; an arbitrary centralizer element does not have
   it.

3. Every read-once quasigroup term in `n` independent inputs produces an
   `(n+1)`-fold invariant self-joining all of whose proper marginals are
   product and in which every `n` coordinates determine the last one.  On
   Koopman space this gives, for every `n>=2`, an isometric intertwiner

   ```text
   Delta_n:L2_0(mu) -> L2_0(mu)^(tensor n).                  (0.4)
   ```

   Consequently, if `sigma` is a maximal spectral type of `T` on
   `L2_0(mu)`, then

   ```text
   sigma << sigma^(*n)             for every n>=2.           (0.5)
   ```

   In particular the proposed shear is impossible in every class for
   which `sigma` is singular to one of its convolution powers.  This is a
   genuine special-class obstruction, not a general zero-entropy theorem.

4. A nontrivial finite coordinatewise Latin quotient forces entropy at
   least `log 2`; hence no such quotient exists when `T` is mixing and has
   zero entropy.  This pins the unresolved bare endpoint to an atomless,
   infinite-memory operation.

5. If, in addition, the graph law of this *same untyped operation* is an
   ordinary off-diagonal cluster of `T`, graph origin supplies the missing
   coordinatewise idempotence.  It forces the product-a.e. medial identity

   ```text
   F(F(a,b),F(c,d))=F(F(a,c),F(b,d)).                        (0.6)
   ```

   The measured Toyoda--Bruck rectification of R-128 then gives a compact
   abelian affine model, which is incompatible with nontrivial mixing and
   zero entropy.  Identity (0.6) does **not** follow from the bare shear.

An explicit nonmedial order-six Bernoulli example satisfies (0.1)--(0.3),
is mixing, has no nontrivial eigenfunction, and has a shear of order six.
For it the distance-two factors are neither independent nor complementary.
Thus mixing, centralizer membership, sharp evaluation, and all Latin
divisions do not by themselves force mediality, a compact dynamical factor,
or useful behavior of the powers.  This stress has positive entropy.  No
zero-entropy mixing example and no general positive-entropy conclusion is
asserted here.

The bare zero-entropy question is therefore exactly the measurable,
infinite-width PIJ/Latin endpoint isolated in R-298 and R-327.  The results
below narrow it by exact centralizer, spectral, entropy, and graph-origin
conditions without identifying any of those conditions with the full
multiple-mixing conjecture.

---

## 1. Probability-algebra formulation and the shear

Choose jointly measurable divisions `D_1,D_0:X times X->X` so that

```text
D_1(x,F(x,y))=y,            F(x,D_1(x,z))=z,
D_0(y,F(x,y))=x,            F(D_0(y,z),y)=z                 (1.1)
```

almost everywhere in the appropriate product measures.  Such choices
exist because the row and column maps and their inverses form measurable
fields of probability-algebra isomorphisms.  All subsequent identities are
identities of completed probability algebras.  In particular, no value of
`F` on a graph-null subset of `X times X` is used.

### Proposition 1.1 (exact triangular-centralizer equivalence)

The map `S_F` in (0.3) is a measure-preserving mod-zero automorphism of
`(X times X,mu times mu)` with inverse

```text
S_F^(-1)(x,z)=(x,D_1(x,z)).                                (1.2)
```

It commutes with `T times T`.  If

```text
A=sigma(x),                 C_0=sigma(y),
C_1=sigma(F(x,y)),                                         (1.3)
```

then all three pairs among `A,C_0,C_1` are independent and each pair
generates the whole product algebra.

Conversely, let `S` be a probability automorphism of `X times X` which
fixes `A` pointwise and write, after disintegration,

```text
S(x,y)=(x,L_x y).                                         (1.4)
```

The rows `L_x` are automatically measure-preserving isomorphisms.  The
additional column-Latin assertion is equivalent to

```text
C_0 independent S^(-1)C_0,
C_0 join S^(-1)C_0=B(X times X) mod 0.                     (1.5)
```

Thus membership in the centralizer, even triangular membership, is
strictly weaker than the Latin hypothesis.

#### Proof

Disintegration over `x` proves that (0.3) preserves product measure and
that (1.2) is its inverse.  Equation (0.2) gives

```text
S_F(Tx,Ty)=(Tx,F(Tx,Ty))=(Tx,T F(x,y))
           =(T times T)S_F(x,y).                          (1.6)
```

The pairs `(x,y)` and `(x,F(x,y))` are product because every row preserves
`mu`; their associated maps are isomorphisms because every row is
invertible.  The pair `(y,F(x,y))` is product and generating by the same
argument with the columns.  This proves the first assertion.

For the converse, fixing `A` gives the skew form (1.4), and preservation of
product measure disintegrates to preservation of `mu` by almost every
`L_x`.  The map `(x,y)|->(y,L_x y)` has product image exactly when the two
factors in (1.5) are independent, and it is invertible exactly when they
generate.  Disintegration over `y` then says precisely that
`x|->L_x y` is a measure-preserving isomorphism for almost every `y`.
`square`

### Generic-centralizer stress

For every invertible `T`, including every mixing zero-entropy `T`,

```text
S_0(x,y)=(x,Ty)                                           (1.7)
```

is triangular and commutes with `T times T`.  But
`S_0^(-1)C_0=C_0`, so (1.5) fails maximally on a nontrivial space.  Hence a
proof based only on the size or dynamics of `C(T times T)` has discarded
the decisive row--column hypothesis.

---

## 2. The sharply transitive law of sections

Let

```text
I=Aut(X,mu)                                               (2.1)
```

with its standard weak Polish topology and put

```text
Phi(x)=L_x,                 rho=Phi_*mu,
C_T(L)=T L T^(-1).                                        (2.2)
```

Joint measurability of `F` and `D_1` makes `Phi` Borel as an
`I`-valued map.  Covariance gives

```text
Phi(Tx)=C_T(Phi(x)).                                      (2.3)
```

### Theorem 2.1 (sharp section and evaluation isomorphisms)

The map

```text
Phi:(X,mu,T)->(I,rho,C_T)                                (2.4)
```

is a mod-zero dynamical isomorphism.  With the original jointly measurable
representative used for evaluation, for almost every `y` the map

```text
ev_y:(I,rho)->(X,mu),             ev_y(L)=L(y),            (2.5)
```

is a mod-zero measure-space isomorphism.  The inverse selector

```text
H(y,z)=the unique L in the rho-family with L(y)=z           (2.6)
```

is jointly measurable modulo null sets and obeys

```text
H(Ty,Tz)=C_T(H(y,z)).                                     (2.7)
```

If `V_L f=f o L`, then the weak-operator barycenter is

```text
integral_I V_L d rho(L)=P_1,                              (2.8)
```

where `P_1 f=(integral f dmu)1`.

#### Proof

The column isomorphism says that `(y,F(x,y))` determines `x`.  Since
`F(x,y)=Phi(x)(y)`, the variable `x` is measurable with respect to

```text
sigma(Phi(x)) join sigma(y).                              (2.9)
```

Here `sigma(Phi(x)) subset sigma(x)` and the independent `y` coordinate
contains no information about an `x`-measurable variable beyond
`sigma(Phi(x))`.  Formally, on a product space,

```text
sigma(x) intersect (G join sigma(y))=G                    (2.10)
```

for every completed `G subset sigma(x)`, as follows by conditional
expectation.  Applying (2.10) to (2.9) proves
`sigma(Phi(x))=sigma(x)` modulo null sets.  Standardness turns a generating
factor map into a mod-zero isomorphism, and (2.3) makes it dynamical.

For almost every fixed `y`, the column map `x|->F(x,y)` is a
measure-preserving isomorphism.  Transporting it through (2.4) proves
(2.5), and its measurable inverse gives (2.6).  Equation (2.7) is (0.2).
Finally, for bounded `f,g`,

```text
integral_I <V_L f,g> d rho(L)
 =integral f(F(x,y)) conjugate(g(y)) dmu(x)dmu(y)
 =(integral f dmu) conjugate(integral g dmu),              (2.11)
```

because `(y,F(x,y))` has product law.  This is (2.8).  `square`

If `T` is mixing with zero entropy, then the conjugation system
`(I,rho,C_T)` is itself mixing with zero entropy by (2.4).  R-327 gives an
explicit mixing zero-entropy invariant nonprecompact law under a
conjugation action for which (2.8) fails.  Hence neither the mixing nor the
entropy statement about `rho` may be used without sharp evaluation.

---

## 3. The factor path generated by powers of the shear

For `n in Z`, define

```text
C_n=sigma(L_x^n y),                                      (3.1)
```

using the jointly measurable inverse field for negative powers.  The
choice on exceptional sections is irrelevant.  Since `S_F` fixes `x`,

```text
g(L_x^n y) o S_F=g(L_x^(n+1)y).                          (3.2)
```

### Theorem 3.1 (bi-infinite independent-complement path)

For every `n in Z`:

```text
A independent C_n,             A join C_n=B(X times X),   (3.3)
C_n independent C_(n+1),       C_n join C_(n+1)=B(X times X). (3.4)
```

Every `C_n` is invariant under `T times T`, and the induced action on it is
isomorphic to `T`.  No assertion about `C_n,C_m` for `|n-m|>=2` follows
from the hypotheses.

#### Proof

The map `(x,y)|->(x,L_x^n y)=S_F^n(x,y)` is a product-preserving
isomorphism, giving (3.3).  The pair `C_0,C_1` is independent and generating
by Proposition 1.1.  Applying the probability automorphism `S_F^n` gives
(3.4).  From `L_(Tx)=T L_x T^(-1)` one obtains

```text
L_(Tx)^n(Ty)=T L_x^n(y),                                 (3.5)
```

which proves invariance and identifies the factor action.  `square`

The path interpretation is exact: `S_F` is an automorphism of the product
system, fixing `A` and translating the path `C_n -> C_(n+1)`.  It gives no
convexity, monotonicity, convergence, or independence as the path distance
grows.

### Proposition 3.2 (entropy of the shear is an unrelated invariant)

The invariant factor `A` is pointwise fixed by `S_F`, and disintegration
over it gives

```text
h(S_F)=integral_X h(L_x) dmu(x) in [0,infinity].           (3.6)
```

Moreover `h(L_(Tx))=h(L_x)` almost everywhere.  If `T` is ergodic, there
is a constant `c in [0,infinity]` such that `h(L_x)=c` almost everywhere
and `h(S_F)=c`.

#### Proof

Formula (3.6) is the entropy decomposition of the direct integral
`S_F=integral_X^direct L_x dmu(x)` over its invariant identity base.
Covariance conjugates `L_x` and `L_(Tx)`, and entropy is invariant under
measure conjugacy.  Ergodicity makes the resulting invariant extended-real
function constant.  `square`

There is no equality between (3.6) and `h(T)`.  Section 7 gives a mixing
system with `h(T)=log 6` but `S_F^6=Id` and hence `h(S_F)=0`.

---

## 4. Read-once terms give proper-product joinings of every order

A **read-once quasigroup term** in variables `x_1,...,x_n` is a binary
tree whose internal vertices are labelled by `F` and in which every input
variable occurs exactly once.  Fix, for definiteness,

```text
Q_2(x_1,x_2)=F(x_1,x_2),
Q_n(x_1,...,x_n)=F(Q_(n-1)(x_1,...,x_(n-1)),x_n).          (4.1)
```

Every one-variable section of `Q_n`, with the other variables fixed, is a
composition of row or column sections of `F`; it is therefore a
measure-preserving mod-zero isomorphism.  The divisions compose measurably
along the unique path from that leaf to the root.  Also

```text
Q_n(Tx_1,...,Tx_n)=T Q_n(x_1,...,x_n).                    (4.2)
```

### Theorem 4.1 (all-order perfect-secret self-joinings)

Let `X_1,...,X_n` be independent with law `mu` and put

```text
Z=Q_n(X_1,...,X_n).                                      (4.3)
```

Then the invariant `(n+1)`-fold self-joining

```text
Lambda_n=Law(X_1,...,X_n,Z)                              (4.4)
```

has product law on every proper coordinate family.  Every `n` of its
coordinates determine the remaining coordinate by a measurable map.

#### Proof

Let `J` be a proper subset of the input indices and choose `k notin J`.
For bounded `a=a((X_j)_(j in J))` and bounded `b`, first condition on all
inputs except `X_k`.  The `X_k`-section of `Q_n` preserves `mu`, so

```text
E[b(Z) | (X_j)_(j!=k)]=integral b dmu.                    (4.5)
```

It follows that `Z` is independent of `(X_j)_(j in J)`.  The input family
itself is independent, proving every proper marginal assertion.  If `Z`
is omitted it is computed by (4.1).  If `X_k` is omitted, compose the
appropriate row/column divisions backwards along the tree.  `square`

This theorem is a consequence of one bare operation; it is not an
off-diagonal realization of any of the joinings `Lambda_n`.

---

## 5. Koopman and spectral consequences

Let `H=L2(mu)`, `H_0=L2_0(mu)`, and use the convention

```text
U f=f o T.                                               (5.1)
```

Define

```text
Delta_n f=f o Q_n.                                       (5.2)
```

Since `Q_n` has marginal `mu`, `Delta_n:H->H^(tensor n)` is an isometry.
Equation (4.2) gives

```text
Delta_n U=U^(tensor n) Delta_n.                          (5.3)
```

### Theorem 5.1 (top-Hoeffding comultiplication)

For every `n>=2`,

```text
Delta_n(H_0) subset H_0^(tensor n).                       (5.4)
```

Consequently `U|H_0` is a subrepresentation of
`U^(tensor n)|H_0^(tensor n)`.  If `sigma` is any probability representative
of the maximal spectral type of `U|H_0`, then

```text
sigma << sigma^(*n)                                      (5.5)
```

for every `n>=2`.

In the full tensor power `H^(tensor n)`, the `n` coordinate copies of
`H_0` and the output copy `Delta_nH_0` are mutually orthogonal invariant
subspaces, all unitarily equivalent to `U|H_0`.  Thus `U^(tensor n)`
contains `n+1` orthogonal copies of `U|H_0`.

#### Proof

The tensor Hoeffding decomposition is

```text
H^(tensor n)=direct_sum_(J subset {1,...,n})
             H_0^(tensor J),                             (5.6)
```

with constants in the coordinates outside `J`.  For centered `f`, Theorem
4.1 says that `f(Q_n)` has conditional expectation zero on the sigma-field
of every proper input coalition.  Hence every component in (5.6) except
the top component vanishes, proving (5.4).  Intertwining is (5.3).

The maximal spectral type of the top tensor representation is
`sigma^(*n)`.  A subrepresentation has absolutely continuous maximal type,
giving (5.5).  Finally, each coordinate variable is independent of every
other coordinate and of `Z`, so the centered coordinate and output
subspaces are pairwise orthogonal.  Their intertwining maps are isometries,
which proves the last assertion.  `square`

### Corollary 5.2 (exact spectral exclusion)

If, for some `n>=2`, a maximal spectral type of a nontrivial `T` satisfies

```text
sigma perpendicular sigma^(*n),                           (5.7)
```

then no equivariant measured full Latin operation `F` exists.

This corollary legitimately closes convolution-disjoint spectral classes.
It cannot be applied to an arbitrary mixing transformation: twofold mixing
only says that spectral measures are Rajchman and supplies no implication
(5.7).  Conversely, (5.5) alone supplies neither absolute continuity with
respect to Haar measure nor positive Kolmogorov--Sinai entropy.

---

## 6. Finite coordinatewise quotients force positive entropy

The following self-contained finite theorem records exactly where the
infinite-memory endpoint begins.

### Theorem 6.1 (finite Latin quotient entropy gap)

Let `A` be finite, let `q:A times A->A` be a quasigroup operation on the
essential alphabet, and suppose that a measurable `pi:X->A` satisfies

```text
pi(F(x,y))=q(pi(x),pi(y))                                (6.1)
```

for `mu times mu`-almost every `(x,y)`.  Let `Y_k=pi(T^k x)` be the
stationary factor process.  Then either `Y` is supported on finitely many
periodic trajectories or

```text
h(T,pi)>=log 2.                                          (6.2)
```

In particular, if `T` is mixing and `h(T)=0`, then `pi` is trivial modulo
`mu`.

#### Proof

For independent `x,y`, the three complete processes

```text
Y=(pi(T^k x))_k,
Y'=(pi(T^k y))_k,
Y''=(pi(T^k F(x,y)))_k                                  (6.3)
```

have the same law, are pairwise independent, and obey

```text
Y''_k=q(Y_k,Y'_k)                                        (6.4)
```

for every `k` almost surely.  Equality (6.4) follows from (0.2) and (6.1).

Let `L_l` be the support of the length-`l` block law and let `p_l(w)` be
the probability of `w in L_l`.  For any valid triple of words
`c=q(a,b)` coordinatewise, pairwise independence gives the same full event
probability in two ways:

```text
p_l(a)p_l(b)=p_l(a)p_l(c).                               (6.5)
```

Thus `p_l(b)=p_l(c)`.  Given arbitrary `b,c in L_l`, independence of
`Y',Y''` makes the pair `(b,c)` occur; coordinatewise division then
produces an `a in L_l` with `q(a,b)=c`.  Hence all words in `L_l` have the
same probability.  Write

```text
N_l=|L_l|,                  p_l(w)=1/N_l.                 (6.6)
```

Every length-`l` word has the same number

```text
d_l=N_(l+1)/N_l                                             (6.7)
```

of right extensions.  The allowed extensions after a longer context form
a subset of those after its suffix, so

```text
d_(l+1)<=d_l.                                             (6.8)
```

The `d_l` are positive integers and therefore eventually stabilize at an
integer `d`.  From (6.6)--(6.7),

```text
h(T,pi)=lim_(l->infinity) (log N_l)/l=log d.              (6.9)
```

If `d>=2`, (6.2) follows.  If `d=1`, the block support sizes are eventually
constant, so the process is supported on finitely many periodic
trajectories.  A finite factor of a mixing system is mixing, and a mixing
permutation system is a one-point system.  Hence `pi` is trivial in the
mixing zero-entropy case.  `square`

The theorem assumes an exact fixed finite quotient (6.1).  A merely
measurable `F` can be approximated on large measure sets by finite-window
maps, but the decoder window and the inverse-decoder window may diverge as
the error tends to zero.  Dividing a small global error by the probability
of a long input cylinder destroys (6.5).  No uniform approximation claim is
made here.

---

## 7. A mixing nonmedial stress and the failure of distant shear powers

Let `Q={0,1,2,3,4,5}` with uniform measure and define `f:Q times Q->Q` by
the Latin table

```text
0  4  5  3  1  2
1  2  3  4  5  0
2  0  1  5  3  4
3  1  2  0  4  5
4  5  0  1  2  3
5  3  4  2  0  1.                                      (7.1)
```

Every row and every column is a permutation.  On

```text
X=Q^Z,               mu=uniform^Z,             T=shift,  (7.2)
```

put

```text
F(x,y)_k=f(x_k,y_k).                                    (7.3)
```

Then `T` is Bernoulli, mixing of all orders, and `h(T)=log 6`; (0.1)--(0.3)
hold exactly.  The operation is not medial.  At `(a,b,c,d)=(0,0,1,1)`,

```text
f(f(a,b),f(c,d))=5,
f(f(a,c),f(b,d))=2.                                    (7.4)
```

Thus neither equivariance nor mixing implies (0.6).  Since a Bernoulli
shift is weakly mixing, it has no nontrivial compact factor or eigenfunction;
the existence of the Latin shear does not manufacture one.

For the one-site rows `l_a(b)=f(a,b)`, the cycle decompositions are

```text
l_0: (1 4)(2 5),
l_1: (0 1 2 3 4 5),
l_2: (0 2 1)(3 5 4),
l_3: (0 3),
l_4: (0 4 2)(1 5 3),
l_5: (0 5 1 3 2 4).                                   (7.5)
```

Hence every row has sixth power equal to the identity and

```text
S_F^6=Id,                 h(S_F)=0.                       (7.6)
```

This also demonstrates that the shear entropy is unrelated to `h(T)`.

Let `A,Y` be independent uniform one-site variables.  For the second shear
power the possible values of `(Y,l_A^2Y)` are

```text
Y=0:  {0,1,2},        Y=1: {1,2,3},
Y=2:  {0,2,4},        Y=3: {3,4,5},
Y=4:  {0,4,5},        Y=5: {1,3,5}.                     (7.7)
```

Each of the eighteen displayed pairs has probability `1/18`; the other
eighteen pairs have probability zero.  Therefore `C_0` and `C_2` are not
independent, and `(A,Y)|->(Y,l_A^2Y)` is two-to-one rather than generating.
By contrast, the columns of `a|->l_a^5(y)` are permutations, so the
distance-five pair is again Latin.  There is no monotonicity in the path
distance and no induction from adjacent complements.

All statements remain exact coordinatewise on (7.2).  This is a stress for
bare structural inferences, not a zero-entropy counterexample.

---

## 8. What genuine off-diagonal origin adds

The preceding sections use only the internal operation.  We now add one
separate hypothesis and record its exact force.

Let

```text
lambda_m=(x |->(T^(n_0(m))x,T^(n_1(m))x,T^(n_2(m))x))_*mu (8.1)
```

be ordinary off-diagonal self-joinings, and assume that they converge in
the joining topology to the graph law

```text
Lambda_F=(a,b |->(a,b,F(a,b)))_*(mu times mu).             (8.2)
```

Pairwise separation of the three times is the standard way in which the
first two marginals in (8.2) arise from twofold mixing, but it is not needed
for the algebraic identity below once (8.2) is assumed.

### Theorem 8.1 (coordinatewise idempotence and mediality from origin)

Under (8.1)--(8.2),

```text
(F times F times F)_*(Lambda_F times Lambda_F)=Lambda_F,  (8.3)
```

and consequently (0.6) holds for `mu^4`-almost every `(a,b,c,d)`.

#### Proof

Take independent `x,x'` with law `mu` and put `w=F(x,x')`.  The row
property gives `w_*mu^2=mu`, and covariance gives, simultaneously for the
three fixed times,

```text
F(T^(n_i(m))x,T^(n_i(m))x')=T^(n_i(m))w.                 (8.4)
```

Therefore, exactly at every finite stage,

```text
(F^3)_*(lambda_m times lambda_m)=lambda_m.                (8.5)
```

We justify passage to the limit without assuming continuity of `F`.
For bounded `h_i`, each fixed function

```text
g_i(u,v)=h_i(F(u,v))                                     (8.6)
```

in `L_infinity(mu^2)` can be approximated in `L1(mu^2)` by a finite sum of
rectangle functions.  Every role marginal of
`lambda_m times lambda_m` is `mu^2`, so the telescoping error in the product
`product_i g_i` is bounded uniformly in `m` by the sum of these `L1`
errors.  For rectangle functions convergence factors into two instances of
`lambda_m->Lambda_F`.  Thus

```text
lambda_m times lambda_m -> Lambda_F times Lambda_F         (8.7)
```

for the tests (8.6), and (8.5) yields (8.3).

Two independent samples from (8.2) are

```text
(a,b,F(a,b)),             (c,d,F(c,d)).                   (8.8)
```

Their coordinatewise output is

```text
(F(a,c),F(b,d),F(F(a,b),F(c,d))).                         (8.9)
```

By (8.3), (8.9) has law `Lambda_F`, which is supported on the graph of
`F`.  Its third coordinate must therefore equal `F` of its first two,
giving (0.6).  `square`

### Corollary 8.2 (homogeneous hard graph endpoint is excluded)

Assume in addition that `T` is mixing, has zero entropy, and `X` is
nontrivial.  Then (8.1)--(8.2) cannot hold.

#### Proof

The operation has all measured divisions and is medial by Theorem 8.1.
The a.e. parastrophic rectification theorem of R-128 identifies the
probability algebra with Haar measure on a compact metrizable abelian group
and writes `F` in affine quasigroup form.  Equivariance makes `T` an affine
automorphism of this compact group.  Mixing excludes every nonzero finite
orbit in the dual action, so the linear part is ergodic.  Rokhlin's compact
abelian automorphism theorem then gives positive entropy on a nontrivial
group, contradicting `h(T)=0`.  `square`

The order-six example shows why (8.3) is an additional hypothesis: its
bare graph law is not fixed by coordinatewise `F`, exactly because (7.4)
fails.  In a typed hard joining the role spaces and section operations need
not be one common `F`; applying one binary operation coordinatewise is then
not even licensed.  The homogeneous theorem must not be silently promoted
to that typed setting.

---

## 9. Exact boundary and theorem-strength classification

Suppose now that `T` is mixing and `h(T)=0` and that a bare `F` satisfying
(0.1)--(0.2) exists.  What has been proved is:

```text
sharp conjugation law and evaluation:              Theorem 2.1;
adjacent independent-complement factor path:        Theorem 3.1;
proper-product deterministic joinings for all n:    Theorem 4.1;
sigma << sigma^(*n) for all n:                      Theorem 5.1;
no nontrivial exact finite Latin quotient:           Theorem 6.1. (9.1)
```

None of these statements supplies one of the following without an extra
hypothesis:

```text
mediality or associativity of F;
precompactness of the section or displacement family;
closure of that family under independent composition;
a compact or abelian factor of T;
a nontrivial eigenfunction;
positive entropy, the K-property, or Bernoullicity;
independence/complementarity of C_n and C_m for |n-m|>=2.  (9.2)
```

The finite-width PIJ theorem and Theorem 6.1 close continuous/sliding-block
and exact finite quotient versions.  R-128 closes medial full-Latin
operations.  R-327 shows that mixing and zero entropy of the conjugation law
alone do not give precompactness, while the sharp positive-entropy Latin
example there and Section 7 show that sharp evaluation alone does not give
it either.  R-306 shows that bare parastrophic displacement cocycles do not
give convolution idempotence.

Consequently a general contradiction would require a new result specific
to the simultaneous package

```text
mixing zero entropy
+ sharp evaluation/barycenter
+ all Latin divisions
+ infinite-memory covariance.                            (9.3)
```

Proving from (9.3) that a displacement group is compact, that a nontrivial
finite Latin quotient exists, or that entropy is positive would settle
this special measurable PIJ/Latin endpoint.  None of those implications is
recorded as proved here.  This endpoint is narrower than unrestricted
multiple mixing; in an actual off-diagonal homogeneous graph, Theorem 8.1
already supplies the stronger medial identity and closes it.

---

## 10. Quantifier, convergence, and null-set audit

1. Rows and columns are asserted only almost everywhere and are understood
   as probability-algebra isomorphisms.  Joint divisions are chosen before
   iteration.
2. Evaluation at a point of an abstract `Aut(X,mu)` class is used only
   through the original jointly measurable representative and then only
   for almost every evaluation point.
3. Negative powers in the factor path use the jointly measurable row
   inverse.  No diagonal substitution into a product-a.e. identity is made.
4. Every read-once term contains each input once.  A term with a repeated
   variable need not have measure-preserving sections and is not covered.
5. The spectral conclusion is absolute continuity with respect to a
   convolution power, not equivalence, Haar absolute continuity, spectral
   simplicity, or a statement about entropy.
6. The finite entropy gap requires the exact coordinatewise quotient
   (6.1).  Approximate finite-window decoders are not upgraded to exact
   quotients.
7. The Bernoulli order-six construction has positive entropy and is not a
   counterexample to any zero-entropy assertion.
8. Theorem 8.1 assumes ordinary convergence to the graph law of the same
   untyped operation.  Its passage to the limit uses fixed `L1(mu^2)`
   rectangle approximation with an error uniform in `m`; it is not a
   moving-observable or common-scale exchange.
9. Pairwise separation, negative times, and normalization of one time are
   irrelevant to the algebra in Theorem 8.1; they enter only when deriving
   the proper-product limit from twofold mixing.
10. No generic centralizer theorem, arbitrary pairwise-independent joining,
    or typed factor operation is substituted for the exact Latin shear.

Status: completed for the stated lemmas.  The bare mixing zero-entropy
existence/nonexistence question is not resolved by these lemmas.

