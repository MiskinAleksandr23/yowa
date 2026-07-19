# R-620: scalar provenance, exact finite completions, and the noncompact memory boundary

## 0. Verdict

Let `T` be mixing, let `r>=3` be the least failed order, and write a
signed bad row as

```text
n_0(m)=0,
ell_m(v)=sum_(i=1)^(r-1) v_i n_i(m),
min_(i!=j)|n_i(m)-n_j(m)|->infinity.                 (0.1)
```

R-617 retained the limiting rational field but deliberately forgot the
moving scalar maps `ell_m`.  Restoring all of them reveals one genuine
piece of extra structure, but it does not give an order drop.

The extra structure is the **constant-reader scalar inverse system**.  At
every stage and every direction, all observations are made in one fixed
stationary name process:

```text
Z_(m,v,q,j)=f_j o T^(ell_m(v)+q).                     (0.2)
```

Consequently, scalar collisions at different stages identify literal
translated copies of the same probability algebra, and all finite
stage/name diagrams are restrictions of one projectively consistent
family of block laws.  An abstract `Q^s` field need not have either
cross-stage identification.

This property survives exactly.  Its finite truncations, however, are not
distinguishing.  The main theorem is stronger than the moving-observable
local universality of R-266:

> For every finite partition name of a mixing transformation and every
> `K`, the canonical `K`-step Markovization is a primitive finite-state
> Markov shift, hence mixes of every finite order, and has exactly the same
> block laws through length `K+1`.

Thus any finite collection of row stages, with the **same fixed readers**,
the exact same signed integer times, and every kernel, order, residue,
carry, Freiman, Plucker, and collision identity, has an exact realization
inside an all-orders-mixing system.  The Markov state space and its mixing
threshold depend on the largest retained span.  A compactness argument
therefore sees only benign finite completions while their mixing moduli
escape.

The arithmetic audit is equally sharp.

1. After bounded relations are removed, stabilized signs give an ordered
   free abelian group.  Any finite part of any such order can be realized
   simultaneously with any prescribed finite residue/carry data by one
   integer homomorphism.
2. Mixed-radix scalar maps are Freiman isomorphisms on any prescribed
   finite box.  Their exact rank-one kernels have shortest vectors tending
   to infinity, so every bounded kernel diagram is free.
3. Finite cross-stage coefficient matrices have only the ordinary
   determinantal/Plucker identities.  Their rows can be chosen arbitrarily,
   and every finite row history is interpolated by integer-valued
   polynomials.  The minors act on dynamics only through coefficients which
   move with the other stage.
4. Cross-stage collision identities are real but can be removed on every
   bounded direction catalogue by a collision-free subsequence.  The
   nonlinear row `(0,m,m^2)` has visible collisions, while a superlacunary
   thinning does not; neither branch is universal.

There is one valid positive local-to-global criterion.  If the canonical
Markovizations of the fixed finite name converge back to that name in
Ornstein's `bar-d` metric, then the name mixes of every finite order.  A
stationary coupling makes the comparison uniform over all time tuples.
This criterion is not a restatement of the desired order-`r` limit, but
ordinary qualitative mixing supplies only weak convergence of the
Markovizations, not `bar-d` convergence.

Exact noisy simplex recurrences make the boundary concrete.  For any
single scalarized simplex cell there is a primitive binary register chain
whose cell law is

```text
2^(-r)(1+theta product_i x_i),        |theta|<1,       (0.3)
```

with every proper marginal product.  Taking taps `(0,m,m^2)` or
superlacunary taps gives a constant defect in all-orders-mixing systems
whose memory and system change with the stage.  At the hard endpoint the
register becomes a finite linear recurrence and is nonmixing.  This is
exactly the finite Ledrappier/rational-simplex boundary, not a
counterexample for one fixed `T`.

No scalar local-to-global invariant forcing an order drop follows from the
audited data.  The surviving assertion must control the infinite
constant-reader inverse system by a topology stronger than weak block
convergence, or produce a fixed lower-order witness from it.  Merely saying
that the inverse-limit name is product on the selected cell is the original
multiple-mixing assertion and is not progress.

---

## 1. The complete scalar-provenance object

Choose centered bounded `f_0,...,f_(r-1)` with

```text
c_m=int product_(i<r) f_i o T^(n_i(m)) dmu -> c!=0.  (1.1)
```

Common translation gives `n_0=0`; no positivity or ordering is assumed.
For `d=r-1`, put

```text
a(m)=(n_1(m),...,n_d(m)) in Z^d,
ell_m(v)=a(m) dot v.                                  (1.2)
```

The stage map is a genuine homomorphism `Z^d->Z`.  In a fixed
nonprincipal ultrapower it gives

```text
ell_*:Z^d -> *Z,       ell_*(v)=[ell_m(v)],
bar_ell:Z^d -> (*Z)/Z.                                (1.3)
```

The bounded-relation subgroup is

```text
L={v:ell_m(v) is bounded on a chosen subsequence}.    (1.4)
```

As in R-266, diagonal thinning makes every element of `L` eventually
constant and every element outside `L` escape in modulus.  The subgroup
`L` is primitive, its eventual values form a homomorphism `b:L->Z`, and
after removing this fixed cocycle the quotient

```text
G=Z^d/L                                                (1.5)
```

is free.  There are homomorphisms `alpha_m:G->Z` with

```text
|alpha_m(g)|->infinity       for every fixed g!=0.    (1.6)
```

The new audit keeps more than the limiting `G` field.  Fix a finite
partition `P` refining finite-valued approximations to all the `f_i`, and
write its stationary name as

```text
X_t=P(T^t x),       t in Z.                           (1.7)
```

For a finite direction catalogue `F`, offset catalogue `Q`, and stage
prefix `M`, define

```text
W(M,F,Q)={ell_m(v)+q: m<=M, v in F, q in Q}.          (1.8)
```

The scalar diagram is the joint law `mu_W` of the single name `(X_t)` on
this set, together with the labelled map `(m,v,q)->ell_m(v)+q`.

### Proposition 1.1 (cross-stage collision groupoid)

If

```text
ell_m(v)+q=ell_l(w)+p,                                (1.9)
```

then the two labelled nodes in (1.8) are the same coordinate algebra.  For
every fixed reader `phi` on the partition alphabet,

```text
phi(X_(ell_m(v)+q))=phi(X_(ell_l(w)+p))               (1.10)
```

pointwise.  If the readers differ, both are still functions of the same
translated partition coordinate.  Restriction in `M,F,Q` makes these
finite diagrams a projective inverse system whose limit is the one
stationary name law `mu`.

This is not part of an arbitrary higher-rank stationary field.  It is the
first exact scalar-provenance property not already present in the static
R-617 tangent.

The property alone is weak.  In the relation-free quotient its nontrivial
finite collision graph can be thinned away.

### Lemma 1.2 (collision-free triangular thinning)

Let `F_1 subset F_2 subset ...` be finite subsets exhausting `G` and
containing zero.  There is a subsequence `m_j` such that

```text
alpha_(m_j) is injective on F_j,
alpha_(m_j)(F_j\{0}) is disjoint from
  union_(l<j) alpha_(m_l)(F_l),
min_(g in F_j\{0})|alpha_(m_j)(g)|>j.                 (1.11)
```

#### Proof

For injectivity, every difference `g-h` in the finite set
`F_j-F_j`, `g!=h`, escapes by (1.6).  Each `alpha_m(g)`, `g!=0`, also
escapes and hence eventually avoids the finite set of values used at
earlier selected stages.  Choose `m_j` after all these finitely many
thresholds.  QED.

The original joining limit is unchanged by subsequences.  Consequently a
universal proof cannot rely on a fixed bounded cross-stage collision.  It
must use the complete infinite constant-reader compatibility even in the
collision-free branch.

## 2. Order, residues, and carries are independent finite data

After another thinning, the signs of `alpha_m(g)` stabilize for every
fixed nonzero `g`.  They define a translation-invariant total order on
`G`, as in R-266.  Retaining congruences does not couple this order to the
field law.

For `q>=2`, write signed Euclidean division as

```text
alpha_m(g)=q k_(m,q)(g)+rho_(m,q)(g),
0<=rho_(m,q)(g)<q.                                   (2.1)
```

Modulo `q`, `rho_(m,q)` is a group homomorphism `G->Z/qZ`.  The integer
quotient has the exact carry rule

```text
k(g+h)=k(g)+k(h)+floor((rho(g)+rho(h))/q).            (2.2)
```

Thus carries are definable from the residue homomorphism; they are not an
additional cocycle invariant.  Compatible residue systems are coefficient
vectors in `hat Z^k`.

### Theorem 2.1 (order--profinite interpolation)

Let `G=Z^k` have any translation-invariant total order.  Fix

* a finite set `E` of positive elements;
* a finite set `F` of distinct directions;
* a separation bound `R`;
* a modulus `Q` and an arbitrary homomorphism
  `rho:G->Z/QZ`.

There is an integer homomorphism `a:G->Z` such that

```text
a(e)>0                         (e in E),
|a(g)-a(h)|>R                  (g!=h in F),
a(g)=rho(g) mod Q              (g in G).              (2.3)
```

#### Proof

Include in `E` the positively oriented version of every nonzero difference
from `F-F`.  The finite cone generated by these positive elements is
pointed: otherwise an integer sum of positive elements would be zero.
Rational separation gives an integer linear functional `b` strictly
positive on this enlarged `E`.  Choose any integer coefficient lift `a_0`
of `rho` and put

```text
a=a_0+Q N b.                                         (2.4)
```

For sufficiently large `N`, the second term dominates on the finite
catalogue, giving all signs and separations, while the residue is unchanged.
QED.

Diagonalizing Theorem 2.1 over finite catalogues and moduli realizes any
chosen order and any chosen compatible profinite coefficient vector at the
same time.  Therefore neither oriented-matroid covectors nor rational-root
carries distinguish scalar tangents on finite diagrams.

## 3. Escaping rank-one kernels and Freiman universality

At every stage, `ell_m:Z^d->Z` has an exact rank-`d-1` kernel unless
`d=1`.  This looks stronger than an abstract rank-`d` action, but its
shortest nonzero vector may escape.

For a base `B`, put

```text
kappa_B(v_1,...,v_d)=v_1+Bv_2+...+B^(d-1)v_d.         (3.1)
```

If `|v_i|<B/2` and `kappa_B(v)=0`, the largest nonzero digit dominates the
sum of all lower digits, a contradiction.  Hence every nonzero vector in
`ker kappa_B` has `l-infinity` norm at least `B/2`.  The visible kernel
relations, such as

```text
B e_i-e_(i+1),                                        (3.2)
```

move to unbounded coefficient complexity.

### Theorem 3.1 (finite Freiman scalarization)

Let `F subset [-L,L]^d` and let `h>=1`.  If

```text
B>2hL+1,                                              (3.3)
```

then `kappa_B` is a Freiman `h`-isomorphism on `F`: for
`v_1,...,v_h,w_1,...,w_h in F`,

```text
sum_i kappa_B(v_i)=sum_i kappa_B(w_i)
 iff
sum_i v_i=sum_i w_i.                                  (3.4)
```

#### Proof

The difference vector has every coordinate bounded by `2hL`.  If its
largest nonzero coordinate is the `j`th, the leading contribution has
modulus at least `B^j`, while the sum of the lower contributions is at most

```text
2hL (B^j-1)/(B-1)<B^j.                               (3.5)
```

So scalar equality forces the difference vector to vanish.  The converse
is homomorphicity.  QED.

After clearing a common denominator, this applies to every finite rational
direction diagram.  It preserves exactly every specified support sum,
finite Laurent product, and additive circuit of bounded degree.  Scaling
`kappa_B` enlarges all physical gaps without changing any equality.

This is the finite Kronecker substitution behind the Ledrappier and
rational-simplex stresses.  A finite diagram cannot see the global kernel
which certifies that the target is one-dimensional.

## 4. Plucker identities and polynomial row histories

Take finitely many stages and form the coefficient matrix

```text
A=(a_i(m))_(m,i).                                     (4.1)
```

Its minors obey the ordinary determinantal identities.  For example, the
`2 by 4` minors satisfy

```text
p_12 p_34-p_13 p_24+p_14 p_23=0.                     (4.2)
```

There is no further restriction: the rows `a(m)` of a finite integer
matrix are arbitrary scalar homomorphisms.  Even asking for one nonlinear
formula through a finite history adds no obstruction.

### Proposition 4.1 (integer-valued polynomial interpolation)

For arbitrary vectors `a(0),...,a(M) in Z^d`, there are
integer-valued polynomials `p_i(t)` such that

```text
(p_1(j),...,p_d(j))=a(j),       0<=j<=M.              (4.3)
```

Explicitly,

```text
p_i(t)=sum_(q=0)^M Delta^q a_i(0) binom(t,q).         (4.4)
```

Every coefficient in the Newton expansion is an integer, so `p_i(t)` is
integer for every integer `t`; Newton interpolation proves (4.3).

Equation (4.2) therefore supplies no finite local-to-global restriction.
More importantly, a minor such as

```text
a_i(m)a_j(l)-a_j(m)a_i(l)                             (4.5)
```

acts on the dynamics only after using the other stage's coefficients as
dilations.  Those coefficients move with `m,l`.  R-606 licenses fixed
dilations, not this synchronized moving substitution.  Passing (4.2)
through a correlation would be an unlicensed exchange of same-index and
iterated limits.

## 5. Exact fixed-reader Markov completion

This section is the main finite-model theorem.

Let `mu` be the stationary name law of a finite partition of a mixing
transformation, on a finite alphabet `A`.  For `K>=1`, let

```text
S_K={u in A^K:mu[u]>0}.                               (5.1)
```

For overlapping words

```text
u=a_0...a_(K-1),
v=a_1...a_(K-1)b,                                    (5.2)
```

define

```text
P_K(u,v)=mu[a_0...a_(K-1)b]/mu[a_0...a_(K-1)],        (5.3)
```

and put it equal to zero for nonoverlapping states.  Its stationary vector
is

```text
pi_K(u)=mu[u].                                        (5.4)
```

### Theorem 5.1 (canonical finite-prefix completion)

The finite Markov chain `(S_K,pi_K,P_K)` is irreducible and aperiodic.
Its two-sided stationary Markov shift is invertible and mixes of every
finite order.  With the coordinate reader

```text
z(u)=u_0,                                             (5.5)
```

its output process `nu_K` satisfies

```text
(nu_K)_[0,J]=mu_[0,J]        for every J<=K.          (5.6)
```

Equivalently, all interval laws of length at most `K+1` agree exactly.

#### Proof

Stationarity of `mu` gives (5.4), and

```text
pi_K(u)P_K(u,v)=mu[a_0...a_(K-1)b],                  (5.7)
```

which proves (5.6).

Every state with positive `pi_K` is recurrent in the finite stationary
chain.  If there were two closed communicating classes, the class of the
current `K`-block in the original name process would be a nonconstant
shift-invariant random variable.  Mixing implies ergodicity, so there is
only one class.

If this irreducible class had period `q>1`, split it into cyclic classes
`C_0,...,C_(q-1)`.  For `omega=exp(2 pi i/q)`, the function

```text
Phi(x)=omega^j  when x_[0,K-1] in C_j                 (5.8)
```

would satisfy `Phi o shift=omega Phi`.  A mixing process has no nonconstant
unit-modulus eigenfunction.  Hence `q=1`, so the chain is primitive.

For a primitive finite transition matrix, `P_K^n` converges to the
rank-one stationary projection.  Repeatedly cutting between separated
cylinder blocks proves mixing of every finite order; cylinder density
completes the two-sided Markov shift.  QED.

### Corollary 5.2 (exact finite scalar-provenance no-go)

Fix finitely many stages, directions, offsets, partition readers, and
cross-stage products from (1.8).  Let

```text
D=max W(M,F,Q)-min W(M,F,Q).                          (5.9)
```

After translating the finite time set, Theorem 5.1 with `K>=D` realizes
its entire law exactly in one all-orders-mixing Markov shift.  The same
coordinate maps `phi_j(z)` are used at every retained stage.  Since the
integer time labels are unchanged, the realization also retains exactly

```text
* every kernel and bounded relation;
* every order and betweenness statement;
* every residue and signed Euclidean carry;
* every Freiman and Plucker equality;
* every cross-stage collision and fixed-reader identification.          (5.10)
```

For general bounded `f_i`, first replace them in `L1` by functions of one
finite partition.  The uniform telescoping bound

```text
|int product_i f_i-int product_i f'_i|
 <=sum_j ||f_j-f'_j||_1
       product_(i<j)||f_i||_infinity
       product_(i>j)||f'_i||_infinity.                (5.11)
```

After one common normalization all functions and approximants may be taken
in the unit ball, when (5.11) reduces to the unweighted sum of `L1` errors.
It therefore preserves any fixed nonzero defect.  Hence no finite robust
consequence of scalar provenance can force an order drop.

This does not construct a counterexample.  The Markov shift changes when
the retained prefix and its diameter grow.

## 6. Finite satisfiability and inverse-system coherence

Theorem 5.1 gives an exact model-theoretic audit.

* Every finite fragment of the constant-reader scalar diagram is
  satisfiable in an all-orders-mixing finite-state model.
* The arithmetic sort is already standard: the exact integer labels and
  all Presburger predicates are retained.
* The process sort is also exact on the named finite fragment; no weak
  approximation is used for finite partitions.

Therefore first-order finite satisfiability cannot separate a hypothetical
bad scalar diagram from benign systems.  Compactness does not repair the
problem.  Primitivity is a property of each finite completion, while a
uniform mixing threshold across the completions is not part of any finite
fragment.  A compactness model with nonstandard thresholds supplies extra
nonstandard powers, not the required ordinary tail estimate for one
standard transformation.

The canonical completions make the escaping limit explicit:

```text
nu_K -> mu weakly,
(nu_K)_[-J,J]=mu_[-J,J] once K>=2J,
every nu_K mixes of all orders.                       (6.1)
```

If `mu` had a least-order defect along a row of span `D_m`, then every
`nu_K`, `K>=D_m`, would reproduce that finite defect exactly.  Its
order-`r` mixing threshold at the corresponding tolerance must therefore
lie beyond that row.  Sending `K` to infinity before the row is exactly
the forbidden exchange of limits.

### Theorem 6.1 (`bar-d` scalar restriction criterion)

Let `nu_K` be the output laws in Theorem 5.1.  If

```text
bar_d(nu_K,mu)->0,                                    (6.2)
```

then the fixed finite name process `mu` mixes of every finite order.

#### Proof

Choose a stationary coupling with

```text
P(X_0!=Y_0)<=bar_d(nu_K,mu)+epsilon.                  (6.3)
```

By stationarity and the union bound, at any `s` prescribed sites the two
name vectors disagree with probability at most `s` times the right side.
For unit-bounded coordinate readers, the two product moments differ by at
most twice that quantity, uniformly in the time tuple.

More generally, fix cylinder readers whose supports contain altogether
`L` sites.  Under the same stationary coupling, all corresponding cylinder
values agree except on an event of probability at most `L` times the right
side.  Their joint moment differs by at most twice this amount, and the
product of their separate means has the same type of bound.

Fix `K` and let all pairwise translations of these cylinder readers diverge.
The `nu_K` moment factors because `nu_K` mixes of every order.  The limsup
defect for `mu` is at most a constant no larger than

```text
4L(bar_d(nu_K,mu)+epsilon).                           (6.4)
```

First let `epsilon->0`, then `K->infinity`, and finally use cylinder
density.  QED.

This is a genuine local-to-global invariant: it upgrades exact projective
block coherence to a stationary coupling uniform over all translates.  It
holds trivially for finite-order primitive Markov names and in particular
for Bernoulli names.  Qualitative mixing gives only (6.1), not (6.2).  A
claim that (6.2) always follows here would be a substantial new theorem,
not a consequence of the scalar arithmetic.

## 7. Exact primitive noisy-simplex stresses

Fix

```text
0<A_1<...<A_(r-2)<B,       0<p<1.                    (7.1)
```

On binary states `(X_t,...,X_(t+B-1)) in F_2^B`, shift left and append

```text
X_(t+B)=X_t+sum_(j=1)^(r-2) X_(t+A_j)+xi_t mod 2,    (7.2)
```

where `xi_t` is conditionally independent with `P(xi_t=1)=p`.

### Proposition 7.1 (primitive simplex register)

The uniform state law on `F_2^B` is stationary, the register chain is
irreducible and aperiodic, and its two-sided shift mixes of every finite
order.  For signs `Y_t=(-1)^(X_t)`, the cell

```text
(Y_t,Y_(t+A_1),...,Y_(t+A_(r-2)),Y_(t+B))            (7.3)
```

has law

```text
2^(-r)(1+theta product_i y_i),       theta=1-2p.      (7.4)
```

Every proper subcell is independent and fair, and the top moment is
`theta`.

#### Proof

Both possible appended bits have positive conditional probability, so the
transition graph is the full binary de Bruijn graph: appending any target
word reaches any state in `B` steps, and the all-zero state has a self-loop.
It is primitive.

For stationarity, every target state has two predecessor states differing
in their deleted first bit.  That bit occurs with coefficient one in
(7.2), so the two required noise probabilities are `p` and `1-p`; their
sum is one.  Uniform incoming mass is therefore uniform outgoing mass.

Under the uniform state law the `r-1` old tapped bits are iid fair.  Given
them, the parity of all `r` cell bits is `xi_t`.  This is exactly (7.4),
whose proper marginals are uniform.  QED.

For `n<B`, part of the initial register remains literally present in the
state.  Two suitable initial states therefore have disjoint `n`-step state
laws.  The worst-state mixing time is at least `B`.  This is the explicit
escaping-threshold ledger behind the finite completion theorem.

At `p=0` or `p=1`, (7.2) is a deterministic map of a finite state space.
Its stationary laws decompose into finite cycles, so the hard algebraic
endpoint is nonmixing unless trivial.  Soft full support is exactly what
permits the primitive finite model.

### 7.2 Ledrappier and rational-simplex cells

The Ledrappier triangle is (7.4) at `r=3`, `theta=1`.  A finite rational
simplex diagram has directions in `2^(-N)Z^s` for some `N`.  Clear the
denominator and apply Theorem 3.1 to its finite exponent catalogue.  Every
specified Laurent support and bounded-degree Frobenius relation is then
preserved by one scalar Kronecker substitution.

For a single scalarized simplex cell, Proposition 7.1 gives an exact
all-orders-mixing soft realization for every `|theta|<1`.  At the hard
endpoint it gives the expected finite recurrence obstruction.  R-266's
mixed-radix theorem treats arbitrary finite stationary higher-rank
diagrams approximately; Theorem 5.1 is stronger in the complementary case
where the diagram already comes from one mixing scalar name, because it
keeps all finite fixed-reader laws exactly.

### 7.3 The nonlinear row `(0,m,m^2)`

Here

```text
ell_m(v_1,v_2)=m v_1+m^2 v_2.                        (7.5)
```

Its primitive kernel is generated by `(m,-1)`, so the shortest visible
kernel coefficient diverges.  The limiting order is lexicographic with
`v_2` dominant.  Between two stages,

```text
det [[m,m^2],[l,l^2]]=m l(l-m),                       (7.6)
```

which escapes for separated large stages.  There is also the exact
cross-stage collision

```text
ell_m(e_2)=m^2=ell_(m^2)(e_1).                       (7.7)
```

if all integer stages are retained.  It is a genuine instance of
Proposition 1.1, but it is not universal and disappears after a
superlacunary thinning.

Taking `A_1=m`, `B=m^2` in Proposition 7.1 gives, for each `m`, an actual
all-orders-mixing finite-state system with constant top moment `theta` on
this nonlinear row.  The system and memory change with `m`.  A Bernoulli
shift sampled at the identical times has exact product law.  Thus all the
arithmetic in (7.5)--(7.7) is shared by benign systems.

### 7.4 Superlacunary rows

Let

```text
N_j=2^(3^j),       row j=(0,N_j,N_j^2).               (7.8)
```

Then `N_j^2<N_(j+1)`, all nonzero fixed bounded linear forms are eventually
ordered by their highest digit, and finite cross-stage collisions can be
removed as in Lemma 1.2.  Proposition 7.1 again gives exact soft parity at
each finite stage in a primitive system of memory `N_j^2`.

Superlacunarity therefore defeats bounded Freiman, kernel, collision, and
mixing-threshold extraction simultaneously.  It does not alter the one
remaining global distinction: a hypothetical bad row must use one fixed
system and fixed readers for every `j`.

## 8. What the audit excludes

The following proposed deductions are invalid.

```text
rank-(d-1) ker ell_m
  -> one bounded standard kernel relation;

finite ordered/carry diagram
  -> a forbidden higher-rank orientation;

Plucker identity for two stages
  -> a moment identity at a fixed dilation;

all finite prefixes have primitive completions
  -> one completion with a uniform mixing modulus;

weak inverse-limit coherence
  -> bar-d coherence;

cross-stage collision in a special nonlinear row
  -> a collision after arbitrary subsequence thinning.                (8.1)
```

The exact scalar property absent from a generic abstract `Q^s` field is
the projective family of one-name laws with literal collision
identifications.  Theorem 5.1 proves that this property has no finite
obstruction even when the reader is held fixed over the entire finite
prefix.

The first viable reopening is consequently one of:

1. prove `bar-d` convergence, or another stationary coupling uniform over
   all time tuples, for the canonical fixed-name completions;
2. extract from the infinite constant-reader inverse system one fixed
   lower-order correlation or fixed finite decoder before seeing the next
   row scale;
3. find a cross-stage identity which survives the collision-free thinning
   and uses no moving dilation coefficient.

None is obtained here.  Declaring the inverse-limit selected cell product
would simply restate order-`r` mixing.

## 9. Quantifier and checker audit

1. All times, divisions, and carries are signed; residues use the Euclidean
   representative in `{0,...,q-1}`.
2. The bounded relation subgroup is removed before asserting escape or a
   total order.
3. Stagewise kernels are retained exactly, but no bounded kernel vector is
   inferred from an internal one.
4. Theorem 5.1 keeps one fixed coordinate reader over every finite stage
   prefix; only the completing Markov system changes with the prefix.
5. Exact block matching is asserted only for finite partition names.
   General bounded readers enter through the uniform `L1` estimate (5.11).
6. Primitivity of the canonical Markovization uses mixing of the original
   finite name twice: ergodicity excludes several recurrent classes, and
   absence of finite cyclic eigenvalues excludes period.
7. The noisy recurrence systems are all-orders mixing one system at a time.
   They are not assembled into one fixed-reader counterexample.
8. Rational-simplex scalarization is finite and bounded-degree.  No global
   scalar embedding of `Q^s` is claimed.
9. The positive `bar-d` criterion is sufficient and genuinely stronger
   than weak block convergence; it is not claimed to follow from ordinary
   mixing.

`verify_r620_scalar_provenance.py` checks signed carry identities,
order--residue interpolation, mixed-radix Freiman injectivity and kernel
escape, Newton interpolation, the `2 by 4` Plucker relation, nonlinear and
superlacunary row ledgers, exact stationary noisy-simplex moments, full
proper marginals, de Bruijn primitivity, and canonical block
Markovization.

**Status:** completed scalar-provenance classification and exact
fixed-reader finite-model no-go; no unrestricted order drop or
counterexample is claimed.
