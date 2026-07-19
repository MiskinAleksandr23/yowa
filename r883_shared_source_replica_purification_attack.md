# R-883 (repaired): replica averages purify; no finite pure decoder produced, attainment open

## 0. Verdict

**FINITE RELATIVE-IID GRAPH REPLICA COMPILER PROVED / EXACT REPLICA LLN
PROVED / RESPONSE RATIOS APPROACH ONE / NO FIXED FINITE PURE DECODER
PRODUCED / FINITE-PURE ATTAINMENT OPEN / EXCHANGEABILITY-ALONE FIREWALL.**

Fix `s>=2` in the strict branch of the repaired R-865/R-871 reduction.
After normalization there are a one-row graph cluster

```text
lambda(dx,dy)=mu(dx)P_x(dy),              y in X^s,        (0.1)
```

its Markov channel `KF(x)=int F(y)P_x(dy)`, and one bounded centered pure
role packet

```text
v(y)=product_(a=1)^s phi_a(y_a),
||v||_2=1,
eta=Kv,
||eta||_2^2=theta in (0,1).                              (0.2)
```

R-883 gives a genuine positive replica theorem.  For every fixed finite
`m`, one can choose `m` increasingly late literal graph rows, in the
correct triangular order, so that their remote `s`-blocks share the same
physical root `x` and converge jointly to

```text
lambda^(tensor_X m)(dx,dy_1,...,dy_m)
 =mu(dx) product_(ell=1)^m P_x(dy_ell).                   (0.3)
```

All remote physical times can remain mutually separated.  A further
diagonal construction gives a growing array whose every fixed finite
marginal is the relative product (0.3).  Thus favorable conditional-iid
replicas over the root are actually available; they need not be guessed
from de Finetti.

For their packet average

```text
A_m=m^(-1)sum_(ell=1)^m v(y_ell),                         (0.4)
```

conditional independence gives the exact identities

```text
E[A_m|x]=eta(x),
||A_m||_2^2=theta+(1-theta)/m,
||A_m-eta||_2^2=(1-theta)/m,                              (0.5)

||E[A_m|x]||_2^2/||A_m||_2^2
 =theta/[theta+(1-theta)/m] ->1.                         (0.6)
```

This is real shared-source noise purification, unlike the independent-root
Cartesian powers of R-880.  It still does not enter the closed `theta=1`
branch:

* the ratio in (0.6) is strictly below one for every finite `m`;
* after regrouping by the original `s` roles, `A_m` has exact Schmidt and
  CP rank `m`, not rank one;
* `m->infinity` changes the reader and the number of physical roles;
* the exact tail decoder `A_m->eta(x)` is a countable-coordinate,
  generally infinite-rank object;
* grouping each role's `m` coordinates into one super-role changes the
  carrier and does not supply a literal same-transformation graph joining
  with the full proper-face package required by the current Haar theorem.

Odd majority has the same boundary in the strict sign channel: every
finite replica count has positive decoding error, while the infinite
majority recovers the root sign.  Its packet-role rank is `2^(m-1)`.

Arbitrary simultaneous permutation thinning is weaker than the triangular
compiler.  It gives an exchangeable limit and hence a relative de Finetti
representation

```text
mu(dx) int Gamma_x(dpi) pi^(tensor infinity).              (0.7)
```

The strict Gram identity forces only the chosen packet's directing mean to
equal `eta(x)`; it does not force `Gamma_x` to be a point mass.  An explicit
common/private parity array below has every marginal of at most `s`
physical cells product and the exact strict scalar Gram, yet retains a
hidden full-top bit in the directing measure.  It is a positive-entropy
joining model, not a zero-entropy same-`T` graph counterexample.

The smallest additional statement that would make this purification route
close is not another LLN.  The LLN is already proved.  It is a compact
finite-syntax extraction:

### `G_zero-entropy-shared-root-replica-finite-pure-attainment(s)`

> From the relative-iid graph replicas (0.3) and their nonconstant tail
> statistic `eta`, use literal one-`T` zero-entropy chronology to produce a
> **full Haar-licensed graph channel**: one fixed finite-arity channel
> obtained as a fully separated graph-cluster limit of powers of one common
> mixing zero-entropy transformation `T`, with product remote marginal and
> every proper root/remote marginal product, together with one fixed nonzero
> bounded centered rank-one tensor across all of its remote graph roles
> whose conditional response has the same `L2` norm as the tensor.

Compiling the infinite-rank tail decoder into that complete finite graph
package is the proposed target of the gate, not a proved equivalence.  A
pure tensor merely on `lambda^(tensor_X m)` is insufficient: a proper face
of the multirow relative product may contain a complete old nonproduct row,
and the root and grouped super-roles also live on different carriers.

The noisy-parity model shows that this is false from channel algebra,
proper faces, relative iid and exchangeability alone.  It would need new
same-one-`T` input.  R-883 proves neither this extraction, the strict Schur
release, the least-order induction step, universal multiple mixing, nor
Rokhlin's theorem.

---

## 1. The one-row channel and its literal approximants

Let

```text
R_j(x)=(T^(n_(1,j))x,...,T^(n_(s,j))x),                    (1.1)
lambda_j=(id,R_j)_*mu ->lambda.                            (1.2)
```

The repaired R-871 selection may be taken tail-fully-separated: across
every fixed collection of distinct late rows, all remote physical times
escape one another and the common time zero.  The root time zero is
deliberately repeated.

For a bounded row reader `F`, put

```text
K_jF(x)=F(R_j(x)),
KF(x)=int F(y)P_x(dy).                                    (1.3)
```

On a fixed countable determining algebra of bounded readers, (1.2) is
equivalent to

```text
K_jF ->KF weakly against every fixed bounded root test.    (1.4)
```

No product of two moving weak limits is asserted.  The order in which the
literal rows are frozen is the essential point of the next section.

The one-row remote marginal is `mu^s`, because `T` is already mixing
through order `s` and the `s` remote times separate.  Hence (0.2) gives

```text
int v d(mu^s)=0,
int |v|^2 d(mu^s)=1.                                      (1.5)
```

---

## 2. Finite relative-product graph replica compiler

### Lemma 2.1

For every fixed `m`, there are triangular arrays of distinct row indices

```text
j_(1,r)<...<j_(m,r),        min_l j_(l,r)->infinity,       (2.1)
```

such that

```text
(x,R_(j_(1,r))(x),...,R_(j_(m,r))(x))_*mu
 ->mu(dx) product_(ell=1)^m P_x(dy_ell).                  (2.2)
```

The indices may be required to lie in any prescribed late tail, so all
remote times in (2.2) are fully separated.

### Proof

First take bounded readers `f(x),F_1(y),...,F_m(y)` from finite catalogues.
For fixed indices `j_1,...,j_(m-1)`, (1.4), tested against the now fixed
function

```text
f product_(ell<m) K_(j_ell)F_ell,                         (2.3)
```

gives

```text
lim_(j_m->infinity)
 int f product_(ell=1)^m K_(j_ell)F_ell dmu
 =int f [product_(ell<m)K_(j_ell)F_ell] KF_m dmu.         (2.4)
```

Now send `j_(m-1)` late with the right side's remaining factors fixed, and
continue backward.  The iterated limit is

```text
int f product_(ell=1)^m KF_ell dmu,                       (2.5)
```

which is exactly the moment of the relative product in (2.2).

Choose the inner index sufficiently late at each finite stage, then
diagonalize over an increasing sequence of finite reader catalogues and
tolerances.  This converts the iterated limit into the single triangular
array (2.1).  Diagonalizing the row count as well gives one growing array
whose first `m` rows have limit (2.2) for every fixed `m`.  QED.

This is the safe crossed-index passage already visible for two replicas in
R-812.  It never replaces `K_j^*K_j` by `K^*K` at the same moving index.
Each earlier row is frozen while the next weak limit is taken.

### What the lemma does and does not say

The finite-stage rows in (2.1) are deterministic functions of the same
source point.  Conditional randomness appears only after the graph limit.
This is no paradox: weak limits of graph measures need not remain graphs.
For example, off-diagonal graph joinings of an ordinary mixing system tend
to the independent product.

The lemma constructs one favorable relatively dissociated cluster.  It
does not say that every simultaneous or permutation-symmetric thinning has
that limit.

---

## 3. Exact purification ledger

Under (2.2), the variables `V_ell=v(Y_ell)` are iid conditional on `X`,
with

```text
E[V_ell|X]=eta(X),
E|V_ell|^2=1.                                             (3.1)
```

For (0.4), expand the diagonal and crossed pairs:

```text
E|A_m|^2
 =m^(-2)[m E|V_1|^2+m(m-1)E|eta|^2]
 =theta+(1-theta)/m.                                     (3.2)
```

Since conditional expectation is the orthogonal projection onto the root,

```text
E[A_m|X]=eta,
E|A_m-eta|^2=E|A_m|^2-E|eta|^2=(1-theta)/m.              (3.3)
```

Thus the shared-source replicas really do remove private conditional noise.
This supplies a probabilistic and physical-cluster interpretation of the
Gram averaging already computed in R-870.

It is important not to confuse two normalizations.  The raw average tends
strongly to `eta`, whose norm is `sqrt(theta)`, not to a unit root reader.
After normalizing the remote input to unit norm, its conditional response
has squared norm (0.6), which approaches but never equals one at finite
`m`.

Zero Kolmogorov--Sinai entropy does not turn the replica LLN into a
contradiction.  Replica label `ell` is not an orbit-time direction.  A
zero-entropy mixing process can have almost independent samples on sparse
time sets, and finite or countable joinings of zero-entropy coordinate
systems still have zero dynamical entropy even when a one-time conditional
law has noise.

---

## 4. Exact rank and graph-syntax boundary

The rank statement first needs the proper-face disintegration which
licenses its two ambient product carriers.  For every proper subset `B` of
the `s` remote roles, the least-order one-row channel has

```text
lambda_(X,Y_B)=mu tensor mu^B.                            (4.1)
```

Disintegrating (4.1) over the root gives, for `mu`-almost every `x`,

```text
(P_x)^B=mu^B.                                             (4.2)
```

In particular,

```text
(P_x)^{\{1\}}=mu,
(P_x)^{\{2,...,s\}}=mu^(s-1).                            (4.3)
```

After taking `m` relative replicas, the role-1 supercoordinate therefore
has product law `mu^m`, and the complementary roles-`2,...,s`
supercoordinate has product law `mu^(m(s-1))`.  These are the left and
right ambient product carriers used below.  This does **not** assert that
the full `s`-superrole remote marginal of the relative product is product.

Now regroup the `m` rows by the original graph roles.  Write

```text
g_(a,ell)(y_(a,1),...,y_(a,m))=phi_a(y_(a,ell)).           (4.4)
```

Then

```text
A_m=m^(-1)sum_(ell=1)^m
       g_(1,ell) tensor ... tensor g_(s,ell).              (4.5)
```

On the left carrier `L2(mu^m)`, the nonzero readers `g_(1,ell)` are
mutually orthogonal.  On the right carrier `L2(mu^(m(s-1)))`, the nonzero
readers `product_(a=2)^s g_(a,ell)` are likewise mutually orthogonal.  In
either catalogue a replica coordinate in the symmetric difference leaves
one centered factor.  Flattening (4.5) across
`role 1 | roles 2,...,s` is therefore an orthogonal singular-value
decomposition with `m` nonzero coefficients.  Every CP decomposition
induces a flattening decomposition, while (4.5) already supplies `m` CP
summands.  Consequently, as an ambient product-role reader,

```text
Schmidt flattening rank(A_m)=CP rank(A_m)=m.               (4.6)
```

The finite exact Haar edge in R-871 starts from one bounded tensor which is
rank one across **all** licensed roles.  It has no conclusion for the
moving rank catalogue (4.5).  Equation (4.6) is a reader-rank statement on
the two proper-face product carriers just derived; it does not promote the
whole multirow relative joining to a product joining.

One might declare each column

```text
(Y_(a,1),...,Y_(a,m))                                     (4.7)
```

to be a super-role.  Formula (4.5) remains a rank-`m`, not a pure,
function of those `s` super-roles.  More importantly, the root is still one
copy `X`, while a super-role carries `X^m`; this is a heterogeneous relative
joining, not a separated graph joining of one common transformation on one
common carrier.  Alternatively treating all `ms` physical coordinates as
roles fails the proper-face hypothesis: a proper face may contain two
complete `s`-rows, whose top packets have correlation `theta`.

At `m=infinity`, the empirical tail statistic equals `eta(X)` exactly.
But it is the `L2` limit of tensors with ranks tending to infinity.  The
replica tail is also unsurprising: infinitely many conditional samples
recover the part of the directing kernel detected by `v`.  Nothing in the
current finite graph/Haar theorem excludes that statistical fact.

---

## 5. Majority: exact recovery only in the infinite tail

The sharp sign model has fair root sign `X` and conditionally iid packet
signs

```text
H_ell=X B_ell,
P(B_ell=1)=(1+rho)/2,                 0<rho<1.             (5.1)
```

Then `eta(X)=rho X` and `theta=rho^2`.  Every finite sign vector
`(H_1,...,H_m)` has positive likelihood under both values of `X`, because
both noise signs have positive probability.  Hence no nonconstant root
function is measurable from finitely many replicas.  Odd majority has a
strictly positive binomial error for every finite `m`, although the strong
law makes that error tend to zero.

When each `H_ell` is itself the product of `s` centered role signs, the
Walsh expansion of majority contains every odd subset of replica labels.
As in R-880, its exact role-flattening rank is

```text
2^(m-1).                                                  (5.2)
```

Thus majority purifies statistically and simultaneously moves even farther
from fixed finite pure-role syntax.

---

## 6. What arbitrary exchangeability really gives

There is a second, logically distinct construction.  Starting from any
growing family of common-root rows, Ramsey thinning on a countable
determining reader algebra makes the limits of increasing finite row
subsets depend only on their cardinality.  The resulting infinite row law
is spreadable, hence exchangeable.  With the root marked, relative de
Finetti gives (0.7): conditional on `X` and a random directing measure
`Pi`, the rows are iid with law `Pi`.

In general `Pi` is not measurable from `X`.  Put

```text
M=int v dPi.                                               (6.1)
```

Because `X` belongs to the row-permutation invariant sigma-field,

```text
E[M|X]=E[v(Y_1)|X]=eta(X).                                (6.2)
```

Exchangeability and the selected strict tail Gram give

```text
E|M|^2=E[conj(v(Y_1))v(Y_2)]=theta=E|eta|^2.              (6.3)
```

Conditional Pythagoras applied to (6.2)--(6.3) yields

```text
M=eta(X) almost surely.                                   (6.4)
```

This is a useful exact collapse, but only for one scalar mean.  Distinct
directing measures can have the same `v`-mean.  Equation (6.4) neither
makes `Pi` root-measurable nor factors arbitrary full-row tests over the
root.  The exchangeable empirical average of `v` still converges to `eta`,
which is the same infinite-rank endpoint as Section 3.

If one wanted every exchangeable thinning, rather than the deliberately
compiled cluster of Section 2, to be conditionally iid over `X`, the exact
missing condition would be relative dissociation:

```text
Gamma_x is a point mass for mu-almost every x,                    (6.5)
```

equivalently two-row conditional factorization for a determining algebra
of **all** full-row readers.  Ordinary mixing through order `s` controls
only proper physical faces and does not imply (6.5).

---

## 7. Common/private full-top firewall

Here is an exact finite-alphabet model for the last statement.  Let every
physical cell have alphabet `{-1,1}^2`.  The marked root is

```text
X=(A,B),                     A,B fair independent signs,           (7.1)
```

and let `C` be another fair sign hidden from the root.  For every replica
row `ell`, independently conditional on `(X,C)`, choose private signs
`D_ell,E_ell` with

```text
E D_ell=rho,       E E_ell=kappa,       0<rho,kappa<1,              (7.2)
```

and fair pads `U_(ell,a),V_(ell,a)` for `a<s`.  Complete the last cell by

```text
U_(ell,s)=A D_ell product_(a<s)U_(ell,a),
V_(ell,s)=C E_ell product_(a<s)V_(ell,a),
Y_(ell,a)=(U_(ell,a),V_(ell,a)).                           (7.3)
```

Every collection of at most `s` distinct root/row **cells** has product
uniform law.  An incomplete row has a missing fair pad which masks each
top parity.  A complete `s`-cell row but no root is masked by the fair
signs `A,C`.  Two complete rows already use `2s` cells and lie beyond the
lower-order table.

For the pure packet reader `phi_a(u,v)=u`,

```text
H_ell=product_a phi_a(Y_(ell,a))=A D_ell,
E[H_ell|X]=rho A,
E[H_ell H_k]=rho^2=theta                 (ell!=k).          (7.4)
```

Thus the one-row norm is one and the exact strict ideal Gram holds.  The
chosen scalar packet replicas are even iid over `X`.

Nevertheless the full rows are not conditionally independent over `X`.
Their invisible top parities

```text
Q_ell=product_a V_(ell,a)=C E_ell                         (7.5)
```

satisfy

```text
E[Q_ell|X]=0,
E[Q_ell Q_k|X]=kappa^2>0.                                 (7.6)
```

The de Finetti directing measure retains `C`, although its selected
`H`-mean is exactly `rho A` and hence obeys (6.4).  Also no finite number
of full rows determines `A`: every observed `H`-pattern has positive
likelihood for both root signs when `0<rho<1`.  The infinite average does
recover `rho A`.

Taking independent copies of this whole construction over time makes a
Bernoulli, diagonally mixing process joining.  It has positive entropy and
is not asserted to be a separated graph cluster of a zero-entropy
transformation.  Its purpose is exact and limited: lower physical faces,
permutation symmetry, extremality of the conditional iid law over
`(X,C)`, and the strict scalar Gram do not identify the full directing
measure with the root.

---

## 8. Quantifier and dependency ledger

The legal order is

```text
fix m and a finite reader catalogue
 ->choose m literal rows in triangular late order
 ->take the one graph-array limit
 ->obtain lambda^(tensor_X m);                                  PROVED
```

Only afterward may one inspect the sequence of limiting `m`-replica
experiments.  Replacing that order by `m=m_j->infinity` inside a single
row limit produces a moving observable of increasing physical arity and is
not the fixed-reader statement required by multiple mixing.

The route now reads

```text
strict one-row channel, 0<theta<1
 ->finite common-root relative-iid graph replicas;                       PROVED
 ->rank-m average with exact error (1-theta)/m;                           PROVED
 ->response ratios tending to one;                                      PROVED
 ->one fixed finite bounded pure-role norm-one decoder;                  OPEN

arbitrary exchangeable replica cluster
 ->relative de Finetti over (X,Pi);                                      PROVED
strict scalar Gram
 ->selected directing mean M=eta(X);                                    PROVED
 ->Pi is measurable from X / all-row relative dissociation;              FALSE FROM STATED DATA

infinite empirical tail decoder
 ->finite licensed graph/Haar decoder;                                   G_zero-entropy-shared-root-replica-finite-pure-attainment(s) OPEN
same-one-T strict s-packet Schur release;                                OPEN
least-order induction step / universal multiple mixing;                 OPEN
Rokhlin's theorem;                                                       OPEN.
```

Shared-source replication therefore succeeds exactly at statistical noise
purification and fails exactly at finite pure-role extraction.  This is a
strictly sharper endpoint than independent Cartesian powering, but it does
not remove the remaining theorem-strength gate.
