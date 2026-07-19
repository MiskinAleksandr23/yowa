# R-185: stable probability algebras do not remember the cyclic origin of a partite indiscernible

## 0. Scope and verdict

This note tests one very specific compactness proposal.  Start with a
least-order bad off-diagonal row for one mixing automorphism, pass to types in
the atomless probability algebra, and use stability and Ramsey extraction in
the hope that the row becomes an exchangeable sequence.  Pairwise product
then would imply iid by de Finetti and would kill the bad top coefficient.

There are two genuinely different target languages:

* `L_PA`, the pure language of probability algebras;
* `L_T=L_PA union {T,T^{-1}}`, in which the automorphism is named.

The conclusion of the audit is negative, for complementary reasons.

1. In `L_PA`, an ordinary indiscernible sequence is an indiscernible set, and
   an ordinary indiscernible sequence consisting of distinct powers of one
   event is indeed iid.  This is a useful exact lemma.
2. In `L_T`, a nonconstant ordinary indiscernible sequence of *standard*
   powers of one event cannot exist.  This is an even stronger exact
   one-generator lemma.
3. Neither lemma applies to the compactness output.  Moving powers become
   internal hyperpowers, and the assertion that two entries lie in one
   standard cyclic orbit is not first-order in `L_T`.
4. Stability removes an auxiliary linear order from ordinary
   indiscernibles; it does not erase an equality relation on row labels or
   the unary role colors.  There is an exact `E`-partite generalized
   indiscernible in an atomless probability algebra which preserves the
   entire matched-row type and makes every nonmatched selection product.
   There is also such an example in a mixing Bernoulli model of the stable
   theory with a named automorphism.

Thus stability supplies no origin-sensitive collapse from a partite
equality-pattern array to a vertex-exchangeable sequence.  Such a collapse,
while preserving the matched coefficient, is essentially the missing
order-lowering assertion rather than a consequence of stability.

No decoder, local tag, spectral certificate, or entropy conclusion from
another branch is assumed here.

## 1. Least-order row and its pure probability-algebra type

Let `r>=3`.  Assume that `(X,B,mu,T)` is mixing through order `r-1`, and let

```
n_0(m),...,n_(r-1)(m) in Z,
min_(i!=j) |n_i(m)-n_j(m)| -> infinity.
```

After a common translation one may take `n_0(m)=0`; that normalization will
matter later.  Fix events `A_i` and put

```
a_i^m = T^(n_i(m)) A_i.
```

Pass to a subsequence on which the joint laws of the binary tuple
`(a_0^m,...,a_(r-1)^m)` converge.  Write the limiting law as `nu`.  Minimality
of `r` says exactly that

```
nu_I = tensor_(i in I) nu_i                    (1.1)
```

for every proper `I proper subset [r]`, while `nu` itself may be nonproduct.
For centered indicators `f_i=1_(A_i)-mu(A_i)`, retain the coefficient

```
c = lim_m integral product_(i<r) T^(n_i(m)) f_i dmu != 0.     (1.2)
```

The event type contains more information than (1.2), but in the binary case
there is only one degree of freedom after all proper marginals have been
fixed.  In particular, preserving the full law `nu` automatically preserves
`c`.

### 1.1 Exact type coordinates in `L_PA`

For events `b_1,...,b_q`, put

```
p_eta(b_1,...,b_q)
  = mu(intersection_(j<=q) b_j^(eta_j)),
eta in {0,1}^q,
```

where `b^1=b` and `b^0=b^c`.  Quantifier elimination for atomless probability
algebras says that the complete type of the finite event tuple is determined
by these `2^q` atom measures.  For tuples enumerating probability
subalgebras, one takes the same coordinates on a countable dense Boolean
algebra and then completes in the metric `d(a,b)=mu(a triangle b)`.

The centered correlation of binary events is itself a quantifier-free
definable predicate.  For fair signs `x_b=1-2 1_b`, for example,

```
Gamma_q(b_1,...,b_q)
  = integral product_j x_(b_j) dmu
  = sum_(S subset [q]) (-2)^|S| mu(intersection_(j in S) b_j).   (1.3)
```

Consequently an extraction which preserves the complete matched-row type
cannot silently lose its top coefficient.

### 1.2 The model-theoretic facts being used

The following facts are important, but so are their exact scopes.

* The complete theory `APA` of atomless probability algebras has quantifier
  elimination and is omega-stable.  Nonforking is probabilistic conditional
  independence of the generated sigma-algebras.
* Let `TA` denote the theory of atomless probability algebras with an
  aperiodic automorphism.  It has quantifier elimination and is stable.
  However its definable closure and independence are dynamical:

  ```
  dcl_T(a) = dcl({T^k a:k in Z}),                         (1.4)
  a independent_T B over C
  iff dcl_T(a) is probabilistically independent from
      dcl_T(B) over dcl_T(C).                             (1.5)
  ```

Thus it is invalid to use pure probabilistic independence of the displayed
events as though it were automatically nonforking in `TA`; all their
standard `T`-iterates have to be included.

## 2. The bad row is a stable finite dependence circuit

The dynamical closure in (1.4) does not eliminate the least-order circuit.
In fact the orbit origin proves the required proper-subset nonforking
exactly.

### Proposition 2.1 (hyperpower-copy circuit)

Let `U` be a nonprincipal ultrafilter and work in the metric ultrapower of
`(B,T)`.  For each role `i<r`, define

```
iota_i(a) = [ T^(n_i(m)) a ]_U.                           (2.1)
```

Then:

1. `iota_i` is an elementary `L_T`-embedding of the original probability
   algebra into the ultrapower and its image `B_i` is `T`-invariant;
2. for every proper `I proper subset [r]`, the subalgebras `(B_i)_(i in I)`
   are jointly probabilistically independent;
3. hence enumerations of those copies are nonforking in `TA` for every
   proper role family;
4. the full family is not independent when (1.2) is nonzero.

#### Proof

Each coordinate map `T^(n_i(m))` is a probability-algebra automorphism and
commutes with every standard power of `T`; Łos's theorem gives (1).  Also

```
T^k iota_i(a)=iota_i(T^k a),
```

so `B_i` is already closed under all standard iterates.

For (2), take `I={i_1,...,i_s}` with `s<r` and arbitrary events
`b_(i_j)=iota_(i_j)(a_(i_j))` from the role copies.  Then

```
mu_U(intersection_(j<=s) b_(i_j))
 = lim_U mu(intersection_(j<=s) T^(n_(i_j)(m))a_(i_j))
 = product_(j<=s) mu(a_(i_j)),                            (2.2)
```

by mixing of order `s` and pairwise escape of the row.  Boolean combinations
within one role are still images under the same `iota_i`; the usual monotone
class/metric-completion argument therefore proves independence of the full
subalgebras.  Since `B_i` is `T`-invariant, (1.4)-(1.5) give (3).  Finally the
events `iota_i(A_i)` retain (1.2) by Łos, proving (4).  QED.

In stable-theory language, this is a finite nonforking circuit:

```
B_(r-1) independent_T union_(i in J) B_i
for every J proper subset {0,...,r-2},
```

but `B_(r-1)` forks with the union of all other `r-1` copies.  Stability does
not forbid finite dependence circuits.  It gives stationary nonforking
extensions of proper faces; it does not declare the already specified full
amalgam to be the free amalgam.

This also prevents a common shortcut: even if one replaces the rows by a
Morley sequence of whole bad `r`-blocks, distinct blocks are freely repeated
but the dependence among the `r` roles inside each block is unchanged.

## 3. What ordinary indiscernibility really gives for actual powers

There is nevertheless a rigorous conclusion peculiar to one cyclic orbit.
It comes in two different forms in the two languages.

### Theorem 3.1 (pure-language orbit indiscernibles are iid)

Let `T` be mixing and let `A` be an event.  Let `(k_j)_(j<omega)` be distinct
integers.  If

```
(T^(k_j)A)_(j<omega)
```

is an order-indiscernible sequence in `L_PA`, then it is an iid sequence of
events of measure `mu(A)`.

#### Proof

`APA` is stable, so every ordinary order-indiscernible sequence is an
indiscernible set.  Hence the joint law of the indicator sequence is
exchangeable.

Its two-variable type is constant on all distinct pairs.  Because an
infinite set of distinct integers has unbounded pair differences, there are
pairs `(i_l,j_l)` for which `|k_(j_l)-k_(i_l)|->infinity`.  Mixing gives

```
mu(T^(k_(i_l))A intersection T^(k_(j_l))A) -> mu(A)^2.
```

The left side is constant by indiscernibility, so every distinct pair is
independent.  By de Finetti, an exchangeable Bernoulli sequence is a mixture
of iid Bernoulli sequences.  If `P` is its directing parameter, pairwise
independence gives

```
E(P^2)=E(P)^2,
```

so `P` is constant.  The sequence is iid.  QED.

In particular every centered joint moment on distinct members, including
every candidate top coefficient, is zero.

### Theorem 3.2 (named-automorphism orbit indiscernibles are trivial)

Let `T` be an invertible measure-preserving automorphism and let
`a_j=T^(k_j)A`.  If `(a_j)_(j<omega)` is order-indiscernible in `L_T`, then
all the `a_j` are equal.  If `T` is mixing, `A` is nontrivial, and at least
two `k_j` are distinct, such a sequence cannot exist.

#### Proof

Put `d=k_1-k_0`.  The `L_T` formula

```
delta_d(x,y)=mu(T^d x triangle y)
```

vanishes on `(a_0,a_1)`.  Order-indiscernibility makes it vanish on every
increasing pair.  In particular

```
a_1=T^d a_0,
a_2=T^d a_0,
a_2=T^d a_1.
```

Thus `a_1=a_2`.  Equality is also part of the two-type, so all distinct
members of the sequence are equal.  If any two exponents differ, their
equality gives `T^e A=A` modulo null sets for some `e!=0`.  Mixing along the
multiples `ne` gives

```
mu(A)=mu(A intersection T^(n*e)A) -> mu(A)^2,
```

and therefore `mu(A)` is `0` or `1`.  QED.

Theorem 3.2 does not use stability.  Naming `T` makes an exact sequence of
standard orbit points too rigid, rather than providing a useful
indiscernible subsequence.

### 3.3 Why these theorems do not solve the row problem

Ramsey/compactness extraction from moving powers produces elements such as

```
[T^(k_j(m))A]_U,
```

not elements connected by a fixed standard term `T^d`.  One can write
`T^[k_j(m)]` informally, but an internal hyperinteger power is not a term of
`L_T`.  The relation

```
there exists d in Z such that y=T^d x                         (3.1)
```

is a countable union of definable zero-sets, not a definable predicate of
the probability-algebra structure.  Coordinatewise membership in one orbit
can therefore disappear in the elementary/ultraproduct limit.

There is a direct metric witness.  Take `0<mu(A)<1` and `k(m)->infinity`.
The pair

```
x=[A]_U,                 y=[T^(k(m))A]_U
```

lies in one standard cyclic orbit in every coordinate, with a coordinate-
dependent exponent.  But for every fixed `d in Z`, mixing gives

```
d(T^d x,y)
 = lim_U mu(T^d A triangle T^(k(m))A)
 = 2 mu(A)(1-mu(A)) > 0.                                (3.2)
```

Thus `y` is in no standard `T`-orbit point of `x` in the ultrapower.  If
standard-orbit membership were the zero-set of one `L_T` definable
predicate, Łos's theorem would preserve it, contradicting (3.2).

The two theorems expose the exact fork:

* forget `T`, and ordinary indiscernibility is strong enough to force iid;
* keep `T` and standard powers, and exact nontrivial indiscernibility is
  impossible;
* take the compactness limit, and the entries need no longer be standard
  powers of one another, so the premise special to one orbit has been lost.

## 4. Exact `E`-partite generalized indiscernibles

The relevant output of a row-preserving extraction is not an ordinary
sequence.  Its index structure remembers role and which role entries came
from one matched row.

Let

```
I_r = [r] times N.
```

Give it unary predicates `P_i`, where `P_i(i,j)` holds, and an equivalence
relation

```
E((i,j),(i',j')) iff j=j'.                                 (4.1)
```

A map `(i,j) |-> b_(i,j)` into a monster probability algebra is an
`(P_i,E)`-generalized indiscernible if finite index tuples with the same
quantifier-free index type have the same complete target type.  The `E`
classes are precisely the matched rows.

### Proposition 4.1 (product of complete bad rows)

Let `nu` be any probability law on `S_0 times ... times S_(r-1)` such that
all proper role marginals are product as in (1.1).  On

```
Omega = (S_0 times ... times S_(r-1))^N,
P = nu^N,
```

Write `X_(i,j)` for role `i` in cell `j`.  For the binary row arising in
Section 1, identify `X_(i,j)` with the event
`{X_(i,j)=1}`.  More generally, finite coordinate variables are represented
by the finite tuples of their level-set events.  Then:

1. `(X_(i,j))_(i,j)` is an exact `(P_i,E)`-generalized indiscernible in the
   pure probability algebra;
2. for a constant label map `ell:[r]->N`, the selected row has law `nu`;
3. for every nonconstant `ell`, the tuple
   `(X_(i,ell(i)))_(i<r)` has the full product law
   `tensor_i nu_i`;
4. for every proper set of roles `J`, the full role arrays
   `(X_(i,j))_(j in N)`, `i in J`, are mutually independent.

#### Proof

Every permutation of `N` acts on `Omega` by permuting the iid cells and
preserves `P`.  Such a permutation maps any finite index tuple to every other
one with the same role and `E` pattern.  This proves (1), including complete
types, not merely moments.  Claim (2) is the definition of a cell.

For (3), partition the roles by the fibers of `ell`.  Since `ell` is
nonconstant, every fiber is a proper role set.  Its coordinates have product
law by (1.1), and different fibers live in independent cells.  Thus all
selected coordinates are product.  Applying the same argument simultaneously
in every cell proves (4).  QED.

This construction preserves the *entire* matched-row type `nu`, and hence
the exact coefficient `c`, while all hybrid equality patterns are product.
It is therefore stronger than a moment-only parity stress test.

### 4.2 Explicit tensor-parity law

For a concrete atomless binary example, take `S_i={-1,+1}` and

```
nu_rho(x_0,...,x_(r-1))
  = 2^(-r) (1 + rho product_(i<r) x_i),     |rho|<=1.       (4.2)
```

Every proper marginal is uniform product and

```
E product_(i<r) X_(i,j) = rho,

E product_(i<r) X_(i,ell(i)) = 0
whenever ell is nonconstant.                                (4.3)
```

For `|rho|<1` the cell law has full support.  Countably many cells make the
ambient probability algebra atomless.  The array is already insensitive to
any order on the labels; the only surviving index datum is `E` (and the role
colors).

The fair model also shows directly why stability cannot erase `E`.  All
singletons have one type and all distinct pairs are product.  Yet an
`r`-tuple meeting one member of every role has moment `rho` on an `E`-class
and moment zero on a hybrid.  If `E` and the role structure were forgotten
and the vertices became an indiscernible set, those two `r`-tuples would
have to have the same type.

### 4.3 Anchored normalization warning

After setting `n_0(m)=0`, the actual dynamic picture has one common anchor,
not independent copies `X_(0,j)`.  Write `r=s+1`.  One can mimic only the
matched/hybrid top formula by taking a fair anchor `H`, independent fair pads
`Z_(i,j)` for `1<=i<s`, independent signs `N_j` with `E N_j=rho`, and

```
Z_(s,j)=H N_j product_(1<=i<s) Z_(i,j).                     (4.4)
```

Then

```
E[H product_(1<=i<=s) Z_(i,ell(i))]
 = rho if ell is constant,
 = 0   otherwise.                                          (4.5)
```

But one must not claim that all proper *infinite track algebras* in (4.4)
are independent.  Products across two labels can reuse `H`.  This is the
same anchored-sunflower obstruction seen by Bessel estimates.  Proposition
4.1 uses a replicated anchor and proves the stronger partite statement; it
is a countermodel to a formal stability collapse, not a model of the final
one-anchor cyclic provenance.

## 5. The countermodel persists with a named mixing automorphism

Stability of `TA` does not improve the situation.

### Proposition 5.1 (mixing dynamical parity array)

Let

```
Omega = ({-1,+1}^r)^(Z times N),
P = nu_rho^(Z times N),
```

and let `S` shift the `Z` coordinate.  For each role and label, let
`X_(i,j)` be the time-zero coordinate event.  Then:

1. `S` is a Bernoulli automorphism, hence mixing of all orders and
   aperiodic;
2. label permutations commute with `S`, so `(X_(i,j))` is an exact
   `(P_i,E)`-generalized indiscernible even in `L_S`;
3. the sigma-algebras of the full role processes
   `(S^t X_(i,j))_(t in Z,j in N)` are jointly independent for every proper
   role set;
4. every matched space-time cell retains the coefficient `rho`, while every
   nonmatched label selection has coefficient zero.

#### Proof

Different `(t,j)` cells are iid with law (4.2), so (1), (3), and (4) are
immediate from the proper-product marginals.  Every permutation of `N`
extends to a measure-preserving automorphism of `Omega` which commutes with
`S` and maps precisely the finite index tuples with the same `(P_i,E)`
pattern.  It is therefore an automorphism of the `L_S` structure, proving
equality of complete `L_S` types in (2).  QED.

This is a model of the stable theory `TA`.  Stability is therefore exactly
compatible with a soft or hard tensor-parity equality pattern.

There is also a conditional construction preserving the complete dynamical
matched type of a hypothetical bad joining.  If `lambda` is an invariant
`r`-fold joining of `(X,mu,T)` with all proper marginals product, take
countably many independent copies of `(X^r,lambda,T^times r)` and let the
new automorphism act diagonally on those copies.  Label permutations commute
with it.  A matched label has exactly the complete `L_T` type given by
`lambda`; a hybrid label map is product by the same fiber argument as in
Proposition 4.1.  The new automorphism is aperiodic because it has the
aperiodic original system as a factor.

Neither construction places the role-label events in the standard orbit of
one event under powers of the displayed automorphism.  Their symmetries are
label permutations in the centralizer.  This is precisely the piece of
finite-stage information that pure stability does not retain.

## 6. Exact Ramsey and subsequence quantifiers

Several distinct statements are often compressed into the phrase “pass to
an indiscernible subsequence.”  Only the following quantified statements are
licensed.

### Lemma 6.1 (continuous Ramsey diagonalization)

Let `(b_n)` be a sequence of fixed-length tuples in a separable continuous
language.  Fix, in this order,

```
a finite formula family Delta,
a maximal tuple arity q,
epsilon>0,
and, in the finite version, a requested size K.              (6.1)
```

Discretize every formula value into intervals of diameter at most `epsilon`.
Finite Ramsey gives an `N=N(Delta,q,epsilon,K)` such that every `N`-element
sample has a `K`-element subset on which formula values on increasing index
tuples of the same equality/order pattern differ by at most `epsilon`.
For an infinite input, infinite Ramsey gives an infinite such subset.

Choose nested infinite subsets for

```
Delta_1 subset Delta_2 subset ...,
q_m -> infinity,
epsilon_m -> 0,
```

and take a diagonal sequence.  It is asymptotically order-indiscernible:
for each fixed formula and fixed arity, oscillation on increasing tuples
from a sufficiently late tail tends to zero.  Shifting tails and passing to
an ultrapower, or taking the associated EM type by compactness, gives an
*exact* indiscernible sequence in an elementary extension.

The quantifier order is therefore

```
forall finite Delta,q,epsilon,K  exists a suitable finite thinning,
then diagonalize,
then pass to a limit.                                       (6.2)
```

It is not

```
exists one finite-stage subsequence which is exactly homogeneous
for every formula, including a formula chosen from its moving gaps.       (6.3)
```

In particular, at stage `m` only finitely many standard terms `T^d` occur in
`Delta_m`.  A term whose exponent is `k_j(m)-k_i(m)` depends on the selected
pair and on `m`; it is outside the fixed formula family.  Diagonalization can
make every *fixed* `T^d` irrelevant while losing the infinite disjunction
(3.1).

### 6.2 Partite Ramsey keeps `E`; it does not collapse it

For arrays indexed by `I_r`, fix a finite set of target formulas, a bound on
the number of labels and cells, and `epsilon`.  There are only finitely many
quantifier-free `(P_i,E)` index patterns under that bound.  Color label
tuples by the discretized target types of all these patterns and apply
Ramsey simultaneously.  Nested diagonalization gives an exact
`(P_i,E)`-generalized indiscernible in a limit model.

The matched formula is safe in this extraction: “all selected vertices lie
in one `E`-class, one in each role” is one fixed quantifier-free index
pattern.  If its values converge to `c`, that coordinate of the generalized
EM type is exactly `c`.

There are two equivalent safe ways to organize the thinning.

1. Treat a complete row as one block.  Ramsey preserves the internal bad
   type of each block.  The output is exchangeable in blocks, not in the
   individual role vertices.
2. Treat individual vertices partitionally and retain `(P_i,E)`.  The
   output is generalized indiscernible and keeps the matched pattern.

Forgetting `E` is a different operation, not a consequence of the Ramsey
theorem.  Once `E` is forgotten, a matched `r`-tuple and a hybrid `r`-tuple
have the same prospective vertex pattern.  If their limiting correlations
are `c!=0` and `0`, respectively, no thinning can make both types
`epsilon`-equal for `epsilon<|c|/3`.  Ramsey may select an unspecified
homogeneous color; it gives no guarantee that the selected color contains
the preassigned matched rows.

### 6.3 Exact triangular limit needed for a row family

The anchored partite cyclic extraction used in R-166 has the appropriate
ordinary, not merely ultrafilter, quantifiers.  Write `r=s+1`, with the
anchor fixed at zero.  There are cofinal triangular maps `sigma_j(M)` such
that, for every fixed `k` and every fixed petal-label map
`ell:[s]->[k]`, the relevant physical times are eventually separated and

```
lim_(M->infinity) C_M(ell)
 = c  if ell is constant,
 = 0  if ell is nonconstant.                               (6.4)
```

The maps are chosen first for a finite list of patterns and then diagonally
for the countable list of event/formula tests.  The order is

```
fix k, ell, and the finite event test; then let M->infinity. (6.5)
```

It is not uniform over label maps or formulas allowed to vary with `M`.
Equation (6.4) is exactly an `E`-pattern template.  It does not supply the
additional statement that constant and nonconstant `ell` have the same
type; that additional statement would already kill `c`.

## 7. Stability and exchangeability: the precise boundary

The positive stable-theory implication is narrow and useful:

```
ordinary L_PA indiscernible sequence
        => indiscernible set
        => exchangeable event sequence;

exchangeable + product two-marginals
        => iid.                                             (7.1)
```

It cannot be applied at any of the following substitutions.

* A sequence of `r`-blocks: iid blocks retain their internal top
  interaction.
* An `E`-partite generalized indiscernible: target types are allowed to
  depend on the quantifier-free `E` pattern.
* A role-colored array: stability does not identify different unary roles.
* A sequence of internal hyperpowers: the standard cyclic-orbit relation is
  absent.
* An actual sequence in `L_T`: Theorem 3.2 makes it trivial before any bad
  coefficient can be retained.

Stable equivalence relations are the elementary warning: stability has
never meant that equivalence classes become invisible.  Propositions 4.1
and 5.1 make that warning exact inside probability algebras, with the
matched-row coefficient visible as a definable predicate.

## 8. What an origin-sensitive theorem would have to say

A model-theoretic route could close the mixing problem only with a new lemma
which is not a general stability statement.  In one possible exact form it
would say:

> Let an `(E,P_i)` template be obtained by ordinary triangular limits of
> separated powers of one fixed mixing automorphism, with all roles arising
> from one finite-stage cyclic schedule.  Then there is a further extraction
> which forgets `E` while preserving the complete type of a matched class.

The preservation clause is indispensable.  Without it, Ramsey simply avoids
the bad classes.  With it, the conclusion identifies (6.4)'s value `c` with
the hybrid value zero and proves the desired order reduction.

The exact countermodels show what such a theorem must use.

* It cannot use only positivity, all proper product marginals, atomlessness,
  `APA` stability, or `TA` stability.
* It cannot use only equality-pattern generalized indiscernibility, even
  with a mixing named automorphism.
* It must distinguish standard finite-stage powers of one generator from
  centralizer copies and independent role tracks after passage to the limit.
* It must make the external hyperinteger provenance into a uniform standard
  identity, or replace it with a new definable/quantitative cyclic tag.

No such identity is obtained here.  The model-theoretic stability branch is
therefore blocked precisely at origin-sensitive `E`-collapse with matched
type preservation.

## 9. Source ledger

The model-theoretic statements used above are recorded in the following
primary sources.

* Alexander Berenstein and C. Ward Henson, *Model theory of probability
  spaces*, arXiv:2302.01519.  Theorem 6.2 gives quantifier elimination,
  Proposition 6.15 omega-stability, and Theorem 8.1 identifies nonforking
  with conditional probabilistic independence:
  <https://arxiv.org/abs/2302.01519>.
* Alexander Berenstein and C. Ward Henson, *Model theory of probability
  spaces with an automorphism*, arXiv:math/0405360.  Lemma 4.11 is (1.4),
  Theorem 4.12 is quantifier elimination, and Corollary 5.3 proves stability
  and identifies nondividing with dynamical independence:
  <https://arxiv.org/abs/math/0405360>.
* Lynn Scow, *Characterization of NIP theories by ordered graph-indiscernibles*,
  arXiv:1106.5153, recalls the classical stable-theory boundary between
  order-indiscernible sequences and indiscernible sets and provides the
  generalized-indiscernible context:
  <https://arxiv.org/abs/1106.5153>.
