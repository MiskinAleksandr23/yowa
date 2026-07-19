# R-413: parastrophic selector measurability, proper-role intersections, and
# the address-extraction gap

## 0. Scope and outcome

Assume hypothetically that the external joint Latin comparison of
R-409/R-411 can be implemented inside the physical face hierarchy without
attenuating a nonzero response.  This note tests a possible contradiction:
use forward, adjoint, and every parastrophic division identity to make the
same face-address label measurable in several proper-role algebras, then
kill it by independence.

There is a rigorous conditional route, but its hypotheses are not supplied
by the current hierarchy.

1. If two role coalitions have product law on their union, then the
   intersection of their completed coordinate algebras is exactly the
   algebra of their common roles.  Hence a label, or fixed bijective
   transforms of it, measurable in both coalitions is carried by the common
   roles.  If it is also independent of those roles, it is constant.
2. If a state-preserving positive unital map retains the `L2` norm of a
   bounded variable, Kadison equality puts that variable in its
   multiplicative domain.  Applied to a faithful finite-group character of
   a selector, this produces a measurable selector of the same law.  If the
   map intertwines dynamics and the source selector is the static face
   address, the physical selector is invariant; mixing makes it constant.
3. Norm retention is presently known only for a response **payload vector**,
   not for a faithful address character or a multiplicatively generating
   address algebra.  Kadison therefore extracts at most the factor generated
   by that payload.  It does not identify the factor with the face address.
4. Product law inside each proper coalition does not make different
   complementary-coalition algebras have trivial intersection.  There is a
   sharp affine MDS stress.  On

   ```text
   x_0+...+x_(R-1)=0             over F_q,
   ```

   choose pairwise distinct coefficients `c_i` and

   ```text
   H=sum_i c_i x_i.
   ```

   Then `H` is a nontrivial full-Latin function of every `R-1` coordinate
   complement and is independent of every `R-2` coordinates.  All proper
   marginals are product; all operations are affine, medial, and closed under
   parastrophes.  Thus even a common full-Latin selector in every maximal
   proper-role algebra need not be trivial.
5. For `phi=-sum`, solving for another role gives a selector depending on
   the old selector and all remaining roles, not a fixed bijective transform
   of the old selector.  Forward and adjoint branch identities do not change
   that fact.  The hard tensor/MDS stresses realize the same threshold-
   secret behavior.

The exact surviving one-`T` route is now narrow: prove that nonattenuating
positive payload transport preserves a faithful **static address** algebra,
or prove that parastrophic transports place one fixed selector in two role
algebras whose union is still a proper product marginal.  Either statement
would close the selector branch.  Neither follows from the presently proved
face, division, FZ/Pinsker, or Hilbert identities.

---

## 1. Coordinate-algebra intersections under an actual product marginal

Let `(X_i,B_i,mu_i)`, `i in K`, be standard probability spaces, and write

```text
F_I=sigma(x_i:i in I)                                  (1.1)
```

inside the completed product probability algebra on `prod_(i in K)X_i`.

### Lemma 1.1 (exact product intersection)

For all `I,J subset K`,

```text
F_I intersection F_J=F_(I intersection J)   modulo null sets. (1.2)
```

Equivalently, the coordinate conditional expectations obey

```text
E_I E_J=E_J E_I=E_(I intersection J).                (1.3)
```

#### Proof

It is enough to test (1.3) first on a bounded product function
`f=product_i f_i(x_i)`.  `E_I` replaces every factor with index outside
`I` by its integral.  Applying `E_J` additionally integrates precisely the
indices outside `J`, leaving exactly the factors in `I intersection J`.
Finite linear combinations of product functions are dense in `L2`; the
conditional expectations are contractions, so (1.3) holds on all `L2`.

If `f` is measurable in both algebras, then `E_If=E_Jf=f`, and (1.3) gives
`f=E_(I intersection J)f`.  This proves one inclusion in (1.2); the other
is immediate.  Completion changes neither conclusion.  QED.

### Corollary 1.2 (joining version)

Let `lambda` be a joining on coordinates indexed by a finite set `L`, and
suppose its marginal on `I union J` is the corresponding product measure.
Then (1.2)--(1.3) hold inside that marginal and hence inside the completed
joining algebra for variables measurable in `F_(I union J)`.

In particular, at a least failed order, the conclusion applies whenever
`I union J` is a proper role set.

### Corollary 1.3 (bijective-selector form)

Let `A` take values in a standard Borel space, and suppose

```text
tau_I(A) in F_I,             tau_J(A) in F_J,         (1.4)
```

where `tau_I,tau_J` are fixed Borel bijections onto their images.  Under the
hypothesis of Corollary 1.2,

```text
A in F_(I intersection J).                           (1.5)
```

If in addition `A` is independent of `F_(I intersection J)`, then `A` is
almost surely constant.

#### Proof

Invert the two bijections to see that `A` is measurable in both `F_I` and
`F_J`, and use (1.2).  If a random variable is measurable in an algebra and
independent of that same algebra, every event in its generated algebra has
probability zero or one.  Standardness makes the variable constant.  QED.

There is also a conditional form which is often more useful.  Put

```text
S=X_(I intersection J),
U=X_(I minus J),
V=X_(J minus I).
```

Under the product marginal, `U` and `V` are conditionally independent over
`S`.  If

```text
a(S,U)=b(S,V) almost surely,                          (1.6)
```

then their common value is `S`-measurable.  This follows either from
Lemma 1.1 or by disintegrating: a product of two conditional laws supported
on a diagonal must consist of equal Dirac masses.  If both sides of (1.6)
are conditionally uniform because they are Latin in a private coordinate,
equality is impossible on a nontrivial alphabet.

---

## 2. Why complementary proper-role algebras are different

It is invalid to apply Lemma 1.1 merely because each of two coalitions has
an internally product marginal.  Their **union** must also have product
law.  Complementary maximal proper coalitions usually have full union, where
the top-order joining defect lives.

The following finite model is sharp.

### Theorem 2.1 (MDS common-secret stress)

Fix `R>=3`, choose a prime power `q>=R`, and choose pairwise distinct

```text
c_0,...,c_(R-1) in F_q.                               (2.1)
```

Let `lambda` be Haar measure on the hyperplane

```text
V={x in F_q^R:sum_i x_i=0},                           (2.2)
```

and define

```text
H(x)=sum_i c_i x_i.                                  (2.3)
```

Then:

```text
(a) every proper coordinate marginal of lambda is product uniform;
(b) H is uniform and independent of every R-2 coordinates;
(c) for every k,
    H=sum_(j!=k)(c_j-c_k)x_j;                         (2.4)
(d) the map in (2.4) is full Latin in its R-1 inputs;
(e) H belongs to the intersection of all completed complement algebras
    intersection_k F_(hat k), and is nonconstant.
```

#### Proof

Projection of `V` onto any `R-1` coordinates is a linear bijection, since
the omitted coordinate is minus their sum.  This proves (a).

Fix any `R-2` coordinates and call the two free indices `k,l`.  Their sum
is fixed, while (2.3) varies with coefficient `c_k-c_l`, which is nonzero.
As one free coordinate runs uniformly over `F_q`, `H` runs uniformly over
`F_q`.  This proves (b).

Substitute `x_k=-sum_(j!=k)x_j` into (2.3) to obtain (2.4).  Every coefficient
`c_j-c_k` is nonzero, so fixing all but one input leaves an affine bijection
of `F_q`; this is (d).  Formula (2.4) puts the same nonconstant `H` in every
complement algebra, proving (e).  QED.

All maps in Theorem 2.1 are affine quasigroup maps.  They have measurable
divisions, satisfy the medial matrix identity, and their whole parastrophic
family satisfies the R-128 identities.  Applying the construction
coordinatewise at every integer time gives an invariant self-joining of
`R` copies of the same `F_q` Bernoulli shift.  Every proper complete-process
marginal is product, while the Bernoulli process `(H_n)` is a common factor
of every complement process algebra through a coordinatewise full-Latin
map.

This process is a stress for abstract joining, division, and parastrophic
arguments.  It is not a separated off-diagonal cluster of the Bernoulli
shift, which is mixing of all orders.

The theorem pinpoints the intersection mistake: although every
`F_(hat k)` has an internally product law, the union of two different
complements is all `R` roles.  Its law is (2.2), not product, and its
complement algebras can have a large common factor.

---

## 3. Kadison equality and exact selector extraction

Let

```text
P:L_infinity(Omega,mu)->L_infinity(Omega',nu)         (3.1)
```

be positive, unital, and state preserving:

```text
integral Pg dnu=integral g dmu.                       (3.2)
```

Positive maps from a commutative C-star algebra are completely positive,
so Kadison--Schwarz applies.

### Theorem 3.1 (norm equality gives a multiplicative factor)

If `f in L_infinity(mu)` and

```text
||Pf||_(L2(nu))=||f||_(L2(mu)),                       (3.3)
```

then `f` belongs to the multiplicative domain of `P`:

```text
P(fg)=P(f)P(g),
P(conjugate(f)g)=conjugate(Pf)P(g)                   (3.4)
```

for every bounded `g`.  Consequently `P` is a unital star-homomorphism on
the algebra generated by `f` and `conjugate(f)`.

#### Proof

Kadison--Schwarz gives the positive function

```text
D=P(conjugate(f)f)-conjugate(Pf)Pf>=0.               (3.5)
```

State preservation and (3.3) give `integral D dnu=0`, so `D=0` almost
everywhere.  Applying the same statement to the adjoint product (identical
in the commutative domain), or the standard multiplicative-domain theorem
for completely positive maps, yields (3.4).  QED.

### Corollary 3.2 (faithful finite selector)

Let `A` be uniform on `Z/NZ` and put

```text
zeta=exp(2 pi i A/N).                                 (3.6)
```

If (3.3) holds for `f=zeta`, then `Pzeta` is an `N`-th-root-valued unitary
with the same uniform law.  It therefore defines a measurable selector
`A'` uniform on `Z/NZ`, and `P` pulls every function of `A` back to the same
function of `A'`.

#### Proof

Theorem 3.1 gives

```text
(Pzeta)^N=P(zeta^N)=1,
|Pzeta|^2=P(|zeta|^2)=1.                              (3.7)
```

It also gives `P(zeta^k)=(Pzeta)^k`.  State preservation transfers every
finite Fourier moment of the uniform law, which determines the law on
`Z/NZ`.  QED.

An equivalent partition version assumes norm equality for the atom
indicators of a finite selector.  Equality puts all those projections in
the multiplicative domain and produces a measure-preserving factor map.
If the adjoint channel has equality on the image algebra as well, the two
selector algebras are mod-zero isomorphic; the one-sided conclusion above
is enough here.

---

## 4. The static-address contradiction, conditional on extraction

The word address in the external face dilation is an index.  The diagonal
physical action of `T` acts on the cell contents and leaves that address
fixed.  Let `S` denote the identity action on the address algebra.

### Proposition 4.1 (a static physical address in a mixing system is trivial)

Suppose `T` is ergodic and `P` in (3.1) intertwines the source and target
dynamics.  If `A` is a finite static address, `SA=A`, and norm equality
(3.3) holds for its faithful character, then the selector `A'` of
Corollary 3.2 is constant.  In particular a nontrivial uniform address
cannot satisfy these hypotheses.

#### Proof

Intertwining and Corollary 3.2 give

```text
T(Pzeta)=P(Szeta)=Pzeta.                              (4.1)
```

Ergodicity makes every invariant bounded function constant.  This
contradicts the transferred uniform nontrivial law.  QED.

Mixing is more than enough for ergodicity.  This is a genuinely one-`T`
obstruction: the external label extension carries an identity factor and is
not itself mixing.

There is a related zero-entropy endpoint.  If a finite extracted selector
is not static but the parastrophic maps make it a nontrivial coordinatewise
Latin factor of the physical process, R-336's finite-process theorem gives
entropy at least `log 2`.  It is therefore impossible after legitimate
Pinsker localization to a mixing zero-entropy factor.  For an atomless
medial selector, R-128 rectifies the operation to a compact abelian affine
model, and the compact-group entropy theorem gives the analogous
contradiction.  Both consequences begin **after** a physical selector and
its coordinatewise operation have been extracted.

---

## 5. Why response norm retention does not yet extract the address

Theorem 3.1 is sometimes overread.  It applies to the bounded variable whose
norm is retained.  A least-order defect and the R-405 direct limit provide
a nonzero response payload `y` and retain the norm of its common-word Hilbert
copy.  They do not provide norm equality for a faithful word-address
character.

Even if the positive comparison satisfies

```text
||Py||_2=||y||_2,                                    (5.1)
```

Kadison gives only a factor generated by `y`.  To obtain the address one
needs at least one of the following additional assertions:

```text
(a) sigma(y) contains a faithful address character;
(b) norm equality holds on a unital multiplicative address algebra;
(c) a family of retained payloads separates all face addresses and its
    multiplicative closure is also retained.                         (5.2)
```

None is a Hilbert-space consequence of forward and adjoint face recursion.
The response range is a closed pure-top subspace, not a subalgebra.  Products
of retained response vectors can leave that subspace, and conditional
expectation need not preserve their norms.

R-409's Bernoulli calculation makes the distinction quantitative.  The
common and product payload vectors have equal `L2` norm but different
`L-infinity` norms and fourth moments.  A positive unital exact alignment
must attenuate.  The external faithful label character, by contrast, is
transported isometrically only while the disjoint label algebra is retained.

R-408 gives a dynamical version of the same warning: a norm-retaining face
response may lie entirely in the relatively weak-mixing part of a
Furstenberg--Zimmer tower.  Norm retention does not place it in a compact
module or produce a measurable selector.  Relative Pinsker measurability
does not repair that implication.

---

## 6. Parastrophes do not align the selector across orientations

For the external label operation

```text
a=phi(b_1,...,b_s)=-sum_i b_i,                       (6.1)
```

the `k`-th division is

```text
b_k=-a-sum_(i!=k)b_i.                                (6.2)
```

Thus the selector in the divided orientation is not a fixed bijective
transform of `a`; it depends on all the other role labels.  On the label
diagonal all variables agree, as required by R-409, but away from the
diagonal (6.2) supplies no two-role or smaller-coalition alignment.

The same phenomenon persists for every affine MDS stress in Theorem 2.1.
All parastrophes and all coordinate sections are bijective, yet the common
secret remains threshold `R-1`: it is independent of every `R-2` roles.
Parastrophic closure changes which maximal coalition decodes it, but it does
not lower the threshold.

Consequently, the following conditional statement is valid but presently
unusable:

> If all-orientation physical comparisons produce fixed bijective transforms
> of one selector in two role coalitions whose union is a proper product
> marginal, and the selector is independent of their shared roles, then the
> selector is trivial by Corollary 1.3.

Forward and adjoint identities act on the selected face range after an
address has been chosen.  R-409 proves that the external Latin branches
satisfy both identities exactly.  Hence those identities do not force the
off-diagonal selectors from different parastrophes to be fixed transforms
of one another.

---

## 7. Exact frontier and quantifier audit

There are two sufficient continuations.

```text
I.  Prove that nonattenuating positive physical transport preserves a
    faithful static face-address character.  Kadison plus Proposition 4.1
    then gives an immediate contradiction.

II. Prove that all parastrophic transports place one selector, up to fixed
    bijections, in two coalitions I,J with I union J still proper.  The
    product intersection lemma then gives a contradiction.             (7.1)
```

The MDS theorem shows why `I union J` cannot be omitted.  The
multiplicative-domain theorem shows why preservation of one arbitrary
payload cannot be silently replaced by preservation of the address algebra.

All statements are identities of completed probability algebras.  No value
is substituted on a null diagonal.  The role-intersection lemmas use only
proper marginals whose product law is actually known.  No order or sign of
physical times enters: arbitrary signed separated tuples are normalized by
a common time shift before the face hierarchy is formed, and the subsequent
selector calculations use only its certified face maps.

The finite and Bernoulli stresses are not claimed to be bad off-diagonal
clusters.  They test only the proposed implications from abstract
parastrophic, positive, or Hilbert data.  The remaining implications in
(7.1) are one-`T` origin statements and are not assumed.

