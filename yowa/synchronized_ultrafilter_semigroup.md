# R-150: synchronized ultrafilters, Weyl cancellation, and the dilation-fixed nilpotent

## 0. Scope and verdict

Let `r>=3` be a least failed order, put

```text
G=Z^r / Z(1,...,1),
```

and regard an element of `G` as an absolute `r`-tuple of times modulo a
common translation.  This is the sign-safe configuration group: no time is
declared positive and no anchor has to remain the leftmost time.

There are two genuinely different ways to combine two copies of a bad
directional ultrafilter `p`.

```text
independent/Fubini indices:     p+p,
synchronized/common index:     2_*p.
```

The first is Ellis multiplication.  It is associative and every finite
iterated value at the diagonal has an ordinary, pairwise-separated,
one-generator realization.  At a least failed order it sends any two
directional factors to the product joining.  The second is the pushforward
of the diagonal self-coupling of `p`; it records the common-scale limit
`g_m+g_m`.  It is functorial and coassociative only while the index coupling
is retained.  It is not Ellis multiplication and is not determined by the
two marginal cluster joinings.

The distinction cannot be removed by WAP, positivity, a Weyl symmetry,
dilation recurrence, or idempotent selection.  For every `r>=3` there is a
compact metrizable WAP action on the root lattice, with the full `S_r`
symmetry, and a nonconstant continuous Ellis map `P` such that

```text
P^2=c_0,                 D_2(P)=P,                     (0.1)
```

where `D_2(P)` is the synchronized dilation limit.  More strongly, if `c`
is the long coordinate cycle, then all `r` sequences of maps

```text
R_(c^j g_m),       0<=j<r,
```

converge pointwise to the same `P`, their common-index product is the
identity for every `m`, and every iterated product of two or more limiting
directional maps sends the marked orbit to zero.  Convexification retains
all of this with positive affine maps.

The classical Ledrappier `Z^2` action supplies the measure-theoretic stress
test with one fixed observable:

```text
C(s_k)=1,
C(s_k+s_l)=1_(k=l),
C(2s_k)=1.                                               (0.2)
```

Thus both Fubini limits in (0.2) are zero while the synchronized diagonal is
one.  This is a genuine off-diagonal graph action, but of `Z^2`, not of one
cyclic generator.  The cyclic local model of R-142 reproduces every finite
operator/multiplicative part with one mixing `Z`-automorphism only by moving
the observable.  Consequently the remaining possible input is exactly the
simultaneous fixed-`T`, fixed-observable datum.  Abstract compact-semigroup
or idempotent calculus does not access it.

The route therefore yields an exact operation ledger and an exact no-go
theorem.  It does not prove the desired vanishing: preservation of a top
defect under a synchronized operation does not imply preservation under the
Fubini operation to which Ellis idempotence applies.

Here `D_2(P)` is shorthand for doubling the particular representing
sequence before taking its limit.  It is not asserted to be well defined
from the Ellis map `P` after the representing ultrafilter has been forgotten;
that non-well-definedness is part of the conclusion.

---

## 1. The root-lattice joining action

Let `T` be an invertible mixing probability automorphism.  On the compact
space `J_r(T)` of diagonally invariant `r`-fold self-joinings, define for an
absolute tuple `a=(a_0,...,a_(r-1))`

```text
B_[a] eta=(T^a_0 x ... x T^a_(r-1))_* eta.             (1.1)
```

Diagonal invariance makes (1.1) depend only on `[a] in G`, and

```text
B_g B_h=B_(g+h),       B_g Delta=Delta_g,       B_g Pi=Pi.  (1.2)
```

Here `Delta` is the diagonal joining and `Pi=mu^r`.  Put

```text
sep(g)=min_(i<j)|a_i-a_j|.                              (1.3)
```

This is independent of the representative.  A filter or ultrafilter on
`G` is called directional if it contains

```text
D_R={g:sep(g)>=R}                                      (1.4)
```

for every `R`.

Suppose `r` is least among failed mixing orders and

```text
Delta_(g_m) -> lambda != Pi,       sep(g_m)->infinity. (1.5)
```

Every proper marginal of `lambda` is product.  Push any free ultrafilter on
the index set through `m |-> g_m`; call the resulting directional
ultrafilter `p`.  Its Ellis lift is

```text
E_p(eta)=p-lim_g B_g eta,       E_p Delta=lambda.       (1.6)
```

No positivity cone is used here.  Negative and interlaced times are already
contained in `G`.

The coordinate permutation group `W=S_r` acts linearly on `G`.  It also
acts on joinings by coordinate permutation, and

```text
Delta_(w g)=w_*Delta_g.                                 (1.7)
```

Hence every `w_*p` is directional and

```text
E_(w_*p)Delta=w_*lambda !=Pi.                           (1.8)
```

For one homogeneous observable the scalar top correlation is `W`-invariant,
but (1.7)--(1.8) require no homogeneity.

---

## 2. Fubini multiplication and its exact ordinary closure

For ultrafilters `p,q in beta G`, write `p+q` for the ordered Fubini sum:

```text
A in p+q
 iff {g:{h:g+h in A} in q} in p.                       (2.1)
```

Then

```text
E_(p+q)=E_p o E_q.                                     (2.2)
```

The operation is associative.  The two orders need not agree in `beta G`,
even though `G` is abelian.  For every scalar WAP function the two Arens
evaluations agree; and at the diagonal the least-order joining calculation
below gives the same product value in both orders.

### Lemma 2.1 (directional filters are closed under ordered sums)

If `p,q` are directional, then `p+q` is directional.  The same is true for
`p+(-q)` and for every fixed finite ordered sum of signed directional
ultrafilters.

#### Proof

Fix `R` and `g in G`.  Choose a representative of `g`.  For every pair of
coordinates,

```text
|(g_i+h_i)-(g_j+h_j)|
 >= |h_i-h_j|-|g_i-g_j|.                               (2.3)
```

Thus `{h:g+h in D_R}` contains `D_(R+C_g)` and belongs to `q`.  The outer
set in (2.1) is therefore all of `G`, hence belongs to `p`.  Replacing `h`
by `-h` changes no absolute separation.  Iterate the argument for a finite
ordered sum.  QED.

The estimate is deliberately ordered.  It says that an inner directional
row defeats a previously fixed outer row.  It does not say that arbitrary
same-index sums of two moving rows remain separated.

### Lemma 2.2 (ordinary realization of a finite Fubini word)

Let `p_1,...,p_k` be pushed forward from ordinary directional sequences.
For every point `eta in J_r(T)`, the value

```text
E_(p_1+...+p_k) eta                                    (2.4)
```

is the limit of an ordinary sequence

```text
B_(g_(1,m_1(j))+...+g_(k,m_k(j))) eta,                 (2.5)
```

chosen from the original rows.  If `eta=Delta`, the rows in (2.5) can be
chosen with separation tending to infinity.  The same holds with arbitrary
fixed signs and Weyl transforms on the summands, provided each transformed
inner sequence remains directional.

#### Proof

Take a countable determining family of continuous tests on the metrizable
joining compactum.  Starting with the outermost index, choose the next
inner index sufficiently far to approximate the corresponding iterated
limit on the first `j` tests.  At the same choice impose separation at least
`j`; Lemma 2.1 shows that the cofinal inner set satisfying it belongs to the
relevant ultrafilter.  Continue through the finite word.  The diagonal
sequence of selected multi-indices proves (2.5).  Signs do not alter the
argument, because only absolute differences occur in (2.3).  QED.

### Proposition 2.3 (Fubini annihilation)

At a least failed order, for any two directional ultrafilters `p,q`,

```text
E_(p+q)Delta=Pi.                                       (2.6)
```

#### Proof

The joining `E_q Delta` has every proper marginal product.  In particular
its coordinates `1,...,r-1` have marginal `mu^(r-1)`.  Apply a directional
representative of `p`.  Conditional expectation from that product remote
space to the anchor is a fixed bounded operator, while every tensor factor
`U^(g_i-g_0)f_i` converges weakly to its mean by two-sided mixing.  The
rectangle moment tends to the product of all means.  This proves (2.6).
QED.

It follows that all Ellis idempotents in the directional tail send `Delta`
to `Pi`.  This is a valid idempotent theorem, but it acts on Fubini indices.

---

## 3. Diagonal self-coupling and synchronized operations

Let

```text
d:G->G x G,       d(g)=(g,g),
Sigma:G x G->G,   Sigma(g,h)=g+h.                      (3.1)
```

There are two points of `beta(G x G)` with the same two marginals `p`:

```text
p^diag=(beta d)(p),
p box p = the ordered Fubini product ultrafilter.       (3.2)
```

Their images under addition are

```text
(beta Sigma)(p^diag)=2_*p,
(beta Sigma)(p box p)=p+p.                             (3.3)
```

Thus the common-scale limit and the Ellis square differ before any joining
is evaluated.  Projection to the two marginal cluster joinings forgets
exactly the datum that distinguishes them.

The diagonal maps

```text
d_k(g)=(g,...,g)                                       (3.4)
```

are coassociative, and integer matrices are functorial:

```text
(LM)_*p=L_*(M_*p).                                     (3.5)
```

Accordingly, synchronized addition is perfectly associative while the
common index tag is retained.  The error is to perform one synchronized
step, discard its tag, and use Ellis/Fubini multiplication at the next step.

More generally, a partition `pi` of `{1,...,k}` specifies one common index
inside every block and independent ordered indices between blocks.  The
one-block partition gives `k_*p`, the discrete partition gives the Fubini
power `p+...+p`, and intermediate partitions give mixed expressions such as

```text
2_*p+p.                                                (3.6)
```

Substitution of set partitions is an associative operad.  There is no
canonical map collapsing all its operations to one binary operation on
cluster joinings.

### Separation audit

For a synchronized integer-linear image `L g_m`, directionality has to be
checked anew.  After a subsequence, every one of the finitely many output
coordinate differences is either a fixed integer or tends to infinity in
absolute value.  Fixed differences form blocks; the other block differences
escape.  An integer matrix can therefore create collisions even when every
input row is directional.  This is not a sign problem and cannot be repaired
by ordering the original times.

For example, if `w` is a transposition of two absolute coordinates, then

```text
g_m+w g_m                                               (3.7)
```

has those two output coordinates equal.  The two marginal limits in (3.7)
are the nonproduct joinings `lambda` and `w_*lambda`, the synchronized output
has a forced diagonal pair, and the independent/Fubini output is `Pi` by
Proposition 2.3.  Hence even the pair of marginal nonproduct cluster
joinings does not determine the output of addition.

---

## 4. Exact Weyl cancellation

Let `c=(0 1 ... r-1)` be the long cycle in `S_r`.  On the quotient root
lattice,

```text
I+c+...+c^(r-1)=0.                                     (4.1)
```

Indeed, in every absolute coordinate the sum contains each entry of an
absolute representative exactly once, so the result is a constant vector.
It is zero modulo the diagonal constants.

Consequently, for every finite row `g`,

```text
B_g B_(c g)...B_(c^(r-1)g)=Id                         (4.2)
```

on `J_r(T)`.  If `g_m` is a bad row, all `r` marginal cluster joinings are
coordinate permutations of `lambda` and are nonproduct, while their
same-index product in (4.2) is exactly the identity at every stage.  Every
ordered product of two of their directional Ellis limits sends `Delta` to
`Pi`.

Equation (4.2) is the strongest possible synchronized compatibility: it is
an identity of the actual one-generator coordinate-power maps, not merely a
scalar correlation identity.  It still gives no contradiction.  Passing
from (4.2) to the product of the limiting Ellis maps is precisely a forbidden
joint-continuity exchange.

For a homogeneous centered sign `G`, a collision created by a shorter Weyl
word only cancels repeated copies of `G` and leaves a lower-arity moment.
Least-order mixing makes that moment take its expected product value.  Thus
Weyl cancellation lowers the *number of distinct sites* only by creating a
tautological diagonal block; it does not preserve the original top
cumulant.

---

## 5. A Weyl-symmetric WAP model with `P^2=0` and `D_2(P)=P`

This section shows that no abstract WAP or positive-affine theorem can
identify the two operations in (3.3).

Choose `v in G` with trivial `W=S_r` stabilizer and with all absolute
coordinate differences nonzero.  Put

```text
S={2^k wv:k>=1, w in W} subset G,
x=1_S in {0,1}^G.                                     (5.1)
```

Let `R_g` be the shift

```text
(R_g y)(h)=y(h+g),
K=closure{R_g x:g in G}.                               (5.2)
```

### Lemma 5.1 (translation finiteness)

For every `0!=d in G`, the intersection

```text
S intersect (S-d)                                      (5.3)
```

is finite.

#### Proof

Average an inner product over the finite group `W` and use its norm.  Every
`wv` has the same norm `a>0`.  If

```text
2^k wv-2^l w'v=d,                                     (5.4)
```

then

```text
|2^k-2^l|a<=||d||.                                     (5.5)
```

For unbounded `k,l`, (5.5) forces `k=l`.  Equation (5.4) then forces
`wv=w'v` for all sufficiently large `k`, and hence `d=0`.  Thus a fixed
nonzero `d` has only finitely many representations.  QED.

Translation finiteness gives the exact orbit closure

```text
K={R_g x:g in G} union {R_g e_0:g in G} union {0}.      (5.6)
```

Indeed, an unbounded translate cluster with two ones at fixed sites would
give infinitely many representations of their nonzero difference by two
points of `S`.  A nonzero cluster with one one is a singleton translate.

It also proves that the coordinate function

```text
F(g)=x(g)=1_S(g)                                       (5.7)
```

is WAP.  If two existing iterated binary limits of `F(a_i+b_j)` were
unequal, two distinct translates of `S` would have infinite intersection,
contradicting Lemma 5.1.  The coordinate translates of `F` separate `K`, so
`K` is a compact metrizable WAP flow.

In more detail, if one of the two index sequences were eventually constant,
the iterated limits would agree tautologically.  Otherwise thin both to
distinct values.  An iterated limit equal to one makes two different rows
eventually one on infinitely many common columns, producing the forbidden
infinite intersection.  The WAP functions form a uniformly closed
translation-invariant algebra, so the algebra generated by the coordinate
translates is WAP and is dense in `C(K)`.

### Proposition 5.2 (dilation-fixed transient map)

For every `w in W`, the maps `R_(2^k wv)` converge pointwise on `K` to the
same continuous Ellis map `P`, given by

```text
P(R_g x)=R_g e_0,
P(R_g e_0)=0,
P(0)=0.                                                (5.8)
```

Moreover,

```text
P^2=c_0,
lim_k R_(2(2^k wv))=P.                                (5.9)
```

Thus the synchronized dilation fixes `P`, while its Ellis/Fubini square is
the zero map.

#### Proof

At the origin, `x(2^k wv)=1`.  At a fixed nonzero site `h`, the equality
`x(2^k wv+h)=1` can hold for only finitely many `k`, by Lemma 5.1.  Hence

```text
R_(2^k wv)x ->e_0.                                     (5.10)
```

Commutation gives the first formula in (5.8), and a singleton translated by
an escaping sequence tends to zero.  This proves pointwise convergence and
`P^2=c_0`.  Continuity of `P` also follows from the WAP property; it can be
checked directly on the three layers in (5.6).  Finally

```text
2(2^k wv)=2^(k+1)wv,                                  (5.11)
```

so the doubled sequence has the same ordinary pointwise limit.  QED.

### Corollary 5.3 (synchronized Weyl identity versus every iterated limit)

For `g_k=2^k v`, all maps `R_(c^j g_k)`, `0<=j<r`, converge to `P`, but

```text
product_(j=0)^(r-1) R_(c^j g_k)=Id                    (5.12)
```

for every `k`, whereas `P^m=c_0` for every `m>=2`.

This combines dilation recurrence, full root symmetry, exact common-scale
compatibility, WAP, and a nonzero transient cluster in one model.

Passing to `Prob(K)` makes every `R_g` and `P` a positive affine map of a
compact Bauer simplex.  Equations (5.9) and (5.12) survive verbatim.  The
flow has only the recurrent probability `delta_0`: its two nonfixed layers
are countable infinite orbits.  Equivalently, every invariant mean of
`1_S` is zero.  Indeed, distinct translates of `S` intersect only finitely;
`N` such translates are disjoint modulo an invariant mean, so

```text
N m(S)<=1
```

for every `N`.  Amenable averaging and minimal-idempotent selection therefore
retain only the zero layer.

---

## 6. Pairwise-independent joining and XOR audit

The marker can be coupled to the standard pure top-interaction family.  For
`t in [-1,1]`, let `nu_t` be the law on `r` fair signs with

```text
nu_t(a_0,...,a_(r-1))
 =2^(-r)(1+t product_i a_i).                           (6.1)
```

Every proper marginal is product and the top sign moment is `t`.  At
`t=1` this is deterministic XOR; for `0<|t|<1` it is the full-support noisy
XOR law.  Mapping a marker state `y` to `nu_(rho y(0))`, and extending
affinely over `Prob(K)`, preserves the scalar ledger

```text
bad layer: t=rho,          zero layer: t=0.             (6.2)
```

Thus pairwise independence, full support, or extremality of the XOR endpoint
does not relate synchronized and Fubini index couplings.  This construction
is not claimed to be a coordinate-power joining action of one `T`; it has a
precise purpose: an operation defined only from the limiting joining and its
proper marginals cannot recover the discarded index coupling.

The standard relative square of `nu_t` gives the positive channel
`N^*N` with eigenvalue `t^2`, so its finite powers retain a nonzero defect.
That is a third operation.  It identifies a whole remote block and is not
the coordinate-sum operation (2.2); finite graph rows have singular changing
remote laws.  Consequently neither XOR nor relative composition supplies a
defect-preserving Ellis idempotent.

---

## 7. Ledrappier's exact common-scale stress test

Let

```text
Y={x in F_2^(Z^2):
   x_(i,j)+x_(i+1,j)+x_(i,j+1)=0 for all (i,j)}        (7.1)
```

with Haar measure, and let `S_1,S_2` be the coordinate shifts.  This is the
standard mixing `Z^2` algebraic action which is not mixing of order three.
For

```text
G(x)=(-1)^(x_(0,0)),
s_k=(2^k e_1,2^k e_2),                                (7.2)
```

Frobenius gives

```text
(1+u+v)^(2^k)=1+u^(2^k)+v^(2^k),                      (7.3)
```

and hence

```text
C(s_k)=int G (S_1^(2^k)G)(S_2^(2^k)G)=1.              (7.4)
```

If `k<l` and `N=2^k+2^l`, reduction modulo `1+u+v` gives

```text
1+u^N+v^N
 -> 1+u^N+(1+u)^N
 =u^(2^k)+u^(2^l) !=0.                                (7.5)
```

Haar character orthogonality therefore yields

```text
C(s_k+s_l)=0                  (k!=l),
C(s_k+s_k)=C(s_(k+1))=1.                              (7.6)
```

Both ordered iterated limits of `C(s_k+s_l)` are zero; the literal diagonal
is identically one.  Here the observable is fixed, the maps are genuine
off-diagonal graph maps, every sign is centered, and no approximation or
subsequence is involved.  The only excluded hypothesis is the acting group:
the two role directions are independent generators of `Z^2`.

This test is stronger than an arbitrary XOR joining.  It shows that all
compact-semigroup, WAP, positivity, multiplication, Frobenius, and
common-scale identities are compatible with a real multiple-mixing failure
for a noncyclic action.  A proof for a `Z`-automorphism must use cyclicity in
a way not expressible by the abstract configuration-group semigroup alone.

---

## 8. One cyclic generator and the moving-observable boundary

For homomorphisms

```text
alpha_m:Z^d->Z,
|alpha_m(g)|->infinity for every fixed 0!=g,           (8.1)
```

and the Koopman unitary `U` of one fixed mixing automorphism, the moving
powers `U^(alpha_m(e_j))` generate the full universal `C(T^d)` norm in the
sequence algebra.  Their Hilbert-ultrapower sector contains the regular
representation of `Z^d`.  Hence all polynomial group identities, inverse
words, Gram positivity, and Weyl linear relations used above already survive
cyclic embedding.

R-142 goes further: one fixed standard mixing `Z`-automorphism and moving
signs realize in a tracial ultrapower the full soft simplex field, including
proper product faces and a nonzero top cell.  In particular, every fixed
finite Ledrappier/simplex common-scale diagram and every polynomial operator
identity used in Sections 3--7 can be reproduced with one cyclic generator.
The reproducing sign is orthogonal to the constant diagonal; every genuinely
fixed bounded observable of that standard product automorphism mixes at all
orders.  No claim is made that the entire marker flow of Section 5 is a
cyclic factor.

Thus the semigroup ledger isolates the same two-by-two boundary by a different
route:

```text
Ledrappier/marker:   fixed observable, independent role directions;
cyclic local model: one fixed generator, moving observable.               (8.2)
```

Neither half implies the missing simultaneous fixed-generator,
fixed-observable theorem.

---

## 9. Why amenability and approximate invariant vectors erase the defect

An invariant mean applied to the WAP orbit gives the Jacobs--de
Leeuw--Glicksberg recurrent component.  Proposition 5.2 shows explicitly
what happens: the marked level set is translation-finite and has zero value
under every invariant mean.  Følner averages converge only toward the
absorbing layer.

The same issue appears in Hilbert space.  Regular-representation vectors
along escaping group elements are weakly orthogonal, while same-index
inverse or Weyl words can equal the identity exactly.  Approximate invariant
vectors furnished by amenability control Følner averages, not a prescribed
sparse diagonal.  They therefore prove at most density/Cesaro annihilation.
They cannot replace

```text
lim_m Phi(g_m,g_m)
```

by either iterated limit of `Phi(g_m,g_n)`.

In particular, choosing a minimal idempotent in the directional tail is
legitimate and returns the product by Proposition 2.3.  Choosing an
idempotent that still charges the sparse bad diagonal is exactly the false
recurrence promotion refuted by (5.9).

---

## 10. Exact missing step and theorem strength

The strongest defect-preserving synchronized operations available from a
bad sequence are:

1. Weyl pushforwards `w_*p`, which preserve nonproductness by coordinate
   permutation;
2. diagonal coupling `p^diag`, which retains every same-index identity;
3. integer dilations `k_*p`, when a chosen common-scale subsequence happens
   to retain a defect;
4. relative Markov compositions, which retain spectral mass but leave the
   coordinate-sum category.

The only associative compact-semigroup operation with unconditional
ordinary one-generator closure is the Fubini sum, and Proposition 2.3 kills
its defect at the second directional step.  Synchronized operations are
associative only in the larger partition/coupling operad.  Forgetting the
coupling is irreversible.

A successful continuation must therefore prove a statement of the following
form from the simultaneous fixed-`T`, fixed-observable hypotheses:

```text
a nonzero synchronized top coefficient
   forces a nonzero coefficient on an independently indexed/Fubini word,
or forces a separated lower-block coefficient.                         (10.1)
```

No abstract WAP, Ellis, positivity, Weyl, dilation, amenability, or joining
marginal axiom proves (10.1).  The WAP model refutes all of them together;
Ledrappier refutes them with fixed observables and genuine graph joinings for
`Z^2`; the cyclic local model refutes every finite operator version for one
`Z` when the observable may move.

For the actual least-order homogeneous correlation, directly proving (10.1)
with a forbidden two-point or lower-order output is already a full
multiple-mixing step.  Calling it diagonal continuity, recurrence of the bad
level set, or idempotent preservation does not weaken it.

---

## 11. Quantifier and circularity audit

1. **Arbitrary signs.**  Absolute tuples are taken modulo common
   translation.  Lemma 2.1 uses absolute differences and works for sums and
   differences.  No time is assumed positive.
2. **Pairwise separation.**  Fubini words have separation only because inner
   indices are selected after outer rows.  Synchronized linear images are
   separately audited and may have collision blocks.
3. **Ordinary versus iterated convergence.**  Ellis multiplication is an
   iterated ultralimit.  Lemma 2.2 gives an ordinary selected sequence for
   every fixed finite word.  It does not identify that sequence with the
   common diagonal.
4. **Associativity.**  Fubini multiplication is associative; diagonal
   duplication is coassociative; partition substitution is associative.
   The gap comes from changing the index coupling, not from a parenthesizing
   ambiguity.
5. **Least failed order.**  It is used exactly in Proposition 2.3 to make
   proper marginals product.  The WAP and Ledrappier tests are independent
   stress models, not asserted counterexamples for a `Z`-automorphism.
6. **Fixed observable.**  Ledrappier has one; R-142's cyclic realization does
   not.  The distinction is stated rather than silently discarded.
7. **No pairwise-independence shortcut.**  Section 6 includes both soft and
   deterministic XOR and distinguishes relative Markov composition from
   coordinate addition.
8. **No density replacement.**  The marked bad set has zero value under
   every invariant mean.  Nothing here upgrades a Cesaro or IP statement to
   ordinary convergence.
9. **All finite orders.**  The root-lattice and Weyl constructions work for
   every fixed `r>=3`; they do not constitute an induction from `r` to
   `r+1`.

## 12. Route status

The proposed compact-semigroup promotion is exhausted at the precise
diagonal/Fubini boundary.  There is a complete associative operation with
ordinary separated one-generator closure, but it annihilates every
directional defect.  There are complete synchronized operations preserving
much stronger common-scale structure, but they live in a coupling operad and
do not descend to the Ellis product.  The dilation-fixed, Weyl-symmetric WAP
nilpotent and the Ledrappier computation show that all standard idempotent and
double-limit bridges fail before the genuinely cyclic constant-diagonal
input is used.
