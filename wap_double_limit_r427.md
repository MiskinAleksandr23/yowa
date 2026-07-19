# R-427 — Ordered-gap WAP calculus, Arens products, and the synchronized-square boundary

## 0. Outcome

Let `r>=3`, put `d=r-1`, and suppose that `T` is mixing of every order
below `r`.  After passing to one temporal order and translating the least
time to zero, every candidate bad row has positive adjacent gaps

```text
g=(g_1,...,g_d),             min_j g_j ->infinity.       (0.1)
```

The ordered-gap formulation gives two exact gains.

1. For fixed values of all the other gaps, sending one gap to infinity
   splits the correlation into the product of its two consecutive block
   correlations.  Consequently every independently iterated collection of
   free gap-ultrafilter limits is given by the corresponding interval
   partition, independently of the order of iteration.  Sending all gaps
   independently gives the product of the individual means.  This uses
   only ordinary twofold mixing.
2. Every gap row can be halved inside the same positive order cone.  After
   fixing the coordinatewise parities,

   ```text
   g_m=2h_m+e,             e in {0,1}^d fixed,           (0.2)
   ```

   and both `h_m` and `h_m+e` remain fully separated.  On the complete
   graphical WAP hull, every directional Ellis cluster `p` satisfies

   ```text
   p^2=c_Pi,                                             (0.3)
   ```

   where `c_Pi` is the constant product-joining map.  Hence continuity of
   squaring along the actual half-row,

   ```text
   A_(h_m)->p       implies       A_(2h_m)->p^2,         (0.4)
   ```

   would force the original row to converge to product.  In particular,
   joint continuity of Ellis multiplication on directional boundary pairs
   would prove the order-`r` mixing step.

Condition (0.4) is the exact unavailable assertion.  WAP makes the Ellis
semigroup compact, commutative, associative, and separately continuous;
it does not make the squaring map continuous.  The Arens square is the
independent/Fubini limit

```text
lim_i lim_j A_(h_i+h_j),                               (0.5)
```

whereas (0.4) concerns the synchronized limit

```text
lim_i A_(h_i+h_i).                                     (0.6)
```

The two copies of the index in (0.5) cannot be identified.  A
superlacunary WAP detector has matrix `delta_(ij)` in (0.5)--(0.6), and the
stronger R-150/R-250 marker has a nonconstant boundary map `P` with
independent square `P^2=c_0` but nonzero synchronized square.  Positivity
and affine convexification retain this failure.

The test systems locate all hypotheses sharply.  Bernoulli shifts make the
directional boundary trivial.  Finite cyclic one-`T` parity processes and
rotations have honest ordered one-generator origin and nonzero separated
rows, but they fail mixing and therefore fail (0.3).  Pure parity joinings
have exactly the proper product marginals of a least-order cluster, but an
abstract joining does not carry the off-diagonal graph-hull multiplication.

Thus ordered one-dimensional gaps do expose a precise proof mechanism:
prove graph-origin continuity of synchronized squaring, directional
idempotent localization, or an equivalent reduced `*`-representation.  No
such theorem follows from Grothendieck, WAP, Arens associativity,
commutativity, positivity, or the current joining identities.

---

## 1. Ordered normalization and the exact transfer word

Write

```text
U^n f=f o T^n.
```

Start with an arbitrary signed pairwise-separated tuple.  There are only
finitely many temporal orders, so pass to a subsequence with one fixed
order, permute the functions together with their times, and subtract the
least time.  This gives

```text
s_0=0,
s_j=g_1+...+g_j,                 1<=j<=d,               (1.1)
g_j>0.
```

Pairwise separation is now equivalent to `min_j g_j->infinity`.  No
original negative time or labeled role has been discarded.

For bounded functions `f_0,...,f_d`, define

```text
C_f(g)=int f_0 product_(j=1)^d U^(s_j)f_j dmu.          (1.2)
```

Let `M_f` denote multiplication by `f`.  Reading operators from right to
left gives the exact Koopman/multiplication word

```text
C_f(g)
 =<1,M_(f_0)U^(g_1)M_(f_1)U^(g_2)...
                         U^(g_d)M_(f_d)1>.              (1.3)
```

There is no compactness or limiting statement in (1.3).

Put

```text
S=N_0^d,
Dg=(0,g_1,g_1+g_2,...,g_1+...+g_d)
       in G=Z^r/Z(1,...,1).                             (1.4)
```

Both `S` and `G` are additive semigroups, and `D` is an injective
homomorphism onto the closure of one temporal order cone.  For `i<j`,

```text
(Dg)_j-(Dg)_i=sum_(l=i+1)^j g_l.                       (1.5)
```

Hence `min_l g_l->infinity` implies root properness, and sums of two late
positive-gap rows remain root-proper without any cancellation audit.

On the compact space of diagonally invariant `r`-fold self-joinings put

```text
B_a eta=(T^(a_0) x ... x T^(a_d))_*eta,                (1.6)
```

where `a` is read modulo common translation.  Then

```text
B_aB_b=B_(a+b),
B_(Dg)Delta=(Id,T^(s_1),...,T^(s_d))_*mu,
B_aPi=Pi.                                               (1.7)
```

Thus addition of gap vectors is literal composition of the graphical
joining actions.  It is not concatenation of the multiplication operators
in (1.3); the latter retain the intervening fixed observables.

---

## 2. One-gap factorization and all independent gap limits

Fix a cut `j`, `1<=j<=d`.  Define the consecutive block observables

```text
L_j(g_<j)=product_(i=0)^(j-1) U^(s_i)f_i,

R_j(g_>j)=product_(i=j)^d U^(s_i-s_j)f_i.              (2.1)
```

The first depends only on `g_1,...,g_(j-1)`, and the second only on
`g_(j+1),...,g_d`.  Formula (1.2) becomes

```text
C_f(g)=int L_j(g_<j) U^(s_j)R_j(g_>j)dmu,
s_j=s_(j-1)+g_j.                                       (2.2)
```

### Lemma 2.1 (literal one-gap split)

If `T` is twofold mixing, then, for every fixed choice of all gaps other
than `g_j`,

```text
lim_(g_j->infinity) C_f(g)
 =C_[0,j-1](g_<j) C_[j,d](g_>j),                       (2.3)
```

where the two factors are the moments of the two blocks rebased at their
left endpoints.

#### Proof

For fixed other gaps, both functions in (2.2) are fixed bounded
observables.  Since `s_j->infinity`, ordinary twofold mixing gives

```text
int L_j U^(s_j)R_j ->int L_j int R_j.
```

These two integrals are exactly the right side of (2.3).  QED.

The quantifiers are important.  For every fixed transverse gap vector and
every `epsilon>0`, mixing supplies a threshold

```text
N=N(epsilon,f_0,...,f_d,(g_l)_(l!=j)).                 (2.4)
```

Nothing makes this threshold uniform while the transverse gaps move.

For `J subset {1,...,d}`, cutting the line at every member of `J` gives an
interval partition `I(J)` of the role set `{0,...,d}`.  For a block
`I=[a,b]`, write

```text
C_I=integral product_(i=a)^b U^(s_i-s_a)f_i dmu,       (2.5)
```

using only the internal gaps of that block.

### Theorem 2.2 (order-independent iterated gap-ultrafilter formula)

Let `p_j` be an arbitrary free ultrafilter on `N` for every `j in J`.
Take the corresponding ultralimits in any order, keeping every gap outside
`J` fixed.  Then

```text
iterated-lim_(g_j->p_j, j in J) C_f(g)
 =product_(I in I(J)) C_I.                             (2.6)
```

In particular, for `J={1,...,d}`,

```text
iterated-lim C_f(g)=product_(i=0)^d int f_i dmu        (2.7)
```

in every one of the `d!` orders.

#### Proof

An ordinary limit at infinity has the same value along every free
ultrafilter.  Apply Lemma 2.1 to the first selected cut.  It replaces the
block containing that cut by the product of its left and right subblocks.
Every later selected cut lies in exactly one current block and splits that
factor by the same lemma.  After all cuts in `J` have been used, the
factors are precisely `I(J)`.  Since splitting distinct cuts produces the
same final interval partition, the order is irrelevant.  QED.

This is a genuine commutation theorem forced by the linear order.  It is
also exactly too weak.  For a separated diagonal `g(m)`, all unselected
gaps in (2.4) move with `m`.  Choosing the largest gap and passing to a
fixed cut position does not freeze either block observable in (2.2).  At
`r=3`, the assertion that this moving pairing tends to the product is the
threefold-mixing assertion itself.

---

## 3. Grothendieck, WAP compactification, and Arens products

For arbitrary bounded observables, (1.3) makes `C_f` separately a Hilbert
coefficient in each gap variable.  Joint WAP needs the least-order
hypotheses.

On the full root group use the same letter with an absolute argument:

```text
C_f([a_0,...,a_d])=int product_(i=0)^d U^(a_i)f_i dmu. (3.0)
```

Common translation invariance makes this well defined on `G`, and the gap
function of Section 1 is its pullback along `D`.

We first isolate the joining calculation used in the double-limit proof.
It is stronger than Lemma 4.2 because the escaping configuration may have
several fixed-difference blocks.

### Lemma 3.1 (every nonconstant configuration kills a pure-top joining)

Let `eta in P_r`, so every proper marginal of `eta` is product.  Let
`a_i in G` be a sequence such that, after thinning, every root difference
is either eventually constant or tends to infinity in absolute value.  If
`a_i` is not eventually constant in `G`, then

```text
B_(a_i)eta ->Pi.                                       (3.1)
```

#### Proof

Let `P_a` be the partition of the coordinates into the classes having
eventually constant mutual differences.  It has at least two blocks.  Let
`A` be one block and put `B=A^c`; both are nonempty proper coordinate
sets.  Rebase at one coordinate of `A`.  The offsets inside `A` are fixed,
while every exponent belonging to `B` escapes in absolute value from the
chosen `A` exponent.

For a rectangle test, combine the fixed `A`-block factors into one fixed
function on `X^A`.  Since the `B` marginal of `eta` is `mu^B`, conditional
expectation gives a fixed contraction

```text
K_eta:L^2(mu^B)->L^2(mu^A).                            (3.2)
```

The `B`-block test is an elementary tensor

```text
tensor_(b in B) U^(t_(b,i))f_b.                        (3.3)
```

It converges weakly in `L^2(mu^B)` to the tensor of the means.  Indeed,
testing (3.3) against `tensor_b h_b` gives the product over `b` of the
ordinary two-point coefficients

```text
<h_b,U^(t_(b,i))f_b>,                                  (3.4)
```

and every `|t_(b,i)|` tends to infinity.  Apply `K_eta` and pair with the
fixed `A` test.  The product `A` marginal supplies the remaining individual
means.  Rectangle density proves (3.1).  QED.

### Theorem 3.1 (full WAP at a least order)

If `T` is mixing of every order below `r`, then the absolute-configuration
correlation belongs to `WAP(G)`, and its pullback `C_f o D` belongs to
`WAP(S)`.

#### Proof ledger

Grothendieck's criterion tests arbitrary sequences `a_i,b_j in G` for which
both iterated limits of

```text
C_f(a_i+b_j)                                           (3.5)
```

exist.  Passing to subsequences preserves those limits.  There are only
finitely many roots

```text
ell_(uv)(a)=a_v-a_u,                 0<=u<v<r.         (3.6)
```

For each root, first pass until its values on `a_i` are either bounded or
escape in absolute value, and then do the same for `b_j`.  A bounded
integer sequence has a constant subsequence; an escaping sequence has a
fixed sign after one more passage.  Thus every root of each sequence is
eventually constant or tends to `+infinity` or `-infinity`.

Let `P_a,P_b` be the partitions whose blocks consist of coordinates with
eventually constant mutual root difference.  A one-block partition means
that the sequence is eventually one fixed point of `G`.  A discrete
partition means root properness.  Intermediate partitions have between
two and `r-1` blocks.

There is no unrecorded cancellation in an iterated limit.  With `i` fixed,
an escaping root of `b_j` dominates the fixed number
`ell_(uv)(a_i)`; with `j` fixed, an escaping root of `a_i` dominates
`ell_(uv)(b_j)`.  Opposite signs can cancel when `i=j` moves, but that is
the synchronized diagonal and is not part of Grothendieck's two Fubini
orders.

We now compare the two orders.

**Case 1: both partitions are intermediate.**  Fix `i` and let `j` tend
to infinity.  There are `|P_b|<r` separated `b`-blocks.  Mixing of that
order gives

```text
lim_j C_f(a_i+b_j)
 =product_(B in P_b) C_B(a_i|B+beta_B),                (3.7)
```

where `beta_B` records the eventually fixed offsets of `b_j` inside `B`.
Every factor uses fewer than `r` roles.  Sending `i` to infinity and using
the corresponding lower mixing order inside each `B` factors it along the
nonempty intersections `A intersect B`, `A in P_a`.  The final answer is
the product of the fixed correlations indexed by

```text
{A intersect B!=empty:A in P_a, B in P_b},             (3.8)
```

with internal offset equal to the sum of the fixed `a` and `b` offsets.
Reversing `a` and `b` gives the same meet partition (3.8) and the same
summed offsets.  Hence the two iterated limits agree.

**Case 2: `P_b` is discrete.**  Pass further so that the graph joinings
`B_(b_j)Delta` converge to a joining `lambda_b`; this does not change
either assumed iterated scalar limit.  For fixed observables one may first
restrict to the separable invariant probability algebra generated by their
countably many translates, so the relevant joining compactum is metrizable
and a subsequence suffices.  Lower-order mixing gives

```text
lambda_b in P_r.                                       (3.9)
```

For fixed `i`, the inner limit in (3.5) is evaluation on
`B_(a_i)lambda_b`.  If `a_i` is not eventually constant in `G`, Lemma 3.1
makes the outer limit the product of all means.  In the reverse order:

- if `P_a` is discrete, the same argument with the roles interchanged
  gives the product;
- if `P_a` is intermediate, the inner `a`-limit first factors into proper
  `P_a` blocks, and the root-proper `b_j` restriction to every such proper
  block is killed by its lower mixing order, again giving the product.

If `P_a` has one block, `a_i` is eventually fixed and equality of the two
orders is tautological.  This exhausts Case 2.

**Case 3: `P_a` is discrete and `P_b` is intermediate.**  This is the
reverse of Case 2.  In the order with `b` inner, (3.7) consists of proper
block correlations and root-properness of `a_i` kills every non-singleton
block by lower-order mixing.  In the other order, the directional
`a`-cluster lies in `P_r` and Lemma 3.1 kills it under the nonconstant
`b`-configuration.  Both answers are the product.

**Case 4: one partition has one block.**  The corresponding sequence is
eventually fixed in `G`, so the two iterated limits are the same single
limit after a fixed translation.

The four cases include both discrete partitions, all intermediate/discrete
mixtures, and every fixed sequence.  Thus the two limits in (3.5) agree
for arbitrary `a_i,b_j` whenever both exist.  Grothendieck's criterion
gives the absolute correlation in `WAP(G)`.

Finally, pullback along `D:S->G` preserves WAP: the `S`-translation orbit
of `C_f o D` is the image under restriction along `D` of a subset of the
weakly relatively compact `G`-translation orbit.  Hence `C_f o D` belongs
to `WAP(S)`.  QED.

Only for `r=3` does ordinary twofold mixing alone supply every hypothesis
of Theorem 3.1.  The independent-coordinate formula (2.6), by contrast,
uses only twofold mixing for every `r`.

Let

```text
A=l^1(S),                    C_f in A*=l^infinity(S).   (3.10)
```

For weak-star limits `p,q in A**` of point masses, the two Arens
evaluations are

```text
<p square q,C_f>
 =lim_(a->p) lim_(b->q) C_f(a+b),

<p diamond q,C_f>
 =lim_(b->q) lim_(a->p) C_f(a+b).                      (3.11)
```

The convention naming `square` and `diamond` is immaterial; the two
orders are not.  Each Arens product is associative.  Membership of `C_f`
in WAP is equivalent to equality of the two values in (3.11) for all
`p,q`.  It is a statement about the one functional `C_f`, not Arens
regularity of all of `l^1(S)`.

The WAP compactification `S^W` is a compact semitopological semigroup.  Its
multiplication is separately continuous.  Since `S` is abelian, density
and separate continuity make `S^W` commutative.  A WAP flow has a compact
commutative Ellis semigroup of continuous selfmaps, again with separately
continuous composition.

None of these assertions gives joint continuity.  In particular, if `u`
is one free ultrafilter on an index set and `h_m in S`, the following are
different couplings of two copies of its pushforward `p=h_*u`:

```text
independent/Fubini:  (+)_*(p box p),
synchronized:       (+)_*(Delta_*u).                   (3.12)
```

Their images are customarily denoted

```text
p+p                         and             2_*p.      (3.13)
```

The first is (3.11).  The second is the limit of `2h_m` with the common
index retained.  On the universal WAP compactification, the semigroup
endomorphism `h|->2h` has a continuous extension, so `2_*p` is defined
there.  On a particular Ellis factor, it need not be determined by the
image of `p`; two representatives of the same Ellis map can have different
synchronized images.

The elementary matrix

```text
M_(ij)=delta_(ij)                                      (3.14)
```

has both iterated limits zero and synchronized diagonal one.  It is even a
Hilbert Gram matrix.  Thus equality of the Arens products does not identify
the diagonal coupling.

---

## 4. The complete graphical Ellis product

Let `X_gr` be the compact orbit hull of the complete family of graph
joinings, including the finitely many coordinate-permutation and inverse
labels needed to retain every set correlation.  Write `A_g` for the root
action on this hull.  Theorem 3.1 and Stone--Weierstrass imply that `X_gr`
is a WAP flow.  Hence every element of

```text
E=E(X_gr)                                               (4.1)
```

is a continuous map and `E` is compact, commutative, associative, and
semitopological.

Put

```text
P_r={eta: every proper marginal of eta is product}.    (4.2)
```

This is a closed joining stratum containing `Pi`.

### Lemma 4.1 (first directional image)

If `q in E` is a cluster of root-proper configurations, then

```text
q X_gr subset P_r                                      (4.3)
```

componentwise.

#### Proof

Represent `q` by a root-proper net `a_i`.  Let `d_h` be an arbitrary point
of the dense labelled graph orbit.  In each label, the corresponding
component of

```text
q d_h=lim_i A_(a_i)d_h                                 (4.3a)
```

is a cluster of graph joinings at configurations `alpha(a_i+h)`, where
`alpha` is one of the finitely many coordinate-permutation or inverse
labels.  Adding the fixed `h`, permuting coordinates, or negating every
coordinate preserves root properness.  For every proper coordinate set
`I`, its marginal in (4.3a) is therefore `mu^I` by the corresponding
lower-order mixing hypothesis.  Hence `q d_h` belongs componentwise to
`P_r` for every dense graph point.

The use of continuity now occurs only after Theorem 3.1 has proved that
the complete graph hull is WAP: every Ellis element of a WAP flow,
including `q`, is a continuous selfmap.  If `d_(h_k)->x` is a net of dense
graph points, then

```text
q x=lim_k q d_(h_k).                                    (4.3b)
```

The product-proper stratum is closed because every proper marginal map on
the compact joining space is continuous and `{mu^I}` is closed.  Passing
to the limit in (4.3b) proves (4.3).  No order-`r` mixing assertion is used.
QED.

### Lemma 4.2 (second directional image)

If `eta in P_r` and `a_i` is root-proper, then

```text
B_(a_i)eta ->Pi.                                       (4.4)
```

#### Proof

Rebase the zeroth exponent to zero.  The remote marginal of `eta` is
`mu^d`, so conditional expectation defines a contraction

```text
K_eta:L^2(mu^d)->L^2(mu).                              (4.5)
```

A rectangle moment of `B_(a_i)eta` is the pairing of one fixed anchor
function with

```text
K_eta(tensor_(j=1)^d U^((a_i)_j-(a_i)_0)f_j).          (4.6)
```

The elementary tensor in (4.6) converges weakly to the tensor of the means:
test against elementary tensors and use twofold mixing in each coordinate.
The proper anchor marginals give the remaining product factor.  Rectangle
density proves (4.4).  QED.

### Theorem 4.3 (literal directional zero product)

For any two root-proper Ellis clusters `p,q`,

```text
pq=c_Pi                                                (4.7)
```

as maps on the whole graphical hull.  In particular,

```text
p^2=c_Pi.                                              (4.8)
```

Indeed, `q` first maps the hull into `P_r` and `p` then applies Lemma 4.2.
The map `c_Pi` is absorbing.

Associativity and commutativity now give only

```text
p^n=c_Pi,                    n>=2.                     (4.9)
```

They do not give `p=c_Pi`.  A commutative semitopological semigroup may
contain a nonzero square-zero element.  This is not merely an abstract
possibility: the WAP marker tests in Section 6 have exactly this geometry.

For a bad graph row, `pDelta=lambda!=Pi`, while

```text
p^2Delta=Pi.                                           (4.10)
```

The first line is one boundary application.  The second is an independent
two-stage/Fubini application.  No associativity identity turns the first
line into the second.

---

## 5. The half-gap theorem: an exact conditional proof mechanism

The positive order cone permits a canonical synchronized decomposition.
For every integral gap vector `g`, pass according to its coordinatewise
parity and write

```text
g=2h+e,               e in {0,1}^d.                   (5.1)
```

If `min_j g_j->infinity`, then `min_j h_j->infinity`.  The fixed vector
`e` causes no collision and

```text
A_(Dg)=A_(De) A_(2Dh)=A_(De)(A_(Dh))^2                (5.2)
```

at every finite stage.

### Theorem 5.1 (sequential square-continuity would prove the induction)

Assume the lower mixing orders and the following property of the complete
graphical hull:

> Whenever `h_i` is an ordered root-proper gap net and
> `A_(Dh_i)->p` in `E(X_gr)`, the same net satisfies
>
> ```text
> A_(2Dh_i)->p^2.                                      (5.3)
> ```

Then `T` is mixing of order `r`.

#### Proof

If order-`r` mixing failed, normalize a bad sequence as in (0.1) and pass
to one parity vector `e`.  Write `g_m=2h_m+e`.  Compactness of the Ellis
semigroup gives a subnet for which

```text
A_(Dh_m)->p.                                           (5.4)
```

The net is directional, so Theorem 4.3 gives `p^2=c_Pi`.  By (5.3),

```text
A_(2Dh_m)->c_Pi.                                       (5.5)
```

Multiplication by the fixed `A_(De)` is continuous and fixes `c_Pi`.
Equations (5.2)--(5.5) therefore give

```text
A_(Dg_m)Delta ->Pi,                                    (5.6)
```

contradicting the bad row.  QED.

### Corollary 5.2

The order-`r` conclusion follows if Ellis multiplication is jointly
continuous at every pair `(p,p)` with `p` directional.  It is enough that
the squaring map be continuous only along nets of finite graph actions
approaching such a `p`.

This is substantially weaker than asking for a globally topological Ellis
semigroup, but substantially stronger than WAP.  WAP supplies continuity
of `q|->pq` for fixed `p` and of `p|->pq` for fixed `q`.  In (5.3), both
copies move with the same index.

In ultrafilter notation, (5.3) is precisely the desired identification

```text
2_*p=p+p.                                               (5.7)
```

The left side retains the diagonal self-coupling; the right side uses the
product/Fubini coupling.  Grothendieck proves only that the two possible
orders of the right side agree.

There are two other exact sufficient mechanisms.

1. If a bad level set carried a directional idempotent `p`, then
   `p=p^2=c_Pi`, contradicting the bad value.  Hence a theorem localizing
   every separated bad set to a directional IP set would prove the step.
   Arbitrary superlacunary sets need not contain such an IP set.
2. In the inverse-labelled hull, directional clusters satisfy
   `p* p=c_Pi`.  A type-correct `*`-representation into a reduced Hilbert
   operator algebra, taking `c_Pi` to zero and separating `p`, would give
   `Phi(p)*Phi(p)=0` and hence `Phi(p)=0`.  Group inversion is not the
   categorical adjoint of the limiting joining correspondence, so the
   required representation is not currently available.

Ordered gaps therefore reduce the route to a concrete continuity,
idempotence, or reducedness theorem.  They do not provide any of those
properties formally.

---

## 6. Stress tests

### 6.1 Bernoulli shifts

For a two-sided Bernoulli shift and cylinder functions whose coordinate
windows have radius at most `L`, the translated coordinate windows are
disjoint once every gap exceeds `2L`.  Then

```text
C_f(g)=product_i int f_i                               (6.1)
```

exactly.  Approximation of bounded observables by cylinders, with a fixed
Holder error, proves the same limit for arbitrary bounded observables.
Thus Bernoulli shifts are mixing of every order, every ordered directional
graph cluster is `Pi`, and (5.3) is vacuous on a nonproduct boundary.

Bernoulli also illustrates the nonuniformity in Lemma 2.1.  If the block
observables are allowed to depend on the gap, their cylinder windows may
grow with that gap.  Ordinary mixing controls fixed windows, not this
moving family.

### 6.2 A finite cyclic one-`T` odd-parity row

Let `X=Z/8Z` with uniform measure, let `T(u)=u+1`, and define the centered
sign

```text
(f(0),...,f(7))=(-,-,-,+,-,+,+,+).                    (6.2)
```

The vector

```text
(f(u),f(u+2),f(u+4),f(u+6))                            (6.3)
```

runs once through the eight odd-parity sign quadruples.  Hence

```text
C_f(8m+2,8m+2,8m+2)=-1                                (6.4)
```

for every `m`, while all proper coordinate subfamilies in (6.3) are
independent.  All three ordered gaps tend to infinity, so this is an
actual separated one-generator orbit row, not an abstract law.

The independent/synchronized square does not annihilate here:

```text
C_f(4,4,4)=1.                                          (6.5)
```

Indeed the finite Ellis semigroup is a group and its multiplication is
jointly continuous.  There is no contradiction because the cyclic system
is not mixing, so Theorem 4.3 and `p^2=c_Pi` do not hold.  This separates
one-`T` ordered provenance from the lower-mixing input.

Taking the product with a Bernoulli shift makes the ambient system
aperiodic, atomless, and ergodic while preserving the finite cyclic factor
and (6.4).  It remains non-weakly-mixing.

### 6.3 Irrational rotations

Let `T x=x+alpha` on the circle and take characters

```text
f_j(x)=e(k_jx),                 k_j in Z.               (6.6)
```

Direct integration gives zero unless `sum_j k_j=0`.  In the resonant case,

```text
C_f(g)
 =e(alpha sum_(j=1)^d k_j s_j)
 =e(alpha sum_(l=1)^d g_l K_l),
K_l=sum_(j=l)^d k_j.                                   (6.7)
```

Thus the whole ordered-gap correlation is one character of `S`, hence a
global Fourier--Stieltjes/WAP function.  Rigidity can retain a nonzero
separated diagonal.  The relevant compactification is group-like and has
jointly continuous multiplication, but the translated two-step
annihilation (4.7) fails because rotations are not mixing.  Global WAP, or
even global Hilbert representation without the annihilation law, is
insufficient.

### 6.4 Pure parity joinings

For `theta in {-1,+1}`, let

```text
nu_theta(x)=2^(-(r-1)) 1_(product_i x_i=theta)          (6.8)
```

on `{+1,-1}^r`.  Every proper coordinate marginal is product Rademacher,
but

```text
int product_i x_i dnu_theta=theta.                     (6.9)
```

Hence `nu_theta` has exactly the local marginal ledger of a pure
least-order cluster.  As a point of `P_r`, Lemma 4.2 says that a subsequent
root-proper coordinate action in a genuinely mixing base would send it to
product.  Formula (6.8) alone supplies neither such a base nor a graph
orbit closure, and therefore supplies no Ellis map whose square can be
tested.  The cyclic model above realizes the parity law by one `T`, but
loses mixing.  An off-diagonal realization with one mixing `T` and a fixed
nonzero limiting coefficient would be the multiple-mixing counterexample
itself.

### 6.5 A literal ordered-cone WAP diagonal marker

Choose `v in N^d` with every coordinate positive and put

```text
M_k=2^(2^k),
h_k=M_kv,
S_2={2M_kv:k>=1},
F=1_(S_2) on Z^d.                                      (6.10)
```

Every nonzero difference has only finitely many representations as a
difference of points of `S_2`.  Grothendieck's criterion therefore gives

```text
F in WAP(Z^d).                                         (6.11)
```

Superlacunarity gives the exact matrix

```text
F(h_i+h_j)=delta_(ij).                                 (6.12)
```

Both rows in (6.12) lie in the positive gap cone and are root-proper.  If
`p` is a WAP cluster of `h_i`, then

```text
F^(p+p)=0,                  F^(2_*p)=1.                (6.13)
```

This is the shortest obstruction to (5.7).  The stronger symmetric marker
of R-150/R-250 upgrades (6.13) to a compact metrizable WAP hull with a
continuous nonconstant boundary map `P`, literal `P^2=c_0` on the whole
hull, full root symmetry, and a nonzero synchronized dilation.  Passing to
probability measures makes all maps positive affine.  Those marker hulls
deliberately lack the common fixed-`T` graphical spatialization; otherwise
they would be counterexamples.

---

## 7. Topology and quantifier audit

1. **Ordinary versus ultrafilter limits.**  Lemma 2.1 is an ordinary limit
   for one gap with every transverse gap fixed.  Theorem 2.2 merely records
   those ordinary limits in arbitrary free ultrafilters.  It does not take
   a diagonal limit of moving transverse gaps.
2. **Sequences versus nets.**  Grothendieck's criterion is sequential on
   the countable discrete configuration group.  Weak compactness is
   sequential by Eberlein--Smulian.  The Ellis semigroup itself may require
   nets; Theorem 5.1 is stated for nets and therefore has no hidden
   metrizability assumption.
3. **Arens versus diagonal coupling.**  Both Arens products use the product
   of two independently ordered index ultrafilters.  Reversing their order
   does not produce the diagonal ultrafilter.  Equation (6.12) remains a
   counterexample even though both iterated limits exist and agree.
4. **Separate versus joint continuity.**  WAP makes every Ellis element a
   continuous map and makes multiplication separately continuous as a
   function of two Ellis elements.  It does not make `p|->p^2` continuous.
   The finite-stage identity `(A_g)^2=A_(2g)` cannot be passed to the limit
   without exactly that missing continuity.
5. **Associativity.**  The Arens products and Ellis composition are
   associative.  The synchronized diagonal operation is coassociative
   while its common-index coupling is retained.  Forgetting that coupling
   and replacing it by an Arens product is not an associativity law.
6. **Commutativity.**  The WAP compactification of an abelian semigroup is
   commutative.  Commutativity permits nonzero square-zero elements.  It
   does not imply cancellation, reducedness, or continuity of squaring.
7. **One-dimensional ordering.**  Ordering is used legitimately in
   (1.1), the interval factorization (2.3), and the half-gap decomposition
   (5.1).  Time reversal leaves the positive cone only after reversing
   roles and passing to the inverse-labelled system; it does not turn the
   Ellis involution into a Hilbert adjoint.
8. **Fixed observables.**  Every use of mixing in Sections 2 and 4 freezes
   its two test observables before the lag escapes.  The unavailable
   diagonal estimate has both block observables moving and is never
   smuggled into a use of twofold mixing.
9. **Full WAP hypothesis.**  Separate Hilbert-coefficient structure in
   each gap is unconditional.  Full joint WAP at order `r` uses mixing of
   every lower order.  The note never promotes separate WAP to joint WAP.
10. **No counterexample claim.**  The finite cycles and rotations fail
    mixing; the WAP markers fail common-`T` graph origin; the parity joining
    is abstract.  None is a counterexample to multiple mixing for one
    mixing `Z`-automorphism.

---

## 8. Route status

The strongest new ordered-gap statement is Theorem 5.1.  A least-order bad
row canonically produces a directional boundary element whose independent
Ellis square is product but whose synchronized square retains the defect.
Proving sequential continuity of that square from the singular graph
origin would close the induction.

Grothendieck and Arens theory already give every independent Fubini
commutation available from WAP.  The one-gap recursion already gives every
independent coordinate commutation available from the line order.
Associativity and commutativity then stop at the nonzero square-zero
boundary element.  The remaining possible inputs are exactly:

```text
graph-origin continuity of synchronized squaring;
directional idempotent/IP localization retaining the bad level;
or a reduced type-correct *-representation of the directional ideal.    (8.1)
```

Each condition would be a real proof mechanism.  None follows from the
current WAP compactification, Ellis semigroup, lower-order joining, or
positivity facts.  The route is therefore reduced to (8.1), with no
unrestricted order-descent conclusion claimed.
