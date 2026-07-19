# R-444: finite cyclic Monge laws for sparse shapes

## 0. Outcome

Let `B` be a finite alphabet, let

```text
F={n_0,...,n_(r-1)} subset Z                           (0.1)
```

have distinct entries, and let `q` be a rational law on `B^F`.  A cyclic
word `w in B^(Z/NZ)` has empirical shape law

```text
q_(w,F)(a)=N^(-1)|{k:(w_(k+n))_(n in F)=a}|.          (0.2)
```

This is a genuine one-generator Monge model: on the underlying `N`
positions every coordinate is a power of the one cyclic permutation.  The
factor alphabet can hide that determinism, so (0.2) need not itself be a
graph over any one alphabet coordinate.

The exact characterization is finite and linear.  Translate `F` so that
`min F=0`, put `L=max F`, and let `Bal_L(B)` be the polytope of interval
laws `Q on B^{0,...,L}` satisfying

```text
sum_b Q(v,b)=sum_b Q(b,v),       v in B^L.             (0.3)
```

Then:

1. `q` is realized on a finite uniform probability space by a permutation,
   possibly with several cycles, iff it has a rational extension
   `Q in Bal_L(B)`.
2. `q` is realized by one cyclic word iff it has such an extension whose
   positive de-Bruijn edge support is connected.
3. `q` is approximable arbitrarily well by one cyclic word iff it has a
   balanced extension.  If a rational extension has denominator `N` and
   `C` positive support components, repeating it `R` times and joining the
   components gives one word with

   ```text
   TV(q_(w,F),q)<=CL/(RN).                             (0.4)
   ```

For finitely many shapes `F_1,...,F_t`, put them in one interval
`[0,L]`.  The same statements hold with the simultaneous affine
constraints

```text
(pi_(F_j))_*Q=q_j,                 1<=j<=t.            (0.5)
```

Thus simultaneous cyclic approximability is exactly feasibility of one
rational balanced-extension LP.  Equal one-coordinate marginals and all
obvious translated-overlap marginals are necessary, but are not the full
criterion.  Target denominators alone do not determine a word length: an
extension can require a larger denominator, and connectedness is an
additional one-cycle condition.

There is a broad positive result for one shape.  Suppose

```text
0=f_0<...<f_(r-1)=L                                  (0.6)
```

and the target has the form

```text
q(x_0,...,x_(r-1))=b^(-(r-1))
 K(x_(r-1)|x_0,...,x_(r-2)),       b=|B|,             (0.7)
```

where `K` is stochastic in its output and bistochastic between the oldest
input `x_0` and the output after the other inputs are fixed.  Then

```text
Q(x_0,...,x_L)=b^(-L)
 K(x_L|x_(f_0),...,x_(f_(r-2)))                       (0.8)
```

is a balanced interval extension.  Every uniform Latin/quasigroup graph
law, every XOR law, and the usual rational fully proper-marginal noisy
versions satisfy this condition.  If `K` is strictly positive, the support
is the full de-Bruijn graph and one cyclic word realizes `q` exactly.  For
a hard Latin law, (0.8) is the uniform law on a finite invertible recurrence
whose state permutation may have many cycles; one word still approximates
it with error at most `L/R`.

This answers the single-shape question positively for the intended
pairwise-independent Latin/XOR endpoints.  Pairwise independence by itself
is not the characterization for higher arity; the balanced extension is.
For a realized Latin/XOR law, its pair marginals are automatically the
desired product laws because they are projections of the same empirical
law.

Arbitrary simultaneous Latin/XOR targets are false even when their shapes
are internally very separated and all visible overlap marginals agree.
For any `M>=1`, put `v=u^M` and

```text
P=1+v+v^2,             F_P={0,M,2M},
Q=1+v^3+v^4,           F_Q={0,3M,4M}.                 (0.9)
```

Each uniform even-parity triple law is pairwise product, and the two
shapes meet only at the anchor.  Nevertheless

```text
(v+v^2+v^3)P+(1+v)Q=1                                (0.10)
```

over `F_2`.  For every stationary bit law, if the two parity-error
probabilities are `epsilon_P,epsilon_Q`, then

```text
P(X_0=1)<=3epsilon_P+2epsilon_Q.                      (0.11)
```

Consequently no cyclic word, no union of finite cycles, and no stationary
process can be within total variation `epsilon<1/12` of both target laws.
The obstruction is uniform in the separation scale `M`.

For compatible XOR shapes there is an exact ideal criterion.  If `G` is
the gcd of their Laurent parity polynomials, Haar measure on the explicitly
oriented recurrence group `X_G` in (4.3) realizes precisely the character
relations in the ideal `(G)`.
A target shape `F_j` has exactly its one XOR relation iff

```text
(G) intersection {polynomials supported on F_j}
   =span_F2{P_j}.                                      (0.12)
```

A prescribed pair at a nonzero gap `d` is product iff
`1+u^d notin(G)`.  This
completely decides simultaneous hard XOR and specified pair-product laws
on a finite permutation; the balanced-extension theorem then decides
whether one cycle is exact or only approximating.

There is also a nonlinear quantitative obstruction.  A hard Latin rule at
span `L` induces a permutation `Phi` of the `b^L` length-`L` states.  If
`Phi^D=Id`, a stationary word whose Latin-rule error is `epsilon` satisfies

```text
P(X_D!=X_0)<=D epsilon.                               (0.13)
```

If its lag-`D` pair law is `delta`-close to the uniform product, then

```text
D epsilon+delta>=1-1/b.                              (0.14)
```

For XOR, a polynomial certificate `1+u^D=A(u)P(u)` sharpens `D` in
(0.14) to the monomial count `|A|_0`.

These finite facts do not solve an infinite mixing problem.  A one-cycle
system is periodic and fails mixing at its return multiples.  In a moving
separated row, the recurrence span, state order `D`, connector length,
extension denominator, and Bezout weight can all diverge.  Qualitative
mixing supplies no rate making `D epsilon` or `|A|_0 epsilon` tend to zero.
Finite cyclic models therefore test proposed graph-origin identities and
give quantified incompatibility certificates; they are neither finite
factors of one final mixing automorphism nor counterexamples to multiple
mixing.

Status: exact one-shape and finite-family Monge characterizations,
constructive Latin/XOR extensions, denominator/overlap audits, and two
quantified incompatibility lemmas are proved.  The static tensor-code tables
of R-104/R-394 are not reproduced; their missing balanced stationary
extension is isolated here.  No target solution is claimed.

---

## 1. Cyclic words, interval flows, and Monge origin

Let `w:Z/NZ->B` and let `R(k)=k+1`.  With uniform measure on `Z/NZ`,

```text
k |->(w(R^(n_0)k),...,w(R^(n_(r-1))k))               (1.1)
```

is a deterministic multi-graph over the position space.  Its pushforward
is (0.2).  This is the finite cyclic version of common one-`T` origin.
Repeated alphabet symbols mean that one cannot recover `k` from `w_k`, so
the observed joining need not be Monge over an observed coordinate.

Throughout, a "finite probability-preserving permutation" means a
permutation of a finite set equipped with uniform measure.  Allowing a
rational invariant measure gives the same class after duplicating whole
cycles, but this convention keeps every denominator equal to an actual
point count.

Common translation of all lags leaves (0.2) unchanged.  We therefore
assume

```text
0=min F,                 L=max F.                     (1.2)
```

The empirical interval law is

```text
Q_w(a_0,...,a_L)
 =N^(-1)|{k:(w_k,...,w_(k+L))=(a_0,...,a_L)}|.        (1.3)
```

Its prefix and suffix marginals agree:

```text
Q_w^-(a_0,...,a_(L-1))
 =Q_w^+(a_0,...,a_(L-1)).                             (1.4)
```

Indeed the suffix block at `k` is the prefix block at `k+1`.  The sparse
law is the coordinate projection

```text
q_(w,F)=(pi_F)_*Q_w.                                  (1.5)
```

Every atom of both laws has denominator dividing `N`.

Define the rational balanced polytope

```text
Bal_L(B)={Q>=0:sum Q=1, Q^-=Q^+}.                     (1.6)
```

An interval word `e=(a_0,...,a_L)` is a directed edge from its prefix
`(a_0,...,a_(L-1))` to its suffix `(a_1,...,a_L)`.  A rational `Q` gives
integer edge multiplicities after clearing denominators; (1.4) is exactly
equality of indegree and outdegree at every context.

Here and below, connected support means weak connectivity after deleting
zero-degree contexts.  For a balanced finite digraph this is equivalent to
all positive edges lying in one strongly connected Euler component.

### Theorem 1.1 (one sparse shape)

Let `q in Prob(B^F)` be rational.

1. It is the exact empirical `F`-law of an observable on a finite uniform
   permutation iff there is a rational `Q in Bal_L(B)` with
   `(pi_F)_*Q=q`.
2. It is the exact empirical law of one cyclic word iff such a `Q` can be
   chosen with connected positive de-Bruijn support after isolated
   zero-degree contexts are deleted.
3. It is a limit of empirical laws of one cyclic word iff it belongs to
   `pi_F(Bal_L(B))`.

#### Proof

Necessity follows from (1.3)--(1.5), applied on each cycle of a finite
permutation.  Conversely, clear the denominator of `Q`.  The resulting
balanced directed multigraph decomposes into Euler circuits.  Reading its
edge labels around the circuits gives a finite permutation name with
interval law `Q`.  If the positive support is connected, the circuits
splice into one Euler circuit and give one word.

For the closure assertion, every cyclic interval law lies in the compact
polytope `Bal_L(B)`, so a convergent sequence has a balanced limit with the
required projection.  Conversely, rational points are dense in every
nonempty rational face of `Bal_L(B)`.  Approximate a real extension by a
rational one in the same projection tolerance, then join its finitely many
Euler components by the connector construction in Theorem 1.2 below.  QED.

For rational `q`, a real solution of the affine balanced-extension system
implies a rational solution: a nonempty polyhedron defined over the
rationals has a rational point.  Thus feasibility is an exact rational LP,
not an asymptotic moment condition.

### Theorem 1.2 (quantified one-cycle connection)

Let `Q in Bal_L(B)` have denominator `N` and let its positive support have
`C` components.  For every `R>=1` there is one cyclic word of length

```text
N_R=RN+J,                 0<=J<=CL,                   (1.7)
```

whose interval law `Q_R` satisfies

```text
TV(Q_R,Q)<=CL/(RN).                                   (1.8)
```

Every sparse marginal has no larger error.

#### Proof

Repeat every Euler component `R` times.  In the full de-Bruijn graph, any
context can be changed into any other by appending the `L` letters of the
target context.  Join successive component circuits, including the last
to the first, with at most `L` new edges each.  The resulting closed walk
has a connected balanced edge multigraph and hence one Euler circuit.

The old edges have total mass `RN`; the connectors have mass `J`.  Direct
comparison gives

```text
TV(Q_R,Q)<=J/(RN+J)<=CL/(RN).                         (1.9)
```

Total variation contracts under coordinate projection.  QED.

This is the R-398 Euler estimate applied to the entire sparse-law fiber.
The new point here is the iff characterization before the estimate and its
simultaneous-shape use below.

## 2. One-shape Latin and XOR extension

Write `b=|B|` and normalize a shape as in (0.6).  Let

```text
K(y|x_0,...,x_(r-2))                                  (2.1)
```

be a rational kernel satisfying

```text
sum_y K(y|x_0,...,x_(r-2))=1,                         (2.2)

sum_(x_0) K(y|x_0,x_1,...,x_(r-2))=1.                (2.3)
```

Equation (2.3) is bistochasticity between the oldest state symbol and the
new output, with the remaining selected inputs fixed.

### Proposition 2.1 (uniform-state Markov extension)

The law (0.8) belongs to `Bal_L(B)` and its `F`-marginal is (0.7).

#### Proof

For every prefix state `(x_0,...,x_(L-1))`, summing (0.8) over `x_L`
uses (2.2) and gives `b^(-L)`.  For every suffix state
`(x_1,...,x_L)`, summing over `x_0` uses (2.3) and gives the same value.
Thus the prefix and suffix state laws are both uniform on `B^L`.

To take the `F`-marginal, sum over the `L+1-r` unselected coordinates.
The factor `b^(L+1-r)` turns `b^(-L)K` into `b^(-(r-1))K`, which is
(0.7).  QED.

If the target law has uniform product marginals after deleting either its
last coordinate or its first coordinate, its conditional kernel satisfies
(2.2)--(2.3).  In particular this holds when every proper marginal is
uniform product.  It is stronger than pairwise independence when `r>=4`.

### Corollary 2.2 (Latin/quasigroup and soft laws)

Suppose `y=phi(x_0,...,x_(r-2))` is an `(r-1)`-ary quasigroup law: fixing
all variables but any one makes the remaining input/output correspondence
a permutation of `B`.  Then

```text
K(y|x)=1_(y=phi(x))                                    (2.4)
```

satisfies Proposition 2.1, and the `F`-marginal is the uniform Latin graph
law.  Its every proper coordinate marginal is product uniform.  Binary XOR
is the special case `phi=sum mod 2`.

More generally, every rational convex noise mixture whose conditional
kernel remains bistochastic has the same balanced extension.  If `K>0`
on every input/output tuple, (0.8) has the full connected de-Bruijn support.
If `dK` clears the denominators of `K`, one may take

```text
N=b^L dK                                                (2.5)
```

and obtain one exact cyclic word of length `N`.

For hard `K`, the state update

```text
Phi(x_0,...,x_(L-1))
 =(x_1,...,x_(L-1),phi(x_(f_0),...,x_(f_(r-2))))      (2.6)
```

is a permutation.  Solving the Latin equation for `x_0` gives its inverse.
The interval extension is uniform on the `b^L` directed edges of this
permutation.  It is exactly realized by the disjoint union of the cycles
of `Phi`.  It is realized by one cycle exactly when a single `Phi`-orbit
has the required shape histogram; the uniform-state extension itself is
connected iff `Phi` is transitive.  In all cases Theorem 1.2 gives a
one-word approximation with

```text
TV(q_(w,F),q)<=CL/(Rb^L)<=L/R.                        (2.7)
```

Thus hard determinism causes a one-cycle connectivity issue, not a
single-shape stationary-extension obstruction.

## 3. Finitely many shapes and translated overlaps

Let `F_1,...,F_t subset Z` be finite.  Translate each by its minimum,
relabel the corresponding target coordinates by the same translation, and
put

```text
L=max_j max F_j.                                      (3.1)
```

Let `pi_j:B^{0,...,L}->B^{F_j}` be coordinate restriction.
This independent normalization is legitimate because shifting every lag of
one shape only reindexes the anchor in its empirical average; it does not
change that shape law.

### Theorem 3.1 (simultaneous finite-family characterization)

For rational target laws `q_j`, the following are equivalent:

1. one finite uniform probability-preserving permutation with one
   observable has all empirical shape laws `q_j`;
2. there is a rational `Q in Bal_L(B)` satisfying
   `(pi_j)_*Q=q_j` for every `j`.

There is one cyclic permutation realizing all targets exactly iff the
fiber in item 2 contains a point with connected positive support.
There are one-cycle words approximating every `q_j` arbitrarily well iff
the real balanced fiber is nonempty.

If a rational feasible `Q` has denominator `N` and `C` components, one word
simultaneously has

```text
max_j TV((pi_j)_*Q_R,q_j)<=CL/(RN).                   (3.2)
```

#### Proof

Every empirical interval law of a common permutation is balanced and has
all the required marginals.  Conversely, apply the Euler decomposition to
one feasible top interval law and project the same names to every shape.
Connectedness and (3.2) follow from Theorem 1.2.  Compactness of
`Bal_L(B)` proves necessity for approximate realization, and rational
density proves sufficiency.  QED.

The statement keeps all denominators honest.  If the target atom
denominators divide `D`, a feasible extension need not have denominator
`D`; the auxiliary interval atoms solve a separate rational LP.  Once an
extension denominator `N` is known, the word-length and error estimate are
explicit.

### 3.1 Overlap ledger

Stationarity gives immediate necessary identities.  If

```text
E subset F_j,       E+t subset F_k,                  (3.3)
```

then the `E` marginal of `q_j` must equal, after relabeling, the `E+t`
marginal of `q_k`.  The same applies to two subsets of one shape.  All
one-coordinate marginals must therefore agree.  Pairwise-product targets
with one common alphabet marginal pass these tests automatically.

These overlap identities are only projections of the balance equations.
They need not be sufficient: translating every shape through the whole
cycle creates closed chains of overlaps not visible in one displayed
pair.  The balanced interval fiber is the exact completion test.  The
next section gives a separated XOR example in which every literal overlap
is harmless but the closed stationary chain is inconsistent.

## 4. Exact simultaneous XOR criterion

Let `B=F_2`.  Associate to a shape `F_j` the Laurent polynomial

```text
P_j(u)=sum_(n in F_j)u^n.                             (4.1)
```

The hard XOR target is Haar-uniform on
`{x in F_2^{F_j}:sum_n x_n=0}`.

Put

```text
G=gcd(P_1,...,P_t)                                    (4.2)
```

up to a Laurent monomial.  Since `F_2[u,u^(-1)]` is a PID, the stationary
linear subshift satisfying all hard relations is, writing
`G(u)=sum_l g_lu^l`,

```text
X_G={x in F_2^Z:sum_l g_l x_(k+l)=0 for every k}.     (4.3)
```

If `G=1`, it consists only of the zero name.  If `G` is a nonunit with
nonzero extreme coefficients, (4.3) is a finite group of bi-infinite
recurrence names and the shift permutes it.

For a finite set `E`, write

```text
V_E={sum_(n in E)c_nu^n:c_n in F_2}.                  (4.4)
```

The character indexed by `H=sum_n h_nu^n` is
`chi_H(x)=(-1)^(sum_n h_nx_n)`.  Equivalently, if `S` is mentioned then
`(Sx)_k=x_(k+1)`.  These conventions fix the polynomial orientation.

### Theorem 4.1 (ideal/marginal criterion)

Under Haar measure on `X_G`, the character indexed by a finite polynomial
`H` has expectation one iff `H in(G)`, and otherwise expectation zero.
Consequently:

1. the `F_j` marginal is exactly its hard XOR target iff

   ```text
   (G) intersection V_(F_j)=span{P_j};               (4.5)
   ```

2. for `d!=0`, the pair at positions `{0,d}` is product fair iff

   ```text
   1+u^d notin(G).                                    (4.6)
   ```

Thus (4.5)--(4.6) exactly characterize the existence of a finite stationary
permutation carrying the simultaneous hard XOR laws and any finite list of
pair-product requirements.

#### Proof

By the explicit convention (4.3), `X_G` is the annihilator of the subgroup
of finite characters indexed by all Laurent multiples of `G`.  Pontryagin
duality therefore gives `X_G^perp=(G)` with no reciprocal-polynomial
ambiguity.  Haar orthogonality gives the character assertion.
A finite marginal is Haar on the subspace annihilated by all relations in
`(G) intersection V_E`.  On `F_j`, the target has exactly the zero relation
and the one parity relation `P_j`, proving (4.5).  A fair binary pair has no
nonzero relation.  A proper nonunit ideal contains no monomial, so its only
possible nontrivial relation supported on `{0,d}` is `1+u^d`; if `G=1`,
(4.6) fails automatically.  This proves (4.6).  QED.

For one shape, `G=P`.  The extreme coefficients show that Laurent span is
additive under multiplication.  Thus a multiple of `P` supported inside
the normalized interval from `min F` to `max F` has a monomial multiplier;
the two extreme sites then force that monomial to be one.  Hence
`(P) intersection V_F=span{P}`, recovering the positive single-shape XOR
result of Section 2.

Haar measure on `X_G` is generally a union of shift cycles.  Apply Theorem
3.1 to its rational interval law to decide exact one-cycle realization and
to approximate all certified marginals by one cycle otherwise.

### Proposition 4.2 (two separated XOR shapes with a uniform gap)

For `M>=1`, take the two shapes in (0.9).  If a stationary bit process has
parity residuals

```text
R^P_k=X_k+X_(k+M)+X_(k+2M),
R^Q_k=X_k+X_(k+3M)+X_(k+4M),                          (4.7)
```

then

```text
P(X_0=1)<=3P(R^P_0=1)+2P(R^Q_0=1).                  (4.8)
```

If both displayed triple laws are within `epsilon` of their pairwise-
independent hard XOR targets, then

```text
epsilon>=1/12.                                       (4.9)
```

#### Proof

With `v=u^M`, direct multiplication gives (0.10).  Apply it to the
stationary name.  It expresses `X_0` as the xor of three translates of
`R^P` and two translates of `R^Q`.  If that xor is one, at least one term
is one; stationarity and the union bound give (4.8).

Total variation controls the two parity events, so each residual
probability is at most `epsilon`.  It also contracts to the common
one-coordinate marginal, giving `P(X_0=1)>=1/2-epsilon`.  Hence

```text
1/2-epsilon<=5epsilon,                                (4.10)
```

which is (4.9).  QED.

Both triples have minimum internal separation `M`, and their only common
site is zero.  Every pair marginal in either target is fair product.
Thus neither increasing separation nor consistency of every visible
overlap makes arbitrary Latin/XOR specifications simultaneously cyclic.
This is a concrete balanced-fiber infeasibility certificate, not a static
tensor-code table.

## 5. Quantified recurrence versus pair product

The preceding Bezout argument has a general nonlinear counterpart.

Let a hard Latin rule on a shape of span `L>=1` have state permutation
`Phi` from (2.6).  Let `D` be any positive integer with

```text
Phi^D=Id on B^L.                                      (5.1)
```

Such a `D` exists because the state space is finite.

### Proposition 5.1 (Latin return certificate)

Let `(X_k)_(k in Z)` be any stationary `B`-valued process, and suppose the
probability that its shape at anchor zero violates the Latin rule is
`epsilon`.  Then

```text
P(X_D!=X_0)<=D epsilon.                               (5.2)
```

If its lag-`D` pair law has total variation distance at most `delta` from
the uniform product on `B^2`, then

```text
D epsilon+delta>=1-1/b.                              (5.3)
```

#### Proof

If the recurrence succeeds at anchors `0,1,...,D-1`, the successive
length-`L` states follow `Phi` for `D` steps.  Equation (5.1) returns the
state to itself, so in particular `X_D=X_0`.  By stationarity, the union
bound for a failed recurrence in those `D` steps is `D epsilon`, proving
(5.2).

Under the uniform product pair, the event `x!=y` has probability
`1-1/b`.  Total variation changes this event probability by at most
`delta`; combine the resulting lower bound with (5.2).  QED.

For binary XOR, if

```text
1+u^D=A(u)P(u),                                       (5.4)
```

then the same union-bound proof uses only the `|A|_0` translated parity
residuals:

```text
P(X_D!=X_0)<=|A|_0 epsilon,
|A|_0 epsilon+delta>=1/2.                             (5.5)
```

Every binary recurrence polynomial with nonzero extreme coefficients
divides some binomial `1+u^D`, because its companion map is an invertible
linear permutation of a finite state space.  The certificate length and
`D` can, however, grow rapidly with the span.

Proposition 5.1 answers the “simultaneously with pairwise product laws”
question in its strongest interpretation.  A finite list of pair gaps can
avoid the forced return and may be feasible by Theorem 3.1.  Product laws
at **all** sufficiently remote gaps are incompatible with a fixed hard
recurrence unless the recurrence error is large enough.  Along a moving
shape the useful condition would be

```text
D_m epsilon_m->0
or, in the XOR case, |A_m|_0 epsilon_m->0.            (5.6)
```

Qualitative mixing gives `delta_(D_m)->0` when `D_m->infinity`, but gives no
bound of the form (5.6) on a hypothetical higher-order defect error.

## 6. Relation to the static grids and to a mixing automorphism

R-104 constructs projectively consistent tensor-code arrays with every
finite line, slab, and stochastic interchange law.  R-394 strengthens the
static ledger to all rational atom/moment tables and the licensed face-
channel reductions.  Neither construction supplies a balanced interval
extension for the overlapping one-dimensional translates of its marked
shapes.  Theorem 3.1 is exactly that additional finite stationarity test;
Proposition 4.2 shows that separately valid pairwise-independent line laws
can fail it uniformly.

The distinction between finite models is also essential.

1. A rational balanced law first gives a permutation which may have many
   cycles.  One cyclic permutation additionally requires connected support;
   connectors buy approximation, not exact preservation of hard laws.
2. One cyclic permutation on `N` positions is periodic.  Whatever product
   laws it has at a prescribed finite list of gaps, at every multiple of
   `N` the pair is diagonal.  It is mixing only in the trivial one-point
   case.
3. Letting `N,L,D`, or the extension denominator grow with a marked row
   produces a sequence of finite models, not invariant factors of one
   fixed transformation.  Weak or tower approximation does not supply
   compatible factor maps between stages.
4. In an actual mixing `Z`-system, a fixed exact Latin recurrence would be
   a nontrivial finite factor and is impossible.  A moving approximate
   recurrence is excluded by Propositions 4.2 or 5.1 only when its error is
   small relative to the growing certificate.

Thus finite cyclic Monge realizability is a sharp filter for proposed
finite graph-origin constraints.  It proves that one shape presents no
Latin/XOR obstruction, that arbitrary finite collections can present a
stationary overlap obstruction, and that the quantitative certificate
load is precisely why these finite facts do not settle the rate-free
infinite problem.

## 7. Audit and status

1. All signed shapes are translated by their minimum; empirical laws are
   unchanged by this common shift.
2. Every exact cyclic atom has denominator dividing the cycle length.
   Target denominators and balanced-extension denominators are kept
   distinct.
3. Balance is imposed on the whole interval `[0,L]`, not only on displayed
   shape overlaps.
4. Connectedness is required only for one cycle.  A disconnected balanced
   law is still an exact finite permutation law.
5. Connector edges are counted before projection, so (1.8) controls every
   prescribed shape and pair marginal simultaneously.
6. The uniform Latin construction proves stationarity by both prefix and
   suffix state counts; it does not infer it from pairwise independence.
7. Hard Latin updates are invertible because the oldest input can be solved
   from the new output and the retained inputs.
8. The XOR ideal criterion records extra relations on each target shape,
   not merely divisibility of its displayed parity polynomial.
9. The separated incompatibility (4.9) applies to every stationary process,
   hence a fortiori to one cyclic word; no mixing hypothesis is used.
10. A finite cycle is used only as a finite-origin test.  It is never
    presented as a mixing system or as a coherent approximation to one.

**Final status.**  The rational cyclic-word problem is completely reduced
to a connected balanced-extension LP, with an explicit Latin/XOR compiler
for one shape and exact ideal certificates for simultaneous XOR shapes.
The quantified failures identify when overlapping finite graph constraints
are genuinely incompatible and when their certificate size merely escapes
with the moving row.  No unrestricted multiple-mixing conclusion is made.
