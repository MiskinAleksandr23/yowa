# Attempted reduction of a least failed order to order three

This round asks for a fixed auxiliary probability space, a fixed mixing
`Z`-automorphism, and three fixed observables whose genuinely separated
three-point correlation contains a bad `r`-point correlation.  Systems,
measures, or observables depending on the tuple index `m` do not qualify.

Assume `r>=4` is the least failed order.  After translating all times, take

```
n_0^(m)=0,
min_(i<j)|n_i^(m)-n_j^(m)| -> infinity,                 (1)
```

and fixed bounded centered `f_0,...,f_(r-1)` such that

```
I_m=int product_(i=0)^(r-1) T^{n_i^(m)}f_i dmu
```

does not tend to zero.  All orders below `r` hold by minimality.

## 1. The exact moving-anchor construction

Put

```
Y=X^(r-2),       S=T^(times(r-2)),       nu=mu^(r-2),   (2)
a_m=n_1^(m),     b_m=n_2^(m).
```

For `i>=3`, let `d_(i,m)=n_i^(m)-n_2^(m)` and define the invariant graph
joining

```
nu_m=Law_mu(x,T^{d_(3,m)}x,...,T^{d_(r-1,m)}x) on Y.    (3)
```

Define three fixed functions on `Y` by

```
F(y)=f_0(y_0),
G(y)=f_1(y_0),
H(y)=f_2(y_0) product_(i=3)^(r-1) f_i(y_(i-2)).          (4)
```

Then the desired `r`-correlation has the exact three-time representation

```
I_m=int_Y F(y) G(S^{a_m}y) H(S^{b_m}y) dnu_m(y).         (5)
```

The anchor times in (3) are pairwise separated.  Since `r-2<r`, lower-order
mixing gives

```
nu_m -> nu weakly.                                       (6)
```

Also, `(Y,nu,S)` is mixing whenever `T` is mixing: first prove this for
rectangles by multiplying the coordinate two-point limits, then approximate
arbitrary measurable sets.  The three times in (5) are genuinely separated
because `0,n_1^(m),n_2^(m)` are.

The sole missing step in this tempting reduction is

```
int F G o S^{a_m} H o S^{b_m} d(nu_m-nu) -> 0.           (7)
```

Weak convergence (6) tests one fixed function.  The function in (7) moves
with `m`, and (6) gives no uniformity over this orbit family.

If (7) held, and `S` were known to be threefold mixing, (5) would tend to the
product.  Thus (7) is precisely the theorem-strength induction step, not a
technical consequence of the lower-order marginal convergence.

## 2. A concrete graph detector for the moving-measure defect

The failure of (7) occurs even for a Bernoulli transformation, independently
of the multiple-mixing problem.  Let `T` be a two-sided Bernoulli shift, let
`f` be a centered sign depending on coordinate zero, and on `X^2` put

```
S=T x T,
nu_m=Law_mu(x,T^{d_m}x),       |d_m|->infinity.           (8)
```

Then `nu_m->mu^2` by mixing.  For the two fixed functions

```
G(x,y)=f(x),       H(x,y)=f(y),                           (9)
```

one has

```
int G(S^{d_m}(x,y))H(x,y)dnu_m = int f(T^{d_m}x)^2dmu=1,
int G o S^{d_m} H dmu^2=0.                              (10)
```

Thus invariant graph measures may converge weakly to product while a fixed
pair of observables at a moving time detects the graph with maximal error.
In a nonatomic system the graph measure and product measure are mutually
singular, so total-variation convergence cannot replace (6).

Every `(Y,nu_m,S)` in (3) is isomorphic to `(X,mu,T)` and hence mixing, but
the system changes with `m`.  Mixing or threefold mixing gives a threshold
for each fixed system and fixed observables; it gives no diagonal threshold
uniform over the sequence `(nu_m)`.  Taking an ultralimit merely stores a
nonstandard mixing threshold and does not produce an ordinary fixed mixing
`Z`-system with standard integer time sequences.

## 3. Finite and countable Cartesian powers cannot hide the defect

### Lemma 3.1

If `T` is mixing of order three, every finite or countable Cartesian power of
`T` with product measure is mixing of order three.  The analogous statement
holds for twofold mixing, and factors inherit the corresponding order.

**Proof.** For rectangular cylinder functions the correlation factors over
the finitely many active coordinates and each factor has the required limit.
Finite linear combinations and uniform `L^1` approximation give all cylinder
events.  In a countable product, approximate each fixed event by one using
finitely many coordinates; the symmetric-difference error is unchanged by
all time translates.  A factor statement follows by pulling its events back.
QED.

Consequently, if one assumes threefold mixing of `T` in an attempted
induction, no product power or factor of a product power can contain the bad
fixed three-correlation sought here.  Formula (5) evades Lemma 3.1 only by
using the moving graph measure `nu_m`.

A countable-product diagonalization does not repair this.  One may place the
`m`-th anchored system in the `m`-th coordinate, but any three fixed bounded
observables on the product are approximable by finite-coordinate cylinders.
If every fixed coordinate system is threefold mixing, the cylinder
correlation factors, and the tail coordinate selected at stage `m` has
vanishing influence in the approximation.  Encoding it with disjoint marker
sets has the same problem: their probabilities tend to zero, so bounded
correlation signals localized there tend to zero.

A disjoint union with positive weights is worse: its component sets are
invariant, so the auxiliary transformation is not even ergodic unless one
component has full measure.

## 4. Grouping a limiting joining gives only an arbitrary PI joining

Let `lambda` be the nonproduct limiting `r`-joining, all of whose proper
marginals are product.  Partition its coordinates into three nonempty sets
`I_0,I_1,I_2`.  It is then a nonproduct joining of the three product systems

```
(X^I_j,mu^I_j,T^I_j),       j=0,1,2,                    (11)
```

and every two of these three block marginals are product because their union
omits the third nonempty block.

The systems in (11) can be padded with independent dummy coordinates to a
common system

```
S=T^r on (X^r,mu^r).                                    (12)
```

This constructs a nonproduct pairwise-independent threefold self-joining of
the fixed mixing system `S`: sample the active coordinates with law `lambda`
and all padding coordinates independently.  It is an exact joining-level
reduction.

It is not an off-diagonal reduction.  Threefold mixing controls cluster
points of

```
Law(y,S^{a_m}y,S^{b_m}y),       y~mu^r,                  (13)
```

not all pairwise-independent invariant self-joinings.  Claiming that the
padded joining from (11) is of the form (13) is a PID assumption.  Deterministic
and noisy XOR joinings provide explicit nonproduct pairwise-independent
self-joinings of Bernoulli product systems, even though those systems are
mixing of all orders.

At the finite off-diagonal stages, trying to realize (11) as (13) forces the
base point `y` to contain orbit anchors

```
T^{n_i^(m)-tau_(group(i),m)}x.                           (14)
```

Their law is a moving graph joining such as `nu_m`, not product measure.
Replacing it by product measure is exactly (7).  Thus grouping coordinates
and padding do not remove the provenance defect; they only conceal it.

## 5. The cluster joining itself is not a verified mixing auxiliary system

One might use `(X^r,lambda,T^r)` as the fixed auxiliary system.  Proper
product marginals do not imply that its diagonal action is mixing, or even
weakly mixing.  For an explicit test, let the coordinate system be a Haar
Bernoulli group shift, take independent Haar `A,B`, and let `N` be an
ergodic nonmixing stationary group-valued process (for example a coding of an
irrational rotation).  The joining

```
Law(A,B,A+B+N)                                           (15)
```

has all pair marginals product and is ergodic, but its diagonal joining
system recovers `N` and therefore is not mixing.

This model is not claimed to be an off-diagonal cluster of the Bernoulli
shift.  It proves that invariance, ergodicity, and all proper product
marginals do not verify the required twofold mixing of the proposed
auxiliary system.  Weak limits of mixing graph systems may lose mixing
because their mixing thresholds are not uniform.

Taking a product with a Bernoulli system does not help: the nonmixing joining
system remains a factor of the product.  Likewise, a skew-product extension
of a mixing base is not automatically mixing (the direct product with an
irrational rotation is the simplest counterexample).  Any marker, cocycle,
or induced construction must prove auxiliary twofold mixing and must show
that its fixed observables retain a nonvanishing amount of (1); neither fact
follows from base mixing.

## 6. Why iid blocks and stationary markers do not automatically work

An iid process of `lambda`-distributed blocks is Bernoulli and mixing, but
observables at separated times see independent blocks.  To recover the
dependence in one `lambda` block, a transformation would have to send three
fixed observable roles into three different coordinates of the same block
at infinitely many separated time pairs.  A permutation that only moves
whole iid blocks cannot do this.  A permutation that splits and recombines
dependent blocks need not preserve the iid-block measure.

Constructing a stationary mixing measure invariant under such repeated
recombination is already the construction of a one-dimensional mixing
process with a persistent bad three-correlation.  Pairwise-independent
secret-sharing blocks alone do not supply the required Kolmogorov
consistency or invariance.

Similarly, a stationary countable marker has probabilities `p_m` for
disjoint scale labels.  A bounded signal visible only in label `m` is at most
`O(p_m)` and hence vanishes.  Overlapping/nested markers avoid this elementary
bound only by requiring a new coherent skew action; base mixing gives no
mixing criterion or correlation identity for that action.

## 7. Induced and time-change constructions

An induced or skew-product time `k` corresponds in the base to a sum of
state-dependent return times/cocycle increments.  There is no identity
turning the arbitrary deterministic tuple

```
(n_0^(m),...,n_(r-1)^(m))
```

into three fixed-observable induced times without storing the same moving
anchors (14).  Moreover, mixing of the base does not by itself verify mixing
of a general induced/skew auxiliary transformation.  Therefore an induced
route must provide both an exact tuple-encoding formula and a separate proof
of twofold mixing; neither can be replaced by orbit equivalence or a return
time heuristic.

## 8. Literature implication audit

The joining property `S_3` (every pairwise-independent invariant triple
self-joining is product) is strictly stronger than threefold mixing, which
tests only off-diagonal cluster joinings.  King's theorem that `S_3` together
with `S_4` implies PID therefore does not give a reduction from threefold
mixing to all orders.  The distinction is summarized in Ryzhikov's review,
*Multiple mixing, 75 years of Rokhlin's problem*, Section 3:
<https://arxiv.org/abs/2411.07234>.

Thus no verified general theorem found in this audit removes (7).  Known
inductions use additional joining, rank, spectral, homoclinic, or geometric
structure.

## 9. Exact status of the order-reduction route

The strongest valid reduction is the moving-measure identity (5): a bad
order-`r` correlation is a bad separated three-correlation of three fixed
functions for a sequence of invariant systems `(Y,nu_m,S)`, and
`nu_m->mu^(r-2)` weakly.  It does **not** give one fixed auxiliary system.

The first unresolved assertion is the moving-test replacement (7), or an
alternative construction that simultaneously satisfies all of:

1. one fixed standard probability measure;
2. one fixed invertible twofold-mixing `Z`-automorphism;
3. three fixed bounded observables;
4. pairwise-separated auxiliary times;
5. a nonvanishing correlation inherited from (1).

For product/factor constructions (7) is equivalent to the missing induction
step.  For joining, extension, marker, or induced constructions, either
off-diagonal provenance or auxiliary mixing remains unproved.  The graph
detector (8)--(10) rules out treating weak convergence of the moving anchors
as sufficient.

This route can be reopened only with a genuinely uniform theorem for the
specific anchor test family, proved from the stated hypotheses, or with a
new fixed mixing multiplexing construction whose invariance and correlation
identity are both verified.  Allowing `nu_m`, `S_m`, or the observables to
depend on `m` is not a reduction to order three.

