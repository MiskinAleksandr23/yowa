# R-401 — compactness and Baire topology of stationary laws: pair tails versus escaping top defects

## 0. Outcome

Let `A` be a finite alphabet and let

```text
M_sigma(A^Z)
```

be the compact metrizable space of shift-invariant Borel probability laws
with the weak topology.  The compactness route has an exact formulation,
but finite Markov/tower realization does not establish its finite
intersection hypothesis.

The principal results are these.

1.  For a finite block algebra of complexity `k`, the uniform pair-tail
    modulus

    ```text
    alpha_(k,N)(nu)
      =sup_(gap >=N) sup_(C,D in the two k-block algebras)
        |nu(C intersect sigma^(-gap)D)-nu(C)nu(D)|     (0.1)
    ```

    is lower semicontinuous.  Thus
    `{alpha_(k,N)<=epsilon}` is closed.  Measure-theoretic twofold mixing
    of the shift is exactly

    ```text
    intersection_(k,q) union_N {alpha_(k,N)<=1/q},   (0.2)
    ```

    an `F_(sigma delta)` condition.  A fixed higher-correlation defect at
    a fixed marked row is continuous, so a lower bound on its absolute
    value is closed.  Failure along infinitely many prescribed rows is
    again an explicit countable limsup of closed constraints.

2.  Checking pair independence only for the coordinate partition, or for
    any one bounded block complexity, is insufficient.  There is an
    explicit stationary parity-block process with a hidden phase modulo
    `ell`: every union of fewer than `ell` distinct coordinates is iid,
    while one fixed `ell`-block parity cylinder has a nondecaying periodic
    covariance

    ```text
    (ell-1)/(4 ell^2).                                (0.3)
    ```

    Hence even exact single-coordinate pair independence does not imply
    mixing of the canonical shift.

3.  On every nontrivial alphabet, weak topology has no uniform control of
    tails.  Periodic de-Bruijn
    orbit laws converge weakly to Bernoulli, but at their periods every
    nontrivial cylinder returns exactly and has covariance
    `p(1-p)`.  Conversely positive finite-order Markov laws are weakly
    dense.  Mixing laws are therefore weakly dense but have empty
    interior, and mixing is not weakly closed.  The rare-reset laws of
    R-398 give a particularly sharp sequence of mixing Markov laws
    converging to a nonmixing finite recurrence, with `M`-window error at
    most `M delta`.

4.  The `bar d` topology behaves in the opposite way.  If `C,D` use `s,t`
    coordinates, then

    ```text
    |Cov_mu(1_C,1_(sigma^-n D))-Cov_nu(1_C,1_(sigma^-n D))|
       <=2(s+t) bar_d(mu,nu),                         (0.4)
    ```

    uniformly in `n`.  Therefore twofold mixing, every fixed order of
    mixing, and mixing of all orders are closed under `bar d` convergence
    on a fixed generating alphabet.  Summable stationary process
    couplings cannot yield a counterexample.  In fact a mixing rare-reset
    law and its uniform finite-recurrence limit are at exact `bar d`
    distance `1/2`, despite weak convergence.

5.  A persistent pure-top row defect forces mixing-time blowup.  Sort its
    lags and cut at a gap `g`.  If both side spans are at most `k`, the top
    product is a covariance of two `k`-block functions and

    ```text
    |top-(left mean)(right mean)|<=4 alpha_(k,g).      (0.5)
    ```

    For a proper-product centered row of height `eta`, this forces
    `alpha_(k,g)>=eta/4`, hence its `k`-block mixing threshold at tolerance
    `eta/8` exceeds `g`.  Applied to the R-398 chain, whose height is
    `|1-2delta|`, this proves the required mixing-time divergence without
    a spectral estimate.

If one could choose fixed thresholds `N(k,q)` so that every finite
intersection of the closed tail constraints in (0.2) and infinitely many
closed top-defect constraints were nonempty, compactness would produce a
mixing finite-alphabet counterexample to multiple mixing.  That finite
intersection property is therefore the construction, not a formal
consequence of compactness.  Primitive Markov realizations choose their
threshold only after their memory and marked row have been chosen; (0.5)
shows why the thresholds escape.  Weak closeness cannot repair this, and
`bar d` closeness would instead preserve all-order mixing.

---

## 1. The compact space and its finite block algebras

Give `A^Z` the product topology and let `sigma` be the left shift.  Since
`A^Z` is compact metrizable, its probability measures are weakly compact;
the invariance equations

```text
nu(C)=nu(sigma^(-1)C)                                (1.1)
```

on the countable clopen cylinder algebra are closed.  Hence
`M_sigma(A^Z)` is compact metrizable.  One possible metric is obtained by
enumerating the cylinders `(C_j)`:

```text
d_w(mu,nu)=sum_j 2^(-j)|mu(C_j)-nu(C_j)|.             (1.2)
```

For `k>=0`, let

```text
L_k=sigma(X_i:-k<=i<=0),
R_k=sigma(X_i:0<=i<=k).                              (1.3)
```

These are finite sigma-algebras.  Define the two-sided gap coefficient

```text
alpha_(k,N)(nu)
 =sup_(n>=N) max {
    sup_(C in L_k,D in R_k)
      |nu(C intersect sigma^(-n)D)-nu(C)nu(D)|,
    sup_(C in R_k,D in L_k)
      |nu(C intersect sigma^(n)D)-nu(C)nu(D)|}.       (1.4)
```

The second term merely records the reverse orientation explicitly.
Stationarity makes the two orientations equivalent after exchanging the
events, but keeping both prevents a hidden sign convention.  Enlarging
`k` can only enlarge the coefficient; enlarging `N` can only decrease it.

The coordinate partition is generating because all its integer
translates generate the Borel sigma-algebra.  It is nevertheless essential
to let `k` tend to infinity.  Pair correlations of the atoms of one
coordinate test only a very small subclass of pairs of sets.

## 2. Exact topological classification of pair-tail constraints

### Proposition 2.1 (lower semicontinuity)

For fixed `k,N`, the map

```text
nu |-> alpha_(k,N)(nu)                               (2.1)
```

is lower semicontinuous on `M_sigma(A^Z)`.  Consequently

```text
E(k,N,epsilon)={nu:alpha_(k,N)(nu)<=epsilon}          (2.2)
```

is closed and compact.  In particular exact pair independence beyond a
threshold, `E(k,N,0)`, is closed.

#### Proof

For fixed cylinders `C,D` and fixed `n`, all three sets
`C,D,C intersect sigma^(-n)D` are clopen.  Their probabilities, and hence

```text
nu |-> |nu(C intersect sigma^(-n)D)-nu(C)nu(D)|,      (2.3)
```

are continuous.  There are finitely many `C,D` at each `k` and countably
many `n>=N`.  A supremum of continuous functions is lower
semicontinuous.  Equivalently, `{alpha_(k,N)>epsilon}` is a union of open
sets.  Its complement is (2.2).  QED.

For strict inequalities, two superficially similar sets should not be
confused:

```text
{alpha_(k,N)<epsilon}
 =union_(r rational, r<epsilon){alpha_(k,N)<=r}       (2.4)
```

is `F_sigma`, whereas the condition that every individual correlation in
(2.3) is strictly below `epsilon` is a countable intersection of open
sets and allows their supremum to equal `epsilon`.

### Proposition 2.2 (the `F_(sigma delta)` mixing formula)

The canonical shift `(A^Z,nu,sigma)` is measure-theoretically mixing if
and only if

```text
nu in Mix
 :=intersection_(k>=0) intersection_(q>=1)
      union_(N>=1) E(k,N,1/q).                       (2.5)
```

Thus `Mix` is an `F_(sigma delta)` subset of `M_sigma(A^Z)`.

#### Proof

If the shift is mixing, every one of the finitely many pairs in
`L_k,R_k` has correlation tending to zero.  A common threshold works for
that finite family, proving membership in (2.5).

Conversely, (2.5) gives pair convergence for every pair of cylinder sets.
Given arbitrary measurable `B,C` and `eta>0`, choose cylinders `B',C'`
with

```text
nu(B triangle B')+nu(C triangle C')<eta.             (2.6)
```

For every integer `n`, measure preservation and the union bound give

```text
|nu(B intersect sigma^(-n)C)-nu(B' intersect sigma^(-n)C')|
 <=nu(B triangle B')+nu(C triangle C'),              (2.7)
```

and telescoping the two factors gives the same bound for the products of
the marginal probabilities.  The total comparison error is below
`2eta`, uniformly in `n`.  Cylinder mixing followed by `eta->0` proves
measure-theoretic mixing.  Negative lags are included in (1.4).  QED.

For an arbitrary system `(X,mu,T)` and a finite measurable partition
`P`, the name map into `A^Z` sends `mu` to a stationary law `nu_P`.
Proposition 2.2 says exactly that cylinder mixing of `nu_P` is mixing of
the factor

```text
sigma(bigvee_(n in Z) T^n P).                        (2.7a)
```

It implies mixing of the whole transformation only when `P` is generating
modulo null sets.  On the canonical full shift the coordinate partition
is generating, which is why the compact laws below represent complete
measure-preserving systems rather than unverified factors.

Define the extended integer-valued modulus

```text
M_(k,epsilon)(nu)=inf{N:alpha_(k,N)(nu)<=epsilon},    (2.8)
```

with value infinity if no threshold exists.  Since `alpha_(k,N)`
decreases in `N`,

```text
{M_(k,epsilon)<=N}=E(k,N,epsilon).                   (2.9)
```

Thus this threshold modulus has closed sublevel sets.  A weak limit of
laws with one uniform threshold retains that threshold.  The useful
contrapositive is that a nonmixing weak limit of mixing laws forces their
thresholds to diverge at some block complexity and tolerance.

### Fixed higher-row constraints

Let `f_0,...,f_(r-1)` be fixed cylinder functions and
`p=(p_0,...,p_(r-1)) in Z^r`.  The functional

```text
Gamma_(p,f)(nu)
 =int product_i f_i(sigma^(p_i)x)dnu
   -product_i int f_i dnu                              (2.10)
```

is continuous: it is a finite linear combination of probabilities of
clopen cylinders.  Hence

```text
D(p,f,eta)={nu:|Gamma_(p,f)(nu)|>=eta}                (2.11)
```

is closed.  Adding a common integer to every `p_i` changes neither the
functional nor the separation, so arbitrary signed rows may always be
rerooted at their minimum.

For a prescribed separated sequence `(p^(m))`, a defect at every row is
the closed set `intersection_m D(p^(m),f,eta)`.  A defect at infinitely
many rows is

```text
intersection_M union_(m>=M) D(p^(m),f,eta),           (2.12)
```

an `F_(sigma delta)` condition.  Failure of convergence is the countable
union of (2.12) over positive rational `eta`.

## 3. Coordinate pair independence is not system mixing

### Proposition 3.1 (hidden-phase parity blocks)

Fix `ell>=3`.  Choose a phase `R` uniformly in `Z/ell Z`.  Conditional on
`R`, partition `Z` into the intervals

```text
B_j={R+j ell,...,R+j ell+ell-1}.                      (3.1)
```

Independently on each `B_j`, choose a uniform bit vector of even parity.
The resulting law `nu_ell` is stationary.  Every set of fewer than `ell`
distinct coordinates is iid uniform.  Nevertheless `nu_ell` is not
mixing.

More precisely, put

```text
C={x:sum_(i=0)^(ell-1) x_i=0 mod 2}.                 (3.2)
```

For all sufficiently large multiples `n=m ell`,

```text
nu_ell(C intersect sigma^(-n)C)-nu_ell(C)^2
 =(ell-1)/(4 ell^2)>0.                               (3.3)
```

#### Proof

Shifting the process changes `R` cyclically and preserves its uniform
law, proving stationarity.  Haar measure on the even-parity hyperplane of
`F_2^ell` projects to uniform measure on every proper coordinate set.
Thus, conditional on any phase, fewer than `ell` selected coordinates are
iid uniform, even when distributed among several independent blocks.
Their conditional law does not depend on the phase, proving the second
claim.

Exactly one phase aligns `[0,ell-1]` with a whole block.  In that phase
`C` has conditional probability one.  In every other phase the interval
uses nonempty proper pieces of two independent parity blocks, and its
parity is uniform.  Therefore

```text
nu_ell(C)=(1+(ell-1)/2)/ell=(ell+1)/(2ell).           (3.4)
```

For a sufficiently distant multiple of `ell`, the two tested intervals
use disjoint conditional blocks.  In the aligned phase both events are
certain; in every other phase they are conditionally independent with
probability `1/2` each.  Hence their joint probability is

```text
(1+(ell-1)/4)/ell=(ell+3)/(4ell).                    (3.5)
```

Subtracting the square of (3.4) gives (3.3).  QED.

The phase is in fact a measurable finite factor: the correct residue
class is the unique one on which all aligned block parities are even;
for a wrong offset `s`, if `A_j` is the parity of the first `s` bits of
the `j`th true block, then the wrong-window parity is
`A_j+A_(j+1)` modulo two.  The `A_j` are iid fair, so these wrong-window
parities have fair frequency `1/2`, whereas the true class is identically
even.  This also directly shows nonmixing.

In particular every pair of distinct single coordinates is independent.
More generally, if `2(k+1)<ell`, then any two disjoint events from block
algebras using at most `k+1` coordinates have independent joint law.
Thus every fixed finite-complexity pair test can be passed exactly while
mixing fails at a larger complexity.  A generating partition is useful
only when all finite words generated by its translates are tested.

## 4. Weak topology: dense approximants and escaping tails

Throughout this section assume `|A|>=2`.  For a singleton alphabet the
space contains one trivially mixing law, so the density and empty-interior
statements below have their evident degenerate exception.

### Proposition 4.1 (periodic de-Bruijn laws approach Bernoulli but keep returns)

Let `beta` be the uniform Bernoulli law on `A^Z`.  There are periodic orbit
laws `pi_j` with periods `Q_j->infinity` such that

```text
pi_j -> beta weakly.                                 (4.1)
```

For every fixed nontrivial cylinder `C`, however,

```text
pi_j(C intersect sigma^(-Q_j)C)-pi_j(C)^2
 =pi_j(C)(1-pi_j(C))                                 (4.2)
```

and the right side tends to `beta(C)(1-beta(C))>0`.

#### Proof

Take a cyclic de-Bruijn word of order `j`: every word of length `j`
appears with its Bernoulli frequency (for nonuniform rational Bernoulli
weights, use the balanced Euler multigraph and increasing denominators).
Its periodic orbit law agrees with `beta` on every fixed block once `j`
is sufficiently large, up to a vanishing rational approximation error,
which proves (4.1).  Shift by the period fixes every point of the orbit,
so the two occurrences of `C` in (4.2) are identical.  QED.

Consequently, for every fixed `N` and every
`epsilon<beta(C)(1-beta(C))`, the closed tail set
`E(k,N,epsilon)` containing `beta` is not a weak neighborhood of `beta`.
Weak convergence controls every fixed lag but not the supremum over all
lags beyond `N`.

### Proposition 4.2 (primitive Markov laws and periodic laws are weakly dense)

For `|A|>=2`, both primitive finite-order Markov laws and nontrivial periodic orbit
laws are weakly dense in `M_sigma(A^Z)`.  Hence mixing laws are weakly
dense and have empty weak interior; nonmixing laws are also weakly dense.

#### Proof

Fix `nu` and a window length `L`.  Its `(L+1)`-block law is a balanced
edge flow on the order-`L` de-Bruijn graph.  Mix it with weight `delta`
with the full-support iid edge flow.  The resulting balanced flow is
strictly positive and defines an order-`L` Markov chain whose context
transition graph is primitive.  Its `(L+1)`-block marginal differs from
that of `nu` by at most `delta`; taking `L->infinity` and `delta->0`
gives weak approximation by mixing Markov laws.

For periodic approximation, approximate the balanced flow rationally
inside its finite rational flow polytope, repeat its component circuits,
and connect them with a vanishing proportion of de-Bruijn edges.  One
Euler circuit gives a periodic orbit law with the desired window
marginal.  The period can be made nontrivial even near a fixed point by
using a vanishing connector excursion.  Thus nonmixing periodic laws are
dense.  QED.

This proves directly that `Mix` is neither weakly open nor weakly closed.
The `F_(sigma delta)` formula (2.5) is an upper Borel classification, not
a Baire mechanism producing fixed tail thresholds.

### The R-398 rare-reset weak limit

For a normalized row `0=p_0<...<p_(r-1)=L`, R-398 uses

```text
X_(n+L)=sum_(i<r-1)X_(n+p_i)+E_n,
P(E_n=1)=delta.                                      (4.3)
```

For every `delta in (0,1)` this is a primitive `2^L`-state Markov chain
and hence mixing of all orders.  At `delta=0` it is a finite permutation
recurrence and is nonmixing.  Couple the two laws from the same uniform
initial `L`-block.  On a window requiring `M` forward updates they agree
unless one of the `M` innovations is one, so

```text
d_TV(window_M(nu_delta),window_M(nu_0))
 <=1-(1-delta)^M<=M delta.                           (4.4)
```

Thus `nu_delta->nu_0` weakly.  One may even take summable `delta_j` and
growing `M_j` with `M_j delta_j->0`.  The associated mixing thresholds
still diverge; weak summability is not a stationary process coupling.

## 5. The exact two-block cut bound and mixing-time blowup

We use the standard elementary consequence of the event coefficient:
if `F,G` are real functions, measurable in the left and right block
sigma-algebras in (1.4), and `|F|,|G|<=1`, then

```text
|Cov_nu(F,G)|<=4 alpha_(k,g)(nu).                    (5.1)
```

Indeed transform each function from `[-1,1]` to `[0,1]`, use the layer
cake representation, and integrate the indicator covariance bound; the
affine transformation contributes the factor four.

### Proposition 5.1 (cutting a pure top row)

Let `f_0,...,f_(r-1)` be one-coordinate functions bounded by one and let

```text
n_0<n_1<...<n_(r-1).                                 (5.2)
```

For a cut `0<=j<r-1`, put

```text
g_j=n_(j+1)-n_j,
k_j=max(n_j-n_0, n_(r-1)-n_(j+1)),                  (5.3)
F_j=product_(i<=j) f_i o sigma^(n_i),
G_j=product_(i>j) f_i o sigma^(n_i).                 (5.4)
```

Then

```text
|int F_j G_j dnu-(int F_j dnu)(int G_j dnu)|
 <=4 alpha_(k_j,g_j)(nu).                            (5.5)
```

If every proper subtuple in the row has product law and the `f_i` are
centered, both group means vanish.  Therefore a top moment of absolute
value at least `eta` forces, for every cut,

```text
alpha_(k_j,g_j)(nu)>=eta/4,
M_(k_j,eta/8)(nu)>g_j.                               (5.6)
```

#### Proof

Translate the left block so that its right endpoint is zero.  Its support
lies in `[-k_j,0]`; the right block begins after the gap `g_j` and ends no
later than `g_j+k_j`.  Apply (5.1).  Proper-product marginals make the
expectation of each nonempty centered group product zero.  The second
inequality in (5.6) follows because the tail coefficient at `N=g_j` is at
least `eta/4>eta/8`.  QED.

For the R-398 marked row, `eta=|1-2delta|`, so the lower bounds (5.6) are
exactly applicable.  In the triple case `0<a<L`, they read

```text
M_(L-a,eta/8)>a,
M_(a,eta/8)>L-a.                                     (5.7)
```

The state memory and a block mixing threshold must therefore grow with
the marked geometry even when `delta` stays fixed away from zero.  The
crude Doeblin bound from the positive `L`-step transition matrix is not the
source of this conclusion; (5.6) derives it from the retained top defect
itself.

Pairwise separation sends every `g_j` to infinity, but it also sends the
side complexity `k_j` to infinity in the configurations relevant to an
arbitrary least failed order.  Thus (5.6) does not violate mixing at one
fixed `k`; it identifies precisely how a top defect can escape through
increasing block complexity.

## 6. The `bar d` audit and summable stationary couplings

For stationary laws on the same finite alphabet, define Ornstein's
process metric

```text
bar_d(mu,nu)
 =inf_lambda lambda{(x,y):x_0!=y_0},                 (6.1)
```

where the infimum is over stationary joinings of `mu` and `nu`.

### Proposition 6.1 (uniform cylinder Lipschitz estimate)

If a cylinder `C` depends on `s` coordinates and `D` on `t` coordinates,
then for every `n in Z`,

```text
|Cov_mu(1_C,1_(sigma^-n D))
 -Cov_nu(1_C,1_(sigma^-n D))|
 <=2(s+t) bar_d(mu,nu).                              (6.2)
```

In particular

```text
|alpha_(k,N)(mu)-alpha_(k,N)(nu)|
 <=4(k+1)bar_d(mu,nu)                                (6.3)
```

for every `N`, with the evident harmless change if both orientations in
(1.4) are written separately.

#### Proof

Take a stationary joining with coordinate mismatch probability at most
`bar_d+zeta`.  By stationarity and the union bound, the two copies of a
cylinder depending on `s` coordinates disagree with probability at most
`s(bar_d+zeta)`.  The joint event involving `C` and the translated `D`
disagrees with probability at most `(s+t)(bar_d+zeta)`, uniformly in `n`.
The two marginal probability errors sum to the same bound, and telescoping
their product costs no more.  This proves (6.2) after `zeta->0`.
Taking the finite event maxima and the supremum in `n` gives (6.3).  QED.

### Theorem 6.2 (`bar d` closure of mixing and all mixing orders)

If `nu_j` are mixing and `bar_d(nu_j,nu)->0`, then `nu` is mixing.  If
every `nu_j` is mixing of order `r`, then `nu` is mixing of order `r`.
If every `nu_j` is mixing of all orders, so is `nu`.

#### Proof

For twofold mixing, fix `k,epsilon`.  Choose one `j` for which the right
side of (6.3) is below `epsilon/2`.  Mixing of that fixed `nu_j` supplies
one `N` with `alpha_(k,N)(nu_j)<epsilon/2`.  Equation (6.3) gives the
desired tail for `nu`.  Let `k` and `epsilon` vary and use Proposition 2.2.

For order `r`, take fixed cylinders `C_i` depending on a total of
`S=sum_i |supp C_i|` coordinates.  In one stationary joining, the
probability of their translated intersection changes by at most
`S bar_d`, uniformly over every integer tuple, and the product of their
marginal probabilities changes by at most the same amount.  Thus the
order-`r` defect changes by at most `2S bar_d`.  Choose a fixed close
`nu_j`, apply its order-`r` mixing to an arbitrary pairwise-separated
signed tuple sequence, and let the distance tend to zero.  Cylinder
approximation extends the conclusion to all measurable sets.  Apply this
separately to every finite `r` for all orders.  QED.

### Corollary 6.3 (summable stationary coupling no-go)

Suppose stationary processes `X^(j)` admit stationary adjacent couplings
with

```text
sum_j P(X^(j)_0!=X^(j+1)_0)<infinity.                (6.4)
```

They may be glued, using relative independent joining over successive
common marginals and compactness, into one stationary coupling.  Then
every fixed coordinate stabilizes almost surely (with a stabilization
index allowed to depend on the coordinate) and defines a stationary
limit `X^(infinity)` with

```text
bar_d(Law(X^(j)),Law(X^(infinity)))
 <=sum_(h>=j)P(X^(h)_0!=X^(h+1)_0).                  (6.5)
```

Consequently a summably coupled sequence of mixing processes has a mixing
limit, and the same holds at every fixed order or all orders.

This is the exact obstruction requested of a summable process-coupling
construction.  Summable changes on nonstationary tower names do not imply
(6.4); stationarity of the joining is the critical extra datum.

### Proposition 6.4 (the rare-reset weak limit stays `bar d`-far)

Let `nu_delta` be the uniform-bit rare-reset process in (4.3),
`0<delta<1`, and `nu_0` its finite recurrence limit.  Then

```text
bar_d(nu_delta,nu_0)=1/2.                            (6.6)
```

#### Proof

A mixing probability-preserving system is disjoint from every finite
invertible system.  Here is the short proof.  In a stationary joining,
decompose every zero-mean function on the finite system into eigenfunctions
of its permutation Koopman operator.  The conditional expectation of
such an eigenfunction onto the mixing system is an eigenfunction with the
same eigenvalue.  Mixing has no nonconstant eigenfunctions; for eigenvalue
one, ergodicity makes a zero-mean invariant conditional expectation zero.
Thus every zero-mean finite-system function has zero conditional
expectation and the joining is product.

The `delta>0` Markov shift is mixing, while `nu_0` is supported on a finite
permutation.  Hence their only stationary joining is product.  Both
zero-coordinate bits are uniform, so their mismatch probability in the
product joining is `1/2`.  This joining exists and no other can do better,
proving (6.6).  QED.

Thus the weak convergence (4.4) is maximally far from the summable
stationary coupling needed in Corollary 6.3.

## 7. The nested compact strategy and its exact missing hypothesis

Enumerate the block complexities and rational tolerances, and prescribe
pairwise-separated rows `p^(m)` with a fixed defect height `eta>0`.  Choose
putative thresholds `N(k,q)` and set

```text
K_s=
 intersection_(k,q<=s) E(k,N(k,q),1/q)
 intersection_(m<=s) D(p^(m),f,eta),                 (7.1)
```

together with any desired closed one-coordinate and proper-row marginal
constraints.  Every `K_s` is compact and the sequence is decreasing.

### Proposition 7.1 (what a finite intersection proof would produce)

If every `K_s` in (7.1) is nonempty, then their intersection contains a
stationary law whose canonical invertible shift is twofold mixing and has
a defect of height at least `eta` at every prescribed separated row.  If
the proper-row constraints encode a least failed order `r`, this is a full
measure-theoretic counterexample at order `r`, not merely a finite model.

#### Proof

Nested compactness gives a law in every `K_s`.  The first family of
constraints and Proposition 2.2 give mixing for all cylinder pairs and
hence all measurable pairs.  The closed top constraints persist at every
row.  The coordinate partition is generating on the full shift, so this
is mixing of the complete transformation, not only of a factor.  The rows
were arbitrary signed rows after common rerooting.  QED.

Accordingly, the finite intersection property is theorem-strength.  The
following tempting inputs do not establish it.

1.  A primitive Markov law has some threshold for each fixed `k,q`, but
    that threshold is chosen after its memory and transition matrix.
    Replacing an already fixed `N(k,q)` by a larger one enlarges the closed
    constraint and destroys the proposed nested construction.
2.  Weak approximation controls finitely many lags.  Proposition 4.1
    shows that it gives no neighborhood contained in a fixed tail set.
3.  The R-398 recurrence realizes one arbitrary top row, but Proposition
    5.1 forces its relevant block threshold beyond every cut gap.  Adding
    rows of growing geometry therefore makes the required moduli escape.
4.  Passing to `bar d` or to summable stationary couplings would give the
    missing uniform tail control, but Theorem 6.2 then preserves all
    mixing orders and cannot retain a bad all-order limit.
5.  Periodic rank-one/tower stages are finite-window orbit models, not
    stationary `bar d` approximants or invariant factors of one final
    system.  Their tower boundaries may be summable while their global
    return correlations remain one at the stage periods.

Finite-range strict inequalities can be made open and handled by ordinary
Baire arguments, but they do not imply any set `E(k,N,epsilon)`, which
contains infinitely many lag constraints.  Conversely the actual tail
sets are closed rather than dense-open requirements.  Density of primitive
Markov laws therefore supplies no Baire-category shortcut to (7.1).

## 8. Registry of the R-401 mechanism

**Family.**  Compactness/Baire topology of finite-alphabet stationary laws.

**Strongest proved lemmas.**  The exact `F_(sigma delta)` formula (2.5),
lower semicontinuity and closed uniform-tail sets, the hidden-phase
finite-complexity counterexample, weak density/nonclosedness, the cut
bound (5.5), `bar d` closure of every mixing order, the summable stationary
coupling no-go, and the exact distance (6.6).

**Exact unresolved step.**  Prove the finite intersection property for
(7.1) with thresholds fixed once and for all while adding infinitely many
top rows, or derive a fixed-complexity tail violation from every escaping
top defect.  The former is a counterexample construction; the latter is
the desired local-to-global order descent.  Neither follows from weak
compactness.

**Strength classification.**  FIP for the full family is equivalent to a
finite-alphabet counterexample of the prescribed order.  A uniform
fixed-complexity consequence of (5.6) would be conjecture-strength.  The
proved `bar d` and summable-coupling statements are genuine stronger-
topology obstructions, strictly stronger than weak convergence and
strictly weaker than the required weak-topology exclusion.

**Concrete tests.**  Bernoulli and de-Bruijn periodic approximants;
positive high-order Markov approximants; R-398 rare resets and their
finite recurrence limit; hidden phases with `ell`-block parity; all cuts
of arbitrary signed/interlaced rows; stationary versus nonstationary
summable couplings; periodic/rank-one tower returns.

**Adversarial objections still live.**

* A fixed generating coordinate partition does not reduce mixing to its
  two-point atom correlations.
* Lower semicontinuity gives closed tail constraints but no weak
  neighborhood on which they persist.
* Markov order and mixing thresholds grow with the programmed row.
* Pairwise separation also drives the side-block complexity in (5.6) to
  infinity.
* Weakly summable cylinder errors need not arise from a stationary
  summable process coupling.
* Any `bar d` repair is too strong: it closes all mixing orders.

Status: completed/registered as a topology and compactness audit; the
finite-intersection hypothesis required for a mixing non-multiple process
is not asserted.
