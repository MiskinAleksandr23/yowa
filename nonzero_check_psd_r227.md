# R-227: nonzero translated checks, positive definiteness, and the moving-binomial boundary

## Scope and verdict

This note audits the following proposed order-three route without using an
entropy or joining argument.  Let `(X,mu,T)` be an invertible mixing
probability-preserving system, let `G` be a real bounded observable with

```text
int G dmu = 0,       ||G||_infinity <= M,       sigma^2 = int G^2 dmu > 0,
```

and suppose that, after ordering and translating an arbitrary separated
triple, there are integers

```text
0 < a_j < b_j,
min(a_j,b_j-a_j) -> infinity,
c_j := int G_0 G_(a_j) G_(b_j) dmu -> rho != 0.                 (1)
```

Here `G_n=G o T^n`.  Superlacunarity between different rows may be imposed,
but none of the positive results below needs it.

The outcome is sharp but does not prove the Rokhlin implication.

1. Positivity forces the remote products

   ```text
   H_j=G_(a_j)G_(b_j)
   ```

   to have a nonzero weak shadow `H` in the one-sided remote-coordinate
   tail, with `<G,H>=rho`.  It also forces one **fixed centered binomial**
   `G_0G_d-r(d)` to retain a nonzero coefficient against an escaping remote
   binomial.  An explicit Schur-complement inequality and a fixed-row
   extraction prove this; no uniformity lemma is assumed.

2. The remote binomial still has a diverging internal gap.  It is not a
   translate of a fixed observable, so ordinary mixing cannot be applied.
   Repeating Gram extraction fixes another row only at the cost of producing
   a higher-degree moving word.  A two-point contradiction would require a
   bounded cancellation certificate or a uniform moving-test estimate,
   neither of which follows from PSD.

3. For every one arbitrary shape `(0,a,b)` and every `|rho|<1`, there is an
   explicit centered finite-state mixing process in which **the entire
   translated check process**

   ```text
   C(n)=X_nX_(n+a)X_(n+b)
   ```

   is iid with mean `rho`.  Thus no argument involving one row, all of its
   translates, stationarity, mixing, and all finite moment matrices can give
   a contradiction.

4. There is also one iid-in-time stationary mixing countable-lane process
   carrying infinitely many pairwise-independent triples with triple mean
   `rho`; all of its moment matrices are genuine probability moment
   matrices.  It fails exactly the moving-lag identities saying that every
   lane is a translate of one scalar process.  Hence it is an origin audit,
   not a counterexample.

A single scalar mixing process satisfying (1) for infinitely many escaping
rows would itself be a negative solution of the order-three Rokhlin problem.
No such process is claimed here.

The weak-tail conclusion overlaps the order-three specialization of R-224,
the spectral domination below specializes R-160, and the finite Gibbs/Markov
stress is consistent with R-225.  The point specific to R-227 is the exact
PSD ledger for the nonzero check means, the iid translated-check model, and
the explicit moving-lag identity lost when the off-diagonal origin is
discarded.

## 1. Normalization handles negative and non-AP tuples

Start with three integer times `t_(0,j),t_(1,j),t_(2,j)` whose three pairwise
differences tend to infinity.  There are only six orderings.  Pass to one
ordering subsequence, call the ordered times

```text
s_(0,j)<s_(1,j)<s_(2,j),
```

and translate by `-s_(0,j)`.  Stationarity gives the form (1), with

```text
a_j=s_(1,j)-s_(0,j),       b_j=s_(2,j)-s_(0,j).
```

Then `a_j`, `b_j-a_j`, and `b_j` all tend to infinity.  No arithmetic
progression or common sign assumption is being inserted.  All later
identities involving negative times can equally be multiplied by a Laurent
monomial to return to this normalization.

Write

```text
r(n)=int G_0G_n dmu.
```

Mixing and centering give `r(n)->0` as `|n|->infinity`, so

```text
int H_j dmu = r(b_j-a_j) -> 0.                                  (2)
```

## 2. The exact Gram inequality

For a finite set of rows put

```text
q_(ik)=<H_i,H_k>,        c_i=<G,H_i>.
```

The moment matrix of `G,H_1,...,H_N` is

```text
             [ sigma^2    c^* ]
M_N       =  [                  ] >= 0.                          (3)
             [    c        Q   ]
```

This is an actual Gram matrix in `L^2(mu)`.  Its Schur complement is the
explicit PSD inequality

```text
Q - (1/sigma^2) c c^* >= 0.                                    (4)
```

In particular, with `1_N=(1,...,1)`,

```text
sum_(i,k<=N) q_(ik) >= |sum_(i<=N)c_i|^2/sigma^2.                (5)
```

Since `q_(ii)=||H_i||_2^2<=M^4`, rows on which `c_i=rho+o(1)` obey

```text
2 sum_(i<k<=N) q_(ik)
  >= N^2 (|rho|-o(1))^2/sigma^2 - N M^4.                        (6)
```

Thus the nonzero check means cannot coexist with asymptotically orthogonal
remote binomials.  Formula (6), however, only produces moving four-point
coefficients.  It contains no pair coefficient.

For Rademacher `G`, `q_(ii)=1`.  The extremal abstract matrix with
`c_i=rho` and `q_(ik)=rho^2` for `i!=k` is

```text
Q=(1-rho^2)I+rho^2 J,
Q-rho^2J=(1-rho^2)I >=0.                                       (7)
```

Section 6 realizes (7) by an honest probability law for every `N`, and in
fact simultaneously for countably many rows and translates.

## 3. Weak shadow, its exact tail, and a fixed binomial

The sequence `(H_j)` is bounded in `L^2`.  Pass to a subsequence, not
relabeled, such that

```text
H_j  -> H weakly in L^2.                                       (8)
```

Equations (1) and (2) give

```text
<G,H>=rho,       int H dmu=0,
||H||_2 >= |rho|/sigma.                                        (9)
```

### 3.1 Which tail contains `H`

Let

```text
F_N^+ = sigma(G_n:n>=N),
F_infinity^+ = intersection_(N>=1) F_N^+                       (10)
```

with completed sigma algebras.  For every fixed `N`, both `a_j` and `b_j`
eventually exceed `N`, so `H_j` eventually lies in the weakly closed Hilbert
subspace `L^2(F_N^+)`.  Consequently

```text
H in intersection_N L^2(F_N^+) = L^2(F_infinity^+).             (11)
```

The equality follows, for example, from reverse-martingale convergence of
the conditional expectations onto `F_N^+`.

It is essential not to declare (11) zero from mixing.  The tail algebra is
stable under `T`, but an element of a `T`-stable factor algebra need not be
fixed pointwise by `T`.  Ergodicity kills `T`-invariant functions, not every
function belonging to an invariant sigma algebra.  Mixing transformations
can have nontrivial one-sided coordinate tails.  Triviality of
`F_infinity^+` is an additional K/exactness-type hypothesis, and under that
additional hypothesis (9) would indeed be a contradiction.

This gives the clean conditional theorem:

> If the future tail of the stationary process generated by `G` is trivial,
> then its centered third correlations tend to zero along every arbitrary
> pairwise-separated signed triple.

The proof is exactly (8)--(11), after the finite-order normalization in
Section 1.

### 3.2 Fixed-row extraction with an explicit lower bound

Weak compactness gives more than the averaged inequality (6).  Let
`H_(j_k)->H` be the chosen weak subsequence.  For every fixed `l`,

```text
lim_(k->infinity) <H_(j_l),H_(j_k)> = <H_(j_l),H>.               (12)
```

Letting `l->infinity` in the right side yields

```text
<H_(j_l),H> -> ||H||_2^2 >= rho^2/sigma^2.                      (13)
```

Hence, for every `epsilon>0`, one can choose one **fixed** index
`i=j_l` and then infinitely many `j=j_k` such that

```text
int G_(a_i)G_(b_i)G_(a_j)G_(b_j) dmu
   >= rho^2/sigma^2-epsilon.                                   (14)
```

This is the promised fixed-row output.  Center it correctly.  Put

```text
d=b_i-a_i,
F=G_0G_d-r(d),
p_j=a_j-a_i,
q_j=b_j-a_i.
```

Stationarity and (2) give the exact four-time identity

```text
int F G_(p_j)G_(q_j) dmu
 = <H_i,H_j> - r(d)r(b_j-a_j)
 -> <H_i,H>.                                                     (15)
```

For the selected fixed `i`, the last number can be made at least
`rho^2/sigma^2-epsilon`.  The four physical times in the raw term are

```text
0,       d,       a_j-a_i,       b_j-a_i.                       (16)
```

After discarding finitely many rows they are distinct, the first two are a
fixed cluster, and

```text
p_j -> infinity,       q_j-p_j=b_j-a_j -> infinity.             (17)
```

Thus PSD really does force a fixed centered binomial coefficient, but it is
a coefficient against a **moving-diameter** binomial.  It is a four-point
moment, or a three-observable correlation `(F,G,G)`, not a two-point
correlation.

## 4. Why Gram iteration does not make two fixed macroscopic blocks

The right side of (15) can be written

```text
G_(p_j)G_(q_j) = U^(p_j)(G_0G_(q_j-p_j)).                       (18)
```

The observable inside parentheses still depends on `j`.  Indeed mixing
does prove the useful but insufficient weak convergence

```text
G_0G_(q_j-p_j) -> 0 weakly,                                    (19)
```

because, for fixed `A in L^2` and bounded `G`,

```text
<A,G_0G_n>=<A G_0,U^nG> -> (int AG_0 dmu)(int G dmu)=0.
```

But (19) cannot be translated by the moving power `U^(p_j)`; weak
convergence is preserved by one fixed bounded operator, not by an operator
that changes with `j`.  Equations (15), (18), and (19) exhibit the exact
nonuniformity rather than naming it abstractly.

A second Gram extraction has only two possibilities.

* It takes another weak limit of the moving binomials.  This produces a
  fixed tail observable at zero relative displacement, not a representation
  `U^(n_j)K` with one fixed `K` and `|n_j|->infinity`.  Mixing has nothing to
  apply to.

* It multiplies two rows.  For Rademacher variables, multiplication is
  symmetric difference of their time supports.  Two generic translated
  trinomials that share one vertex leave four vertices; another generic
  multiplication leaves a still larger moving boundary.  A binomial appears
  only if rows share two vertices or a bounded Laurent combination cancels
  all but two sites.  Superlacunary arbitrary shapes can avoid those
  coincidences, and PSD itself supplies no bounded cancellation
  certificate.

So the iteration raises word degree or retains a moving internal diameter.
It never creates two fixed observables separated by one escaping shift.  An
assertion that (15) tends to zero for every fixed binomial `F` is already a
three-observable off-diagonal mixing assertion for the special class
`(F,G,G)`; it is not a consequence of twofold mixing.

## 5. The elementary three-sign moment matrix

Before imposing any orbit origin, the desired local law is completely
positive.  For `|rho|<=1`, put on three fair signs `(X,Y,Z)` the law

```text
P_rho(x,y,z)=2^(-3)(1+rho xyz).                                 (20)
```

Every one- and two-coordinate marginal is fair product and
`E(XYZ)=rho`.  Index Walsh monomials by subsets of `{1,2,3}`.  Their full
moment matrix is

```text
K_(S,T)=m_(S triangle T),
m_empty=1,       m_{1,2,3}=rho,       m_A=0 otherwise.           (21)
```

Pair each subset `S` with its complement.  In that order, (21) is the
direct sum of four copies of

```text
[ 1    rho ]
[ rho   1  ],                                                    (22)
```

so its eigenvalues are `1+rho` and `1-rho`, each with multiplicity four.
This gives the complete local PSD audit, not merely a `3 by 3` principal
minor.

## 6. A stationary mixing Riesz/Walsh star that loses origin

There is one probability space realizing (20) for countably many rows and
all translates.  For every `t in Z`, independently across `t`, take

```text
A_t                       fair sign,
B_(j,t)                    fair signs, independent over j,
E_(j,t)                    independent signs with E E_(j,t)=rho,
Z_(j,t)=A_t B_(j,t) E_(j,t).                                   (23)
```

The time shift on this countable product alphabet is Bernoulli, hence
mixing of all orders.  Each lane is a fair iid process.  Every pair of
distinct coordinate lanes among `A,B_j,Z_j` is independent, while

```text
A_t B_(j,t) Z_(j,t)=E_(j,t),
E[A_t B_(j,t) Z_(j,t)]=rho.                                    (24)
```

The complete translated check family in (24) is iid over `(j,t)`.  In
particular, for `N` checks its raw Gram matrix is exactly

```text
(1-rho^2)I_N+rho^2J_N,                                         (25)
```

and the Schur complement after adjoining the constant is
`(1-rho^2)I_N`.  If `K_(j,t)=B_(j,t)Z_(j,t)=A_tE_(j,t)`, then

```text
<A_t,K_(j,t)>=rho,
<K_(i,t),K_(j,t)>=rho^2  (i!=j),                               (26)
```

so (23) also saturates the Gram lower bound (4).

This law can be written on every finite set as the positive Walsh/Riesz
density

```text
product_(j,t) (1+rho A_tB_(j,t)Z_(j,t))                         (27)
```

relative to fair product measure, with the appropriate power of `2` in the
normalization.  Thus all finite moment matrices, not only the displayed
ones, are positive.

### The exact missing off-diagonal identity

If these lanes came from one scalar process at times `(0,a_j,b_j)`, they
would have to satisfy

```text
B_(j,t)=A_(t+a_j),       Z_(j,t)=A_(t+b_j)                       (28)
```

almost surely.  More generally, two copies of the first remote lane would
obey the moving-lag identity

```text
B_(j,t)=B_(k,t+a_j-a_k).                                       (29)
```

The star violates (28)--(29): their two sides are independent fair signs.
For example,

```text
E[B_(j,0) A_(a_j)]=0
```

in (23), whereas scalar off-diagonal origin makes the two variables
identical and the expectation equal to one.

The lags in (28)--(29) move with the row.  Every fixed-window limit forgets
them.  This is why stationarity in the common `t` direction, pairwise lane
mixing, and positivity of all finite fixed-lag moments do not encode origin.
Conversely, imposing (28) for infinitely many escaping rows returns exactly
to the unsolved scalar problem.

## 7. One genuine scalar mixing process with all translates of one check

Fix arbitrary integers `0<a<b` and `|rho|<1`.  Let `(epsilon_n)` be iid
signs with `E epsilon_n=rho`, and impose the noisy recurrence

```text
X_(n+b)=X_n X_(n+a) epsilon_n.                                 (30)
```

There is a canonical stationary construction.  Take the state

```text
S_n=(X_n,...,X_(n+b-1)) in {+-1}^b.
```

Given `S_n=s`, append `y` with probability

```text
P(y|s)=(1+rho y s_0s_a)/2.                                    (31)
```

### 7.1 Stationarity and primitivity

The uniform law on `{+-1}^b` is invariant.  For a proposed next state
`u=(u_0,...,u_(b-1))`, sum over the dropped sign `s_0`; since `a>=1`, the
other factor `s_a=u_(a-1)` is retained, and

```text
sum_(s_0=+-1) 2^(-b) (1+rho u_(b-1)s_0u_(a-1))/2 = 2^(-b).      (32)
```

Both possible appended signs have positive probability.  From any state to
any target state one can append the target word in `b` steps, so the finite
transition matrix is irreducible.  The all-plus state has a positive
self-loop, so it is aperiodic.  The stationary state chain is therefore
mixing (indeed exponentially mixing), and its scalar coordinate factor is
mixing of all orders.  Every block of `b` consecutive coordinates is fair
product; in particular `E X_n=0`.

### 7.2 The entire check process is iid

Define

```text
C(n)=X_nX_(n+a)X_(n+b).                                       (33)
```

By (30), `C(n)=epsilon_n`.  More explicitly, for every finite interval the
map

```text
(X_0,...,X_(b-1),epsilon_0,...,epsilon_(N-1))
      <-> (X_0,...,X_(N+b-1))                                  (34)
```

is a bijection obtained by the recurrence.  Hence the finite-word density
is the sequential Riesz product

```text
2^(-(N+b)) product_(n=0)^(N-1)
       (1+rho x_nx_(n+a)x_(n+b)).                              (35)
```

The initial block is fair and the checks are iid biased signs.  Consequently

```text
E[X_nX_(n+a)X_(n+b)]=rho                                      (36)
```

for every `n`, all finite moment matrices are positive, and every pair
correlation of the centered coordinate process tends to zero.

The shape `(0,a,b)` may be chosen as remote and non-arithmetic as desired
before constructing the process.  It remains one fixed shape after the
process is fixed, so (36) is not a failure along an escaping sequence.  This
model rules out every purported contradiction that uses only one scale,
all translates of its check, and qualitative mixing with no rate uniform in
`a,b`.

### 7.3 Exact Frobenius check identity

For every sign sequence, not only the Markov model,

```text
C_(2a,2b)(n)
 = C_(a,b)(n) C_(a,b)(n+a) C_(a,b)(n+b).                        (37)
```

Indeed all intermediate signs occur twice and cancel.  In (30), (37) gives

```text
E C_(2a,2b)(n)=E[epsilon_n epsilon_(n+a) epsilon_(n+b)]=rho^3.  (38)
```

Over `F_2`, if `p(u)=1+u^a+u^b`, iteration says

```text
C_(2^k a,2^k b)(n)
 = product_(s in supp p^(2^k-1)) epsilon_(n+s),                 (39)
```

with repeated exponents canceled mod two.  The mixing process forces these
expectations to tend to zero for `0<|rho|<1`; the noise destroys the hard
Frobenius hierarchy.

At `|rho|=1`, (31) becomes deterministic.  Its state update is a bijection
of the finite set `{+-1}^b`, hence a finite permutation.  A common power is
the identity, so the nonconstant coordinate process is not mixing.  At the
hard `rho=1` endpoint, the Laurent quotient
`F_2[u,u^(-1)]/(p)` is finite and the unit `u` has finite order.  Therefore
`p` divides `1+u^L` for some `L`, and the hard trinomial relation yields an
exact binomial periodicity.  Negative exponents merely change `p` by a unit
monomial.  This is the exact hard/soft boundary: the soft primitive model is
mixing but its scaled means decay; the persistent hard model has a binomial
and is nonmixing.

## 8. A spectral PSD consequence (and why it is not enough)

The weak shadow in Section 3 has a precise spectral bound.  For fixed `k`,
put `d_j=b_j-a_j`.  Then

```text
<H_j,U^kH_j>
 = int (G_0G_k) U^(d_j)(G_0G_k) dmu
 -> r(k)^2                                                       (40)
```

by ordinary mixing, because `G_0G_k` is fixed while `d_j->infinity`.
For a finite scalar family `(z_t)`, weak lower semicontinuity applied to
`sum_t z_tU^tH_j -> sum_t z_tU^tH` gives

```text
||sum_t z_tU^tH||_2^2
 <= sum_(s,t) conjugate(z_s)z_t r(t-s)^2.                       (41)
```

Let `mu_G` be the spectral measure of `G`.  Since `G` is real, `r(k)^2` is
the Fourier sequence of `mu_G*mu_G`.  Inequality (41) is exactly

```text
mu_H <= mu_G*mu_G.                                              (42)
```

If `eta` is the cross-spectral measure of `(G,H)`, then
`eta(T)=<G,H>=rho`.  With `lambda=mu_G+(mu_G*mu_G)`, write

```text
f=dmu_G/dlambda,       g=d(mu_G*mu_G)/dlambda.
```

Positivity of the `2 by 2` spectral measure matrix and (42) yield the
explicit Hellinger bound

```text
|rho| <= int sqrt(fg) dlambda.                                 (43)
```

Thus convolution singularity `mu_G perpendicular mu_G*mu_G` rules out the
defect.  Mixing alone only makes `mu_G` Rajchman; it need not make the two
measures singular.  For a Haar spectral measure the right side of (43) is
maximal.  This reproduces the legitimate order-three spectral obstruction,
but supplies no general contradiction.

## 9. Candidate-construction audit

### 9.1 Biased Bernoulli

For iid variables with mean `m`, distinct centered variables
`G_n=X_n-m` have zero triple moment.  Leaving them uncentered merely produces
the irrelevant limit `m^3`.  A global random bias can make a separated
centered triple nonzero, but its conditional mean contributes
`Var(E[X_0|Theta])` to every remote pair covariance, so mixing already
fails.  The useful role of biased Bernoulli variables is instead as the
check noise `epsilon_n` in (30): the scalar coordinates remain fair and
centered while the translated check has mean `rho`.

### 9.2 Gaussian and Gaussian chaos

A centered Gaussian coordinate has zero odd moments.  More generally, for
a mixing Gaussian process, covariance matrices of finitely many separated
fixed Gaussian blocks converge to block diagonal matrices.  Their joint
laws therefore converge to product, and bounded cylinder functions mix at
all orders.  Approximation in `L^2` extends this to every fixed bounded
observable.  Diagram formulas for a fixed Wiener chaos say the same thing:
every connected three-block diagram contains a cross covariance tending to
zero.  Keeping a diagram coefficient at every new scale requires changing
the observable with the scale, which is outside (1).

### 9.3 Walsh chaos and Bernoulli factors

For the fair Bernoulli shift, expand a fixed `G` in Walsh characters.  A
finite Walsh polynomial has finite coordinate support; sufficiently
separated copies have disjoint supports and their centered triple moment is
exactly zero.  Conditional expectations onto finite coordinate windows
approximate bounded `G` in `L^2`, and the telescoping/Hölder estimate for a
triple product makes the approximation uniform in the shifts.  Thus every
fixed Bernoulli observable, and every Bernoulli factor observable, mixes at
all orders.  Allocating a new orthogonal Walsh coefficient to each row does
not help: Bessel summability makes the individual fixed-scale coefficients
tend to zero.  The recurrence (30) evades this only at one fixed filter; it
does not retain a fixed coefficient on infinitely many filters.

### 9.4 Riesz products

Equations (27) and (35) are positive Riesz/Walsh products and show that
positivity itself readily supports nonzero trinomial means.  For finitely
many distinct translation orbits of finite Walsh words there is an even
broader finite-range stress.  Put those words into a one-dimensional Gibbs
potential.  At fair iid, the pressure Hessian is

```text
sum_n E_0[chi_A chi_(B+n)] = 1 if A is a translate of B, 0 otherwise. (44)
```

For distinct normalized translation orbits it is the identity.  The inverse
function theorem therefore realizes every sufficiently small prescribed
finite list of word moments exactly in a strictly positive finite-range
Markov/Gibbs chain.  A singleton field can be included and set to zero, so
the coordinate remains centered; selected pair moments can likewise be set
to zero.  This proves that no fixed finite PSD test of finitely many filters
can be the missing obstruction.

For infinitely many filters with one coefficient bounded away from zero,
the interaction strengths are not a summable high-temperature tail.  Weak
limits of the finite-range models need not retain mixing, because their
mixing ranges and rates can diverge.  Calling such a limit a Riesz product
does not repair the missing uniform-in-filter statement.

### 9.5 Primitive Markov approximants

The process (30) is the exact primitive approximant for an arbitrary single
row, not just an AP row.  Its mixing time depends on the span `b` and on
`1-|rho|`.  Choosing larger filters chooses different processes.  Compactness
over those processes does not preserve a common mixing rate.  This is the
precise quantifier obstruction to promoting the approximants to one scalar
counterexample.

### 9.6 Signed times and arbitrary separated shapes

Section 1 treats all sign patterns by ordering and translation.  The PSD,
tail, Markov, and fixed-binomial arguments use only
`a_j,b_j-a_j->infinity`; they use no AP identity.  The Frobenius formula
(37) is a useful audit for a homothetic subfamily, but an arbitrary bad
sequence need not contain a row together with its double.  It therefore
cannot be used as an unstated closure property of the failure sequence.

## 10. Exact boundary for the proposed proof

The following implications are rigorous:

```text
nonzero escaping triple checks
    => nonzero remote-tail weak shadow H
    => mu_H <= mu_G*mu_G
    => one fixed centered binomial has a persistent moving-binomial coefficient.
```

The next desired arrow is not:

```text
fixed binomial versus moving-diameter binomial
    -/-> two fixed observables at an escaping common shift.
```

Ordinary mixing says

```text
<F,U^nK> -> <F,1><1,K>
```

for fixed `F,K`.  In (18), `K=G_0G_(q_j-p_j)` changes with `j`.  The star
model proves that all fixed-lag stationary PSD tests can coexist with the
nonzero means once the moving translate identities are removed; the scalar
Markov model proves the same for one complete filter even with genuine
mixing and genuine scalar origin.

Therefore a successful PSD proof would have to add one of the following
genuinely new ingredients:

* a bounded-weight Laurent/symmetric-difference certificate collapsing
  arbitrary far trinomials to a binomial;
* a uniform mixing estimate over the moving family
  `{G_0G_d: |d| large}`;
* a theorem forcing the one-sided tail shadow in (11) to be trivial from the
  literal one-orbit origin; or
* another moving-lag identity derived from (28)--(29) that survives weak
  compactness and lowers, rather than raises, word degree.

The first is false for generic superlacunary filters without unbounded
certificate weight; the second is stronger than qualitative mixing; the
third is false for general mixing coordinate processes; and the fourth is
the unresolved origin-sensitive content.  Positivity and stationarity alone
do not supply it.

## 11. Claims deliberately not made

* The star array is not a scalar off-diagonal process.
* The Markov chain carries one arbitrary fixed bad-looking row, not an
  infinite escaping family in one fixed system.
* Membership in a one-sided tail does not mean invariance under `T`.
* Weak convergence cannot be conjugated by a moving power of `T`.
* The fixed four-point coefficient (15) is not a two-point contradiction.
* Frobenius doubling is not available for an arbitrary non-homothetic
  failure sequence.
* No genuine mixing counterexample to Rokhlin's order-three implication is
  constructed.

These are exactly the points at which a positive-definiteness argument can
otherwise appear to prove too much.
