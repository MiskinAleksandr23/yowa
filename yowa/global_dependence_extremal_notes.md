# R-045: global explained variance and extremal common syndromes

This note asks whether the availability of **all finite orders** can turn a
least-order defect into an extremal dependence problem.  The useful choice
of dependence coefficient is the explained variance of one fixed finite
anchor observable.  It has an exact Hilbert-space projection identity, is
convex under mixing of channels, and is lower semicontinuous under weak
convergence.  These three facts make the replication ledger exact.

There is a genuine positive conclusion.  A finite near-maximizer has a row
decoder which is almost a deterministic common statistic of one row and
the de Finetti directing variable.  If a finite maximizer exists, this is
an exact nontrivial Gacs--Korner common statistic.  Without finite
attainment, countably many near-maximizing coalitions can be amalgamated
into one pro-off-diagonal row which attains the supremum exactly, and the
same common-statistic conclusion holds for that infinite row.

The pro-row is the sharp boundary.  Its decoder is a moving Loeb/countable-
coalition variable, not a fixed finite observable of one standard orbit
coordinate.  Finite cylinder approximations may have increasing order,
changing decoder, and arbitrarily increasing Laurent/circuit complexity.
No available compactness principle gives a subsequence on which
`error times certificate cost` tends to zero.  Noisy XOR and MDS-coset
models attain the finite extremal equality while retaining independent
anchor noise; nonattained binary-symmetric channels show why optimizing
maximal correlation instead would not even produce a common statistic.

## 1. The admissible cluster classes

Fix an invertible mixing probability automorphism `(X,B,mu,T)`.  For
`d>=1` let `C_d` be the set of all cluster laws of

```text
(x,T^(n_1)x,...,T^(n_d)x)                             (1)
```

along sequences for which all differences among `0,n_1,...,n_d` tend to
infinity.  Thus an element of `C_d` is written `nu(da,dy)`, where `a` is
the distinguished anchor and `y in X^d` is the remote coalition.  Coordinate
permutations are allowed, but the anchor is retained.

For compactness statements, put a Polish topology on `X` with the given
standard Borel sets and refine it so that each of the finitely many anchor
observables under discussion is continuous.  All coordinate marginals are
`mu`, hence the family of laws in (1) is uniformly tight.  Equivalently,

```text
C_d = intersection_(N>=1)
        closure{Delta_n : min pairwise gap of {0,n_i} >=N}. (2)
```

It is compact.  Every member of (2) has a representing sequence with gap
tending to infinity, by choosing a `1/N` approximation from the `N`th
set.  None of this makes `T` continuous.

Let `q=q(a)` be a fixed, nonzero, centered, finite-valued real observable.
For `nu in C_d` define

```text
E_q(nu)=|| E_nu[q(a)|y] ||_2^2,
D(q)=sup_(d>=1) sup_(nu in C_d) E_q(nu).              (3)
```

The normalization is deliberately not optimized over `q`; fixing `q`
avoids the nonattained-operator-norm problem in Section 9.  Of course

```text
0<=D(q)<=||q||_2^2.                                  (4)
```

### Lemma 1.1 (variational, convexity, and semicontinuity ledger)

For real `q`,

```text
E_q(nu)=sup_g {2 integral q(a)g(y)dnu
                         -integral g(y)^2dnu},        (5)
```

where bounded continuous `g` suffice.  Consequently `E_q` is convex in
`nu` (with fixed anchor marginal) and lower semicontinuous in the weak
topology.  In particular, if every member of a family has value at most
`D(q)`, the same is true of its closed convex hull.

**Proof.**  Formula (5) is completion of the square for the orthogonal
projection of `q` onto `L^2(sigma(y))`.  Continuous functions are dense in
`L^2` of every Borel marginal.  For fixed continuous `g`, the expression in
braces is continuous affine in `nu`; a supremum of such functions is lower
semicontinuous and convex.  Convexity also follows by adjoining the hidden
mixture label: forgetting that label cannot increase explained variance.
For a convergent net from a convex hull, lower semicontinuity gives
`E_q(limit)<=liminf E_q(net)<=D(q)`.  Notice the direction: graph channels
can lose all explained variance in a weak limit, so upper semicontinuity is
false.  QED.

If a least failed order is `r`, put `s=r-1` and let
`lambda in C_s` be a nonproduct cluster law.  Its remote marginal is
`mu^s`.  If `E[q(a)|y]=0` for every centered indicator `q`, then the anchor
is independent of the whole remote sigma-algebra and `lambda=mu^(s+1)`.
Thus some centered binary `q` has

```text
D(q)>=E_q(lambda)>0.                                 (6)
```

This fixes one finite anchor observable once and for all.

## 2. Finite amalgamation of arbitrary orders

The following closure property is the precise place where the all-orders
objective supplies more than one fixed `r`.

### Lemma 2.1 (anchored finite amalgamation)

Given `nu_j in C_(d_j)`, `1<=j<=M`, there is

```text
Lambda in C_(d_1+...+d_M)                            (7)
```

whose anchored `j`th block marginal is `nu_j` for every `j`.

**Proof.**  Choose a representing separated sequence of finite time sets
for each `nu_j`.  At stage `m`, first choose a sufficiently late member of
the first sequence.  Having selected the first `j-1` finite sets, choose a
sufficiently late member of the `j`th sequence so that it is at distance at
least `m` from every previously selected time.  This is possible because
every remote time in its representing sequence escapes the anchor, hence
escapes every fixed finite set.  All within-block gaps are also at least
`m`.  A cluster point of the union graph laws belongs to the class in (7),
and each block marginal is the prescribed limit.  Negative times cause no
change in the argument.  QED.

There is a consistent version.  Given a sequence `nu_m`, first set
`Lambda_1=nu_1`.  Apply Lemma 2.1 to a representing sequence of `Lambda_M`
and to `nu_(M+1)`, and take a cluster point `Lambda_(M+1)` whose restriction
to the old coordinates is exactly `Lambda_M`.  Kolmogorov extension gives
a standard law

```text
Lambda_infinity = Law(A,Y^(1),Y^(2),...)              (8)
```

such that every finite truncation is an actual finite-order off-diagonal
cluster law.

## 3. Relative exchangeable replication

We use the finite random symmetrization ledger of R-036 in the following
form.

### Lemma 3.1 (replication with the origin tag retained finitely)

For `nu in C_d` there is a probability extension carrying

```text
A,W_1,W_2,...,Theta,                                  (9)
```

where every `W_j` is `X^d`-valued, such that:

1. `Law(A,W_j)=nu`;
2. the rows are exchangeable and conditionally iid with directing measure
   `Theta`;
3. the anchor and all rows are conditionally independent given `Theta`;
4. for every fixed `K`, the law of `(A,W_1,...,W_K)` lies in the closed
   convex hull of `C_(Kd)` after grouping the coordinates into rows.

**Proof ledger.**  At finite stage choose `K_m->infinity` mutually
separated representatives from one sequence converging to `nu`, add an
independent uniform permutation of the row labels, and sample the first
`K` rows without replacement.  Conditional on the original point, the
total-variation distance from iid sampling from the empirical row measure
is at most `K(K-1)/(2K_m)`.  Taking a Loeb/diagonal limit gives conditional
iid relative to the entire original-coordinate base, not merely ordinary
de Finetti.  Since the anchor belongs to that base, assertion 3 follows.
Every finite permutation summand is a separated union graph law; averaging
and passing to the limit gives assertion 4.  More explicitly, regard those
summands as points in the compact space of fixed-marginal couplings and
regard their uniform average as an empirical probability measure on that
compact space.  Any limit of the empirical measures is supported on
`C_(Kd)`: the closed sets obtained from gap at least `N` are nested, and
their intersection is precisely `C_(Kd)`.  The limit array law is the
barycenter of that probability measure, hence belongs to the closed convex
hull claimed in 4.  This support argument is needed because an individual
finite-stage graph law still has complete deterministic information.  QED.

It follows from Lemma 1.1 and the definition of `D(q)` that

```text
||E[q(A)|W_1,...,W_K]||_2^2 <=D(q)                   (10)
```

for every finite `K`.  Since `Theta` is measurable from the infinite row
tail and conditional independence gives

```text
E[q(A)|W_1,W_2,...]=E[q(A)|Theta],                    (11)
```

the martingale convergence theorem yields

```text
||E[q(A)|Theta]||_2^2<=D(q).                         (12)
```

The inequality (12) is the global cap which was unavailable when one
looked only at the original order `r`.

## 4. The exact near-extremal projection theorem

### Theorem 4.1 (near-maximizers are almost common-syndrome channels)

Suppose `nu in C_d` satisfies

```text
E_q(nu)>=D(q)-epsilon.                               (13)
```

Take the replicated extension of Lemma 3.1 and put

```text
v(Theta)=E[q(A)|Theta],
u(W_i)=E[q(A)|W_i].                                  (14)
```

Then

```text
D(q)-epsilon <= ||u(W_i)||_2^2
              <= ||v(Theta)||_2^2 <=D(q),            (15)

||v(Theta)-u(W_i)||_2^2<=epsilon,                    (16)

||u(W_i)-u(W_j)||_2^2<=4epsilon  (i!=j).             (17)
```

If `epsilon=0` and `D(q)>0`, then

```text
u(W_1)=u(W_2)=...=v(Theta) almost surely,             (18)
```

and this is a nonconstant common deterministic statistic of one row and
the directing variable.

**Proof.**  Conditional independence in Lemma 3.1 gives the Markov chain

```text
q(A)  --  Theta  --  W_i
```

and therefore

```text
u(W_i)=E[v(Theta)|W_i].                               (19)
```

Thus `u` is the orthogonal projection of `v` onto `sigma(W_i)`, and

```text
||v-u||_2^2=||v||_2^2-||u||_2^2.                    (20)
```

Combine (13), (12), and (20) to obtain (15)--(16).
Using the same `v` for two conditionally iid rows and the triangle
inequality in squared form gives (17).  Equality throughout gives (18),
whose variance is `D(q)>0`.  QED.

This conclusion uses no attainment of a maximal-correlation operator and
no interchange of disintegration with a graph limit.

### Lemma 4.2 (quantitative binary common statistic)

Let `M=||q||_infinity` and `d=D(q)-epsilon>0`.  In Theorem 4.1 there is a
threshold `t in [-M,M]` such that, with

```text
C_i=1_{u(W_i)>t},    p=P(C_i=1),                      (21)
```

one has

```text
p(1-p)>=d/(8M^2),
P(C_1!=C_2)<=2M sqrt(epsilon)/d.                      (22)
```

For `epsilon=0`, a nontrivial threshold gives an exact finite-valued
Gacs--Korner common variable.

**Proof.**  Let `U,U'` be independent copies of the marginal law of `u`.
Since `EU=0`, `E(U^2)>=d`, and `|U|<=M`,

```text
E|U-U'| >= E|U-U'|^2/(2M)>=d/M.
```

The layer-cake identity gives

```text
integral_(-M)^M p_t(1-p_t)dt = (1/2)E|U-U'|>=d/(2M). (23)
```

The set `S={t:p_t(1-p_t)>=d/(8M^2)}` has Lebesgue measure at least `d/M`:
outside `S` the integral is at most `d/(4M)`, while on `S` the integrand is
at most `1/4`.  On the other hand,

```text
integral P(1_{u(W_1)>t}!=1_{u(W_2)>t})dt
   =E|u(W_1)-u(W_2)|<=2 sqrt(epsilon).                (24)
```

Averaging (24) over `S` gives a threshold satisfying (22).  QED.

## 5. Exact attainment exists only after a pro-completion

For fixed `d` and a fixed finite remote partition, the joint probability
simplex is compact and the finite formula

```text
sum_y (sum_a q(a)nu(a,y))^2/nu_Y(y)                  (25)
```

(with `0/0=0`) is continuous.  A maximum is attained there.  These finite
maxima do not solve the global problem: the partition, decoder alphabet,
and `d` may all grow.

For the full remote sigma-algebra, (5) is a supremum over finite tests and
is only lower semicontinuous.  Lower semicontinuity supplies minima, not
maxima.  Across the disjoint union of all finite `d` there is no compact
finite-order parameter space at all.  The next theorem records exactly
what compactness does provide.

### Theorem 5.1 (pro-off-diagonal attainment)

There is a countable remote row

```text
Z=(Y^(1),Y^(2),...),                                  (26)
```

where every finite truncation is a finite coalition in an off-diagonal
cluster law, such that

```text
||E[q(A)|Z]||_2^2=D(q).                              (27)
```

Moreover, `Z` can be exchangeably replicated as `Z_1,Z_2,...` with a
directing variable `Theta`, retaining the finite off-diagonal-origin cap,
and

```text
E[q(A)|Z_i]=E[q(A)|Theta]                            (28)
```

for every `i`.  If `D(q)>0`, (28) is a nonconstant deterministic common
statistic of the **infinite** row and `Theta`.

**Proof.**  Choose `nu_m in C_(d_m)` with

```text
E_q(nu_m)>=D(q)-2^(-m).                              (29)
```

Use the consistent form of Lemma 2.1 to obtain laws `Lambda_M` on the
anchor and the first `M` blocks, with `Lambda_(M+1)` extending `Lambda_M`
and containing `nu_M` as one block marginal.  Let

```text
H_M=sigma(Y^(1),...,Y^(M)),
h_M=E[q(A)|H_M].                                     (30)
```

Data processing and (29) give

```text
D(q)-2^(-M)<=||h_M||_2^2<=D(q).                     (31)
```

The martingale `h_M` converges in `L^2` to
`h_infinity=E[q(A)|Z]`, and (31) proves (27).

For replication, at stage `m` take a graph representative of `Lambda_m`
accurate on the first `m` tests, choose `K_m->infinity` mutually separated
representatives of the same law, and randomly permute their row labels.
Every fixed block coordinate is present for all sufficiently large stages.
The without-replacement estimate and a diagonal limit give standard rows
`Z_i`, conditional iid relative to their directing variable, with one-row
law `Lambda_infinity`.  Every finite collection of row truncations lies in
the closed convex hull of a finite-order class `C_d`; hence its explained
variance is at most `D(q)`.  For

```text
G_(K,M)=sigma(the first M blocks of Z_1,...,Z_K),     (32)
```

Lemma 1.1 gives

```text
||E[q(A)|G_(K,M)]||_2^2<=D(q)                        (33)
```

at every finite `K,M`.  First let `M->infinity` and then `K->infinity`.
Both are increasing sigma-algebras, so martingale convergence preserves
the cap.  Relative conditional iid and tail measurability give

```text
E[q(A)|Z_1,Z_2,...]=E[q(A)|Theta],
||E[q(A)|Theta]||_2^2<=D(q).                         (34)
```

The single full row already has value `D(q)` by (27).  Apply the projection
identity (20) with `W_i=Z_i`.  Both endpoint norms equal `D(q)`, so the
projection error is zero and (28) follows.  QED.

The two successive martingale limits in (33)--(34) are essential.  No
semicontinuity assertion is being applied directly to a Loeb sigma-algebra.
The theorem is an exact compactification result, but its attained row has
countably many coordinates.  It does not assert that an element of some
finite `C_d` attains `D(q)`.

## 6. What transfers back to finite graph stages

Assume first that a particular finite `nu in C_d` attains `D(q)`.  Then
`u in L^infinity(X^d)` in (14) is a fixed standard decoder.  Enlarge the
countable determining class in the replication construction by its level
sets.  For two rows represented at finite stage by time vectors
`n_(m,1)` and `n_(m,2)`, (18) transfers as

```text
G_(m,j)(x)=u(T^(n_(m,j,1))x,...,T^(n_(m,j,d))x),
||G_(m,1)-G_(m,2)||_2 ->0.                           (35)
```

Thus finite attainment really does give an `L^2`-Cauchy pair with one
fixed decoder on `X^d`.  For an `epsilon_m`-near-maximizing triangular
array the exact finite-stage conclusion is only

```text
||G_(m,1)-G_(m,2)||_2^2<=4epsilon_m+o(1),            (36)
```

and both `d=d_m` and `u=u_m` may change with `m`.

For the pro-maximizer, approximate the common variable in (28) by cylinder
functions `c_M(Z_i)` depending on the first `M` blocks.  Then

```text
||c_M(Z_1)-c_M(Z_2)||_2 ->0.                         (37)
```

Each fixed `M` can be transferred to a sufficiently late finite graph
stage.  A diagonal choice gives (36)-type relations whose block size,
decoder, and orbit geometry all grow.  It does **not** produce one fixed
`h in L^2(X)` and integers `k_m-l_m->infinity` with
`h(T^(k_m)x)-h(T^(l_m)x)->0`.

Indeed, if the exact finite decoder in (35) factored through one row
coordinate, `u(w)=h(w_i)` with centered nonconstant `h`, then twofold
mixing would give

```text
||h(T^(n_(m,1,i))x)-h(T^(n_(m,2,i))x)||_2^2
       ->2||h||_2^2>0,                               (38)
```

contradicting (35).  Hence every surviving common syndrome must be
intrinsically coalition-valued.  Writing a block decoder as

```text
h_m(x)=u_m(x,T^(a_(m,2))x,...)
```

does not help: `h_m` changes with the internal row geometry.  Ordinary
mixing has no uniform estimate for such moving observables.

There is also no hidden finite decoder inside the pro-proof.  If some
finite cylinder `c_M(Z)` already had explained variance `D(q)`, then its
finite truncation law would be a finite-order maximizer and Section 4
would apply.  In the genuine nonattainment case every finite cylinder has
strictly smaller value; equality appears only after the increasing
martingale limit.  Replacing the pro-row by an abstract standard random
variable with the same distribution preserves no orbit-coordinate map and
does not change this conclusion.

## 7. Exact full-support tests

### 7.1 Noisy XOR with a common residual noise

Let `H,A_1,A_2,...` be independent fair signs, let `E` be an independent
sign of mean `rho`, where `0<|rho|<1`, and put

```text
Q=HE,                  W_j=(A_j,HA_j).               (39)
```

Every pair among `Q` and the scalar row coordinates is independent.  The
anchored one-row density relative to the uniform product law is

```text
1+rho q a b,                                          (40)
```

so it has full support and a nonzero triple defect.  Conditional on `H`,
the rows are iid; every one of them determines `H`, while every finite or
infinite collection of rows leaves `E` unrecovered.  For `q(Q)=Q`,

```text
E[Q|W_j]=rho H=E[Q|Theta],
E_q(any nonempty row coalition)=rho^2.               (41)
```

Thus this structural class has `D(q)=rho^2`, attained already by one row,
and Theorem 4.1 is an equality.  The common syndrome `rho H` is
deterministic from a row and from `Theta`, but the anchor residual variance
is

```text
E Var(Q|Theta)=1-rho^2>0.                             (42)
```

Therefore extremal equality does not turn the original full-support
joining into a deterministic anchor/row graph.

This marked array can be made a Bernoulli process in the time coordinate,
so it also passes invariance, mixing, and ergodicity tests after the
off-diagonal-origin tag has been forgotten.  It is not claimed to be a bad
off-diagonal limit of that Bernoulli shift.

### 7.2 MDS and Shamir cosets

Let `H` be uniform in `F_q`.  For each row choose `s-1` independent uniform
pads and let the `s`th share make the sum of all shares equal `H`.  More
generally, take the `s` evaluations of a random degree-`s-1` polynomial
with constant coefficient `H`.  The full row is uniform on `F_q^s`, every
selection of at most `s` scalar coordinates across different rows is
product uniform, and the full row reconstructs `H`.

Let `Q=H+E` for independent full-support nonuniform noise `E`.  Every
proper anchored marginal is product, the full anchored row has a noisy
character defect, and

```text
E[chi(Q)|W_j]=rho chi(H)=E[chi(Q)|Theta].             (43)
```

Again the global explained-variance equality is attained while the anchor
noise remains.  Threshold Shamir/MDS versions can force the common decoder
to use every share, so the common syndrome need not have any one-coordinate
factor.  These examples satisfy precisely the secret-sharing side of the
least-order proper-product ledger.

## 8. What deterministic reduction is actually obtained

For a finite attained maximizer, (18) gives a deterministic relation

```text
u(W_1)=u(W_2).                                        (44)
```

Quantizing `u` gives a balanced equality of two finite block functions.
In the XOR test, (44) is the four-share parity relation

```text
(A_1 HA_1)(A_2 HA_2)=1.                              (45)
```

In the MDS test, applying an additive character turns equality of the two
interpolated syndromes into a product of coordinate characters equal to
one.  Thus, in favorable algebraic models, extremization moves a
full-support noisy anchored defect to a deterministic relation at a higher
order.

For a general standard row law, however, `u` is an arbitrary bounded
function on `X^d`.  Approximating it by finite sums of rectangles shows
only that some fixed `2d`-coordinate tensor correlation survives.  It does
not make `u` a single product of coordinate signs, a Latin-hypercube
decoder, or a bounded-complexity Laurent relation.  The conclusion is
therefore a deterministic **block common factor**, not the norm-one colored
module sector of R-037.

Even when (44) has a character factorization, its graph-stage error must be
multiplied by the presentation cost of the binomial/circuit certificate.
R-038 shows that this cost can diverge for every tail.  Extremization gives
no estimate relating statistical gap to that geometric cost.

## 9. Why maximal correlation was not used

Let `X=(X_n)_(n>=1)` be independent fair signs and pass it through the
coordinatewise binary-symmetric channel

```text
Y_n=X_n N_n,       E N_n=rho_n,
0<rho_1<rho_2<...->rho<1.                            (46)
```

On the Walsh basis, the conditional-expectation operator has singular
values `product_(n in S)rho_n`.  Its centered operator norm is `rho`, but
no vector attains it.  Since every noise coordinate has both signs with
positive probability, the Gacs--Korner common sigma-algebra of `X` and
`Y` is trivial.  Taking `rho_n->1` gives norm one with the same trivial
common part.

The last common-part assertion can be checked without spectral language.
For every finite set of coordinates, the joint channel has strictly
positive transition probabilities, so a common event depending on that
finite block is null or conull.  Martingale approximation of a purported
common event by finite cylinders, together with contraction of each fixed
finite channel away from one, makes the event null or conull.  Equivalently,
the product channel has no singular value exactly one on the centered
space, although its singular values may accumulate at one.

Thus equality of a **supremum of maximal correlations** does not imply an
equality case in data processing unless a maximizing vector is first
proved to exist.  Varying the finite anchor variable makes exactly this
operator-norm escape possible.  For fixed `q`, explained variance avoids
the missing vector and yields the projection identity (20), but finite-
order attainment can still escape to the pro-row of Theorem 5.1.

Mutual information of a fixed finite `Q` has the same compactness direction
as relative entropy: it is lower semicontinuous.  Equality in the Markov
data-processing identity would imply equality of the posterior vectors
`P(Q in .|Theta)=P(Q in .|W)`, not that `Q` itself is determined by `W`.
The noisy XOR model saturates this distinction.  Explained variance is the
Hilbert-space version with the clean quantitative error (16).

## 10. The fast-subsequence and nested-slow-convergence audit

Let

```text
e(c)=D(q)-E_q(c)                                     (47)
```

be the extremal gap of a finite candidate and let `C(c)` be the cost of a
deterministic algebraic/tower/circuit certificate extracted from its time
geometry and decoder.  Theorem 4.1 gives a row-equality error `O(e(c))`.
It gives no upper bound on `C(c)`.

The logical implication

```text
inf_c e(c)=0 and C(c)<infinity for every c
   => exists c_m with e(c_m)C(c_m)->0                (48)
```

is false.  Candidates may have, for example,

```text
e(c_m)=2^(-m),       C(c_m)=2^(2m).                  (49)
```

No subsequence repairs (49).  Prescribing a smaller error before choosing
the next candidate does not help, because the candidate's geometry and
cost are revealed only after that choice.  The exact pro-maximizer has
`e=0` but infinite coalition/cylinder complexity; its finite cylinders can
realize (49).

This is not merely a numerical pathology.  Repeated noisy observations
can make posterior error decay exponentially in the number of queries,
while a superlacunary realization makes the least binomial presentation
cost grow superexponentially.  Data processing sees only the former and
contains no inequality involving the latter.  Hence one may not assume
`epsilon_m C_m->0` after passing to a fast subsequence.

## 11. Exact surviving lemma and unresolved compatibility step

The strongest rigorous conclusion of this branch is the chain

```text
least-order defect
 -> fixed finite q with D(q)>0
 -> finite near-maximizers with (16)--(17)
 -> exact pro-off-diagonal maximizer
 -> nontrivial common syndrome of one infinite row and Theta. (50)
```

If a finite-order maximizer exists, the common syndrome is a fixed standard
block decoder and transfers by (35).  In general, only the triangular-array
transfer (36)--(37) is available.  The noisy XOR and MDS models show that
even exact extremality leaves residual anchor noise, and the BSC example
shows that optimizing over anchor variables loses attainment altogether.

To turn (50) into a multiple-mixing proof one would still have to prove at
least one genuinely origin-sensitive assertion:

1. finite-order attainment with a decoder of uniformly controlled tensor
   or character complexity;
2. standardization of the pro-row common syndrome to one fixed finite
   orbit-block observable;
3. a bound coupling its approximation error to the geometry-dependent
   certificate cost; or
4. a new twofold-mixing argument that annihilates arbitrary moving block
   common factors without such a complexity bound.

None follows from convexity, de Finetti, data processing, ordinary
compactness, or the all-orders supremum itself.  In particular, replacing
the pro-row by its moving Loeb directing variable would be exactly the
constant-diagonal compatibility step, not a completed standardization.
