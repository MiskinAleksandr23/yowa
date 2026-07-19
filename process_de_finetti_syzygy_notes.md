# R-079: process-valued de Finetti and cellular cross-syzygies

## 0. Verdict

Let

```text
Lambda=F_2[u,u^(-1)],
Y_m=Phi_(p_m)X in {-1,1}^Z,
Phi_p Phi_q=Phi_(pq).
```

For every pair of indices there is the exact whole-process identity

```text
Phi_(p_i)Y_j=Phi_(p_i p_j)X=Phi_(p_j)Y_i.             (0.1)
```

Ramsey thinning can be performed on the random elements `Y_m`, not only on
their time-zero coordinates.  It gives a spreadable, hence exchangeable,
limit `(Z_i)` of stationary row processes.  Conditional on its directing
random measure `Theta`, the rows are iid as complete elements of
`{-1,1}^Z`.

There is a sharp positive rigidity statement.  If deterministic nonzero
Laurent maps `Phi_(q_i)` survive in the limit as actual maps of the limiting
rows and

```text
Phi_(q_i)Z_j=Phi_(q_j)Z_i                              (0.2)
```

holds almost surely, then every pushforward `(Phi_(q_i))_*Theta` is one and
the same point mass.  Thus `Theta` is supported on a finite cellular fiber
and the conditional row entropy rate is zero.  If two of the `q_i` are
distinct, every row is in the finite periodic kernel of `q_i+q_j`, so the
unconditional row process also has zero entropy.  If the gcd of all `q_i`
is a unit, `Theta` itself is a point mass.  None of these conclusions forces
the one-site bias to vanish, and finite periodic ambiguity can keep
conditionally iid rows from being literally equal.

The original moving-filter syzygy does not automatically have the form
(0.2) after Ramsey extraction.  With one fixed anchor `a`, the genuine
fixed-orbit identity is

```text
U_j=Phi_(p_a)Y_j=Phi_(p_j)Y_a.                         (0.3)
```

For every nonempty finite `J`, nonzero one-dimensional Laurent maps have
finite periodic kernel and hence

```text
h((Y_j)_(j in J))=h(X),
h((U_j)_(j in J))=h(Y_a)=h(X).                         (0.4)
```

If the uniform upper bound in (0.4) passed to the exchangeable limit, then
conditional iid would give

```text
|J| h(Phi_(p_a)Z_1 | exchangeable tail)<=h(X),         (0.5)
```

and finite-to-one entropy preservation would force zero conditional row
entropy.  This is the strongest entropy mechanism in this branch.

The missing passage is false for local weak convergence.  Entropy of a
finite-alphabet stationary process is upper semicontinuous, so a local
limit may have *larger*, not smaller, entropy.  The fiber bound for a filter
of span `d` has an additive `d log 2` boundary term.  The Ramsey limit sends
the filter radii to infinity before the time window, exactly the order in
which that boundary estimate gives no uniform control.

A biased Bernoulli process makes the failure explicit.  For a
superlacunary sequence `(N_m)`, hence one dissociated for every fixed
pattern, and `p_m=1+u^(N_m)`, the process-valued row limit is

```text
Z_i=A B_i,                                             (0.6)
```

where `A,B_1,B_2,...` are iid biased Bernoulli sign processes.  The rows
are conditionally iid given `A`, have positive conditional entropy, and
have persistent bias.  The decorated cross outputs have the limit

```text
W_(ij)=A B_i B_j C_(ij),                               (0.7)

with fresh pair processes `C_(ij)`.  Hence the exact equality of the two
names for every cross output survives, as do all finite operation-order
syzygies, but `W_(ij)` is not an application of a surviving operation to
`Z_i` or `Z_j`.  This separates equality of decorated limit variables from
a fixed operational identity such as (0.2).

Accordingly R-079 is blocked at a precise closed-graph/entropy-uniformity
assertion: prove that the moving finite-to-one graph origins in (0.3)
remain graph origins, or retain their one-source entropy cap, in the
process-valued spreading limit.  The Bernoulli model refutes this assertion
for arbitrary stationary inputs.  Deriving it from a centered least-order
bad family would be a new one-orbit theorem, not a consequence of Ramsey,
de Finetti, profinite residues, or KS entropy alone.

## 1. Conventions and the process-valued spreading limit

Write a sign process as `X_t=(-1)^(xi_t)`.  For

```text
p=sum_(s in S)u^s in Lambda
```

put

```text
(Phi_p xi)_t=sum_(s in S)xi_(t+s) mod 2,
(Phi_p X)_t=product_(s in S)X_(t+s).                   (1.1)
```

Polynomial addition is multiplication of signs, polynomial multiplication
is composition of cellular maps, and every `Phi_p` commutes with the time
shift `T`.

All entropy logarithms are natural, and

```text
H_2(s)=-s log s-(1-s)log(1-s).                        (1.1a)
```

Let

```text
K={-1,1}^Z
```

with its product topology.  This is a compact metrizable space.  Give the
space of probability laws on `K^k` any metric inducing weak convergence.
The usual finite-color Ramsey diagonal argument gives the following
process-valued version of the spreading lemma.

### Lemma 1.1 (compact-row Ramsey extraction)

For every sequence of `K`-valued random variables `(Y_m)`, there is a
subsequence `(Y_(n_m))` and consistent laws `lambda_k` on `K^k` such that,
for every fixed `k`, all increasing `k`-tuples chosen sufficiently far in
the retained tail have law arbitrarily close to `lambda_k`.  The family
`(lambda_k)` is spreadable.  It is therefore the law of an exchangeable
sequence `(Z_i)` of `K`-valued random variables.

If every finite tuple of the original rows is invariant under the diagonal
time shift, then so is every `lambda_k`.

#### Proof

At stage `N`, finitely cover each compact law space `Prob(K^k)`, `k<=N`,
by small weak balls.  Color increasing `k`-subsets by a containing ball and
successively apply infinite Ramsey.  Choose one retained index and continue
inside the homogeneous tail.  A diagonal accuracy schedule makes the
diameter of every fixed-arity tail family tend to zero.  Coordinate
projection gives consistency under increasing injections.  Kolmogorov
extension gives a spreadable sequence, and the Ryll--Nardzewski theorem
turns spreadability into exchangeability.  Diagonal shift invariance is
closed under weak convergence.  QED.

By de Finetti there is a random probability measure `Theta` on `K` such
that, conditionally on the exchangeable tail `E=sigma(Theta)`, the complete
row processes `Z_i` are iid with common law `Theta`.

Persistent row bias passes through the extraction but gives only an
annealed constraint.  If `E Y_m(0)->rho`, then

```text
E Z_i(0)=E integral z_0 dTheta(z)=rho.                 (1.2)
```

It need not make the conditional bias nonzero for every value of `Theta`,
and by itself it gives no restriction on conditional row entropy.

There is a stationarity qualification which matters later.  Diagonal time
stationarity gives

```text
Theta(TZ)=T_*Theta(Z)                                  (1.3)
```

in the canonical empirical construction, and the distribution of `Theta`
is invariant under `Theta -> T_*Theta`.  It does not imply

```text
T_*Theta=Theta almost surely.                          (1.4)
```

Thus what is automatic is a **stationary random measure**, not necessarily
a random variable taking values in the invariant-measure simplex.  The
exchangeable tail sigma-field is nevertheless time-invariant, so relative
entropy rates conditioned on it are well defined.  If (1.4) is separately
known, those relative rates can be written as averages of the KS entropies
of the laws `Theta`.

Ramsey extraction controls fixed continuous local tests of the rows.  A
coordinate of `Phi_(p_m)Y_l` is not such a test when the support of `p_m`
escapes.  This is the first place where (0.1) can be lost as an operational
identity.

## 2. What an exact fixed-label syzygy would imply

The following elementary conditional-independence fact is the core of the
positive result.

### Lemma 2.1 (independent equal variables are constant)

Let `U,V` be conditionally independent random elements of a standard Borel
space given a sigma-field `E`.  If `U=V` almost surely, then there is an
`E`-measurable random element `C` such that

```text
U=V=C almost surely.                                   (2.1)
```

#### Proof

Condition on `E`.  The conditional law of `(U,V)` is a product measure
supported on the diagonal.  A product measure supported on the diagonal is
the product of one point mass with itself.  Apply this on a countable
generating algebra to choose the point measurably.  QED.

### Theorem 2.2 (fixed operational cross-syzygy rigidity)

Let `(Z_i)` be exchangeable, diagonally stationary `K`-valued rows with
directing measure `Theta`.  Let `q_i in Lambda` be deterministic and
nonzero.  Suppose (2.2) holds for every edge of a connected graph of row
labels; in particular, it suffices to assume it for all `i!=j`:

```text
Phi_(q_i)Z_j=Phi_(q_j)Z_i                              (2.2)
```

as complete processes.  Then there is a `Theta`-measurable process `C`
such that

```text
(Phi_(q_i))_*Theta=delta_C       for every i.          (2.3)
```

Consequently:

1. `Theta` is supported on `Phi_(q_i)^(-1){C}` for every `i`;
2. every such fiber is finite, so `h(Z_1|E)=0`;
3. if `g=gcd(q_i:i>=1)`, any two points in `supp Theta` differ by an
   element of `ker Phi_g`; in particular `g=1` makes `Theta` a point mass;
4. if `q_i!=q_j` for one pair, then

   ```text
   supp Theta subset ker Phi_(q_i+q_j),                (2.4)
   ```

   a fixed finite set of periodic processes.  Hence the unconditional row
   law has KS entropy zero.

#### Proof

Condition on `Theta`.  In (2.2), the left side is a function of row `j`
and the right side a function of the conditionally independent row `i`.
Lemma 2.1 says that both are conditionally constant.  Their conditional
laws are `(Phi_(q_i))_*Theta` and `(Phi_(q_j))_*Theta`.  Connectedness of
the label graph makes all constants one common `C`, proving (2.3).

Normalize a nonzero Laurent polynomial by a monomial so that its endpoint
coefficients are at `0` and `d`.  A solution of `Phi_q x=y` is uniquely
determined by its first `d` bits: the recurrence extends it both forward
and backward.  The fiber therefore has `2^d` elements.  This proves the
conditional entropy assertion.

For two support points `x,x'`, equation (2.3) gives
`Phi_(q_i)(x+x')=0` for every `i`.  Bezout in the Laurent PID identifies the
intersection of these kernels with `ker Phi_g`.  Finally, for every support
point `x`,

```text
Phi_(q_i+q_j)x=Phi_(q_i)x+Phi_(q_j)x=C+C=0.
```

If `q_i+q_j` is nonzero, its kernel is finite.  It is shift invariant, so
the shift permutes finitely many points and every point is periodic.  QED.

The theorem has several sharp qualifications.

* Zero conditional entropy is not the same as a deterministic row.  If
  all `q_i=q`, `Theta` may use several points of one finite fiber.  The
  common image `C` may itself carry positive entropy.
* Even distinct filters do not force the bias to vanish.  For example,
  `q_1=1+u` and `q_2=1+u^3` both annihilate the two constant sign
  processes.  An unequal mixture of the all-plus and all-minus processes
  gives conditionally iid, nonidentical rows with nonzero one-site bias and
  exact cross-syzygy.
* A finite periodic factor of the **limit** is not automatically a compact
  factor of the original system.  Mixing is not closed under local weak
  limits, and the finite phase can live only in an asymptotic or ultrapower
  object.

Thus (2.2), if genuinely retained, is much stronger than the undecorated
process-valued de Finetti conclusion.  It gives exactly the desired
zero-entropy/periodic alternative, but not bias cancellation.

## 3. Exact entropy ledger before taking the moving-filter limit

The algebraic entropy facts can be stated without any mixing hypothesis.

### Lemma 3.1 (finite periodic kernel and relative entropy preservation)

Let `0!=p in Lambda` have normalized span `d`.  Then `Phi_p` is onto and
every fiber has exactly `2^d` points.  Every kernel point is periodic.  For
every shift-invariant input law `mu`,

```text
h((Phi_p)_*mu)=h(mu).                                  (3.1)
```

The same equality holds for entropy relative to any invariant sigma-field
on an ambient stationary coupling.

#### Proof

The endpoint recurrence gives exactly one bi-infinite preimage for each
choice of an initial `d`-block.  The kernel is a finite shift-invariant
group, so the shift permutes it and all its points are periodic.  A
finite-to-one factor has zero relative KS entropy.  Equivalently, for an
output block of length `n`,

```text
H(Y_[0,n-1]) <= H(X_[0,n+d-1])
             <= H(Y_[0,n-1])+d log 2.                 (3.2)
```

After division by `n`, the boundary disappears.  Conditioning throughout
on an invariant sigma-field gives the relative version.  QED.

### Proposition 3.2 (one-source entropy saturation)

Let `Y_m=Phi_(p_m)X` with every `p_m` nonzero.  For every nonempty finite
index set `J`,

```text
h((Y_j)_(j in J))=h(X).                               (3.3)
```

Fix an anchor `a` and set

```text
U_j=Phi_(p_a)Y_j=Phi_(p_j)Y_a.
```

Then for every nonempty finite `J`,

```text
h((U_j)_(j in J))=h(Y_a)=h(X).                        (3.4)
```

#### Proof

The tuple in (3.3) is a factor of `X`, so its entropy is at most `h(X)`.
Projection to any one coordinate is the finite-to-one factor `Phi_(p_j)X`
and has entropy `h(X)` by Lemma 3.1.  This proves equality.  The tuple in
(3.4) is a factor of `Y_a`; projection to any coordinate is the
finite-to-one image `Phi_(p_j)Y_a`, so the same sandwich proves (3.4).
QED.

This is stronger than merely saying that the rows obey (0.1).  Every finite
row tuple and every anchored cross-output tuple contains exactly one
source's entropy, even though it has arbitrarily many coordinates.

### Proposition 3.3 (entropy cap plus de Finetti forces zero conditional entropy)

Let `(Z_i)` be an exchangeable, diagonally stationary sequence of
finite-alphabet processes and let `E` be its exchangeable tail.  If

```text
sup_(k>=1) h(Z_1,...,Z_k)<=C<infinity,                 (3.5)
```

then

```text
h(Z_1|E)=0.                                           (3.6)
```

The same conclusion holds if (3.5) is known for
`(Phi_qZ_1,...,Phi_qZ_k)` with one nonzero fixed `q`.

#### Proof

Conditional on `E`, the whole row processes are iid.  Therefore, for every
time block and then at the entropy-rate limit,

```text
h(Z_1,...,Z_k|E)=k h(Z_1|E).                           (3.7)
```

Unconditional entropy dominates relative entropy, so

```text
k h(Z_1|E)<=h(Z_1,...,Z_k)<=C.
```

Let `k` tend to infinity.  If the cap concerns `Phi_qZ_i`, first obtain
zero conditional entropy for that factor and then use the relative version
of Lemma 3.1.  QED.

Propositions 3.2 and 3.3 identify an exact possible route.  One would keep
the anchor `a` fixed, Ramsey-extract the tail rows, pass
`Phi_(p_a)Y_j` continuously to `Phi_(p_a)Z_j`, and retain the cap (3.4).
Then the limit rows have zero conditional entropy.  No uniform mixing rate
is used in this formal implication.

The obstruction is that the entropy cap does not pass through the required
local weak limit.

## 4. Which forms of the syzygy survive

It is useful to separate six different assertions which can all be
informally described as “the syzygy passes to the limit.”

### 4.1 Fixed bounded filters: the operational identity survives

If `q_i,q_j` are fixed Laurent polynomials while the row laws converge,
then the map

```text
(z_i,z_j) -> (Phi_(q_i)z_j,Phi_(q_j)z_i)
```

is continuous on `K^2`.  Equality is a closed condition.  Thus a fixed
cross-syzygy passes as a whole-process equality and Theorem 2.2 applies.
The same is true for a family of filters whose supports stay in one bounded
window: after thinning, the finite filters are eventually constant.

Separated fixed-weight filters have unbounded normalized span, so this is
not the original regime.

### 4.2 Moving filters, undecorated row limit: no syzygy survives

The row laws see only fixed time windows.  The coordinate

```text
(Phi_(p_m)z)_0=product_(s in supp p_m)z_s             (4.1)
```

uses coordinates escaping every fixed window.  Coefficientwise convergence
of the polynomials does not make (4.1) converge as a function on `K`.
Consequently the exchangeable limit of `(Y_m)` alone has no inherited
equation involving the labels `p_m`.

### 4.3 Adjoining the cross outputs: equality survives, graph origin need not

For each pair, adjoin

```text
W_(ij)=Phi_(p_i)Y_j=Phi_(p_j)Y_i.                     (4.2)
```

Compactness can retain joint limits of all finitely many row and cross
variables.  Since the two sides in (4.2) are literally one variable at
every stage, their equality survives on every finite time window and hence
as a whole decorated process.

What need not survive is either representation of `W_(ij)` as a function
of the limiting row.  A weak limit of graph joinings for a moving sequence
of maps need not be a graph joining.  The limit can acquire a fresh
pair-index latent variable.  Section 5 realizes exactly this phenomenon.

### 4.4 One fixed anchor: one half is operational

Fix `a` before taking tail indices to infinity.  Then

```text
Phi_(p_a)Y_j
```

passes to `Phi_(p_a)Z_j`, because `p_a` is fixed.  Equation (0.3) says that
this is simultaneously a local weak limit of moving finite-to-one images
`Phi_(p_j)Y_a` of one fixed actual orbit process.  This is the strongest
genuine fixed-orbit shadow left by the cross-syzygy.

At finite stages it has the exact entropy identity (3.4).  In the limit it
need not be measurable from the limiting copy of the anchor, and its joint
entropy need not retain the bound `h(Y_a)`.  Thus the fixed anchor preserves
one continuous side of the equation but not the one-source graph origin.

### 4.5 Profinite labels: only periodic tests see the limit

After thinning along `K_1|K_2|...`, the residues

```text
p_m mod (1+u^(K_l))
```

stabilize on every tail.  They define a profinite Laurent label.  A process
of period dividing `K_l` sees only the corresponding residue, so the label
acts consistently on all finite periodic test groups.

There is no resulting action on a general aperiodic element of `K`.  For
such an element `x`, the evaluation map `p -> Phi_p x` is not continuous in
the profinite polynomial topology.  A
particularly sharp example is

```text
p_m=1+u^(N_m),
K_l divides N_m eventually for every fixed l.          (4.3)
```

Then `p_m` converges profinitely to the zero polynomial, while on a
Bernoulli process `Phi_(p_m)X` converges locally to a nonconstant process.
Thus profinite convergence of labels cannot identify the local process
limit with `Phi_0X`.

If the limiting rows were independently known to have one fixed finite
period, the appropriate residue would suffice and Theorem 2.2 would apply.
That periodicity is already essentially the desired compact conclusion and
cannot be assumed.

### 4.6 Opposite iterated limits and operation exchangeability

For fixed `i`, sending `j` to infinity legitimately freezes `p_i` on the
left of (0.1).  For fixed `j`, sending `i` to infinity freezes `p_j` on the
right.  Sending the frozen index to infinity afterward loses the relevant
continuous operation.  Interchanging the two orders is a moving-observable
double-limit assertion, not a consequence of equality at every finite
pair.

Ramsey thinning can make the **decorated values** jointly exchangeable
under simultaneous permutations of row labels.  This retains symmetry of
all operation orders.  It still does not make the escaping deterministic
operators into a jointly continuous exchangeable label action.  If one
demands exchangeability of labeled pairs `(p_i,Z_i)`, a compact label space
is needed.  In the coefficient or profinite compactifications, finite-support
labels can converge to boundary labels not represented by the same finite
Laurent operation, and evaluation is discontinuous; in the discrete space
of finite Laurent maps, the labels are not tight.

Hence label exchangeability, operation-order symmetry, and equality of the
two iterated decorated limits are all weaker than a fixed operational
identity.  The latter is exactly the hypothesis used in Theorem 2.2.

## 5. Bernoulli adversaries

The following examples do not challenge multiple mixing.  They challenge
only the proposed inference from finite/local syzygies and process-valued
exchangeability to entropy or compactness.

### 5.1 Normalized separated two-tap filters

Let `X_t` be iid signs with

```text
E X_t=beta,                 0<|beta|<1,                (5.1)
```

and choose `N_m` so rapidly increasing that distinct finite subset sums are
far apart on every retained tail.  Put

```text
p_m=1+u^(N_m),
Y_m(t)=X_t X_(t+N_m).                                  (5.2)
```

For any fixed finite collection of row labels and any fixed time window,
the coordinate intervals near `0,N_(m_1),...,N_(m_k)` are eventually
disjoint.  Therefore the process-valued spreading limit is exactly

```text
Z_i=A B_i,                                             (5.3)
```

where `A,B_1,B_2,...` are independent copies of the biased iid process.
It is exchangeable and, conditionally on `A`, its rows are iid.  The row
bias is

```text
E Z_i(0)=beta^2!=0,                                    (5.4)
```

and

```text
h(Z_i | E)=H_2((1+beta)/2)>0.                          (5.5)
```

Here the row tail recovers `A`: the empirical row mean at each time is
`beta A_t`.

Every finite-stage row has

```text
h(Y_m)=h(X)=H_2((1+beta)/2),                           (5.6)
```

but the limiting marginal is iid of bias `beta^2`, so

```text
h(Z_i)=H_2((1+beta^2)/2)>h(X).                         (5.7)
```

For `k` rows,

```text
h(Z_1,...,Z_k)
 =H(A_0)+kH(B_(1,0))-H(A_0|Z_(1,0),...,Z_(k,0))
 >=k h(X).                                             (5.8)
```

In contrast, every prelimit `k`-tuple has entropy exactly `h(X)` by
Proposition 3.2.  This is the required entropy jump in its simplest form.

The directing object in this example is the random product law

```text
Theta_A=Law(A B | A).
```

Its distribution is stationary, but `Theta_A` is almost surely not an
invariant measure.  Thus the example also refutes the claim that diagonal
stationarity alone makes the de Finetti measure invariant almost surely.

### 5.2 The decorated syzygy and its pair latent

For two distinct tail labels, the common cross output is

```text
Phi_(p_i)Y_j(t)
 =X_t X_(t+N_i)X_(t+N_j)X_(t+N_i+N_j).                (5.9)
```

The four translated coordinate processes become independent locally.  In
the spreading limit,

```text
W_(ij)=A B_i B_j C_(ij),                               (5.10)
```

where the `C_(ij)=C_(ji)` are fresh iid biased Bernoulli processes,
independent over unordered pairs and from the vertex processes.  Formula
(5.10) is jointly exchangeable in the row labels and is exactly the common
limit of both sides of (0.1).  Nevertheless `W_(ij)` is not measurable from
`Z_i,Z_j`; the pair process `C_(ij)` has survived after both moving graph
maps disappeared.

The same audit works at every finite operation depth.  For a finite label
set `F`, expansion of

```text
product_(i in F)(1+u^(N_i))                           (5.11)

uses the distinct subset sums `sum_(i in A)N_i`, `A subset F`.  In the
local limit attach an independent biased process `C_A` to every finite
subset `A` and set the decorated `F`-fold output equal to

```text
product_(A subset F) C_A.                              (5.12)
```

This hierarchy is invariant under every permutation of the labels and
under every reordering of the cellular operations.  It realizes all finite
distinct-label associativity, commutativity, and cross-syzygy diagrams.
Repeated operations can be included as well: index the translated source
streams by the finite multiplicity vectors occurring in
`product_i(1+u^(N_i))^(e_i)`, retain the terms whose binomial coefficients
are odd, and choose the `N_i` sufficiently superlacunary for each fixed
finite multiplicity pattern.  Operation order still changes no label, and
every newly occurring translate supplies a fresh latent stream.  The full
hierarchy has positive
conditional row entropy because new subset-indexed randomness enters at
each operation level.  Thus even the full finite decorated syzygy hierarchy
is insufficient unless operation evaluation on the row limit is retained.

### 5.3 Any fixed row weight

For weight `r>=2`, choose mutually superlacunary exponents and put

```text
p_m=1+u^(N_(m,2))+...+u^(N_(m,r)).                    (5.13)
```

The normalized filters have internally separated support.  Their row bias
is `beta^r`.  The process-valued limit is

```text
Z_i=A C_i,
```

where the `C_i` are iid sign Bernoulli processes of mean `beta^(r-1)`.
Conditionally on `A`, the rows are iid with entropy

```text
H_2((1+beta^(r-1))/2)>0.                              (5.14)
```

All polynomial-product outputs again acquire independent latent processes
at the new sum labels.  This gives a stationary Bernoulli audit with the
same fixed weight and persistent top bias as the proposed row mechanism.
It does not satisfy the centered least-failed-order normalization when
`beta!=0`; it is a counterexample to the abstract compactness/limit step,
not to the target theorem.

### 5.4 A directing law which is genuinely invariant

If monomial translations of one fixed shape are admitted, let

```text
p_m=u^(N_m)q
```

for one nonzero weight-`r` polynomial `q`.  Then

```text
Y_m=T^(N_m)(Phi_qX).
```

For Bernoulli `X` and separated `N_m`, the process-valued limit consists of
iid copies of the stationary process `Phi_qX`.  Its directing measure is
the deterministic invariant law `Law(Phi_qX)`, its bias is `beta^r`, and
its conditional row entropy is `h(X)>0`.  The exact cross-syzygies still
hold at every finite stage.  This version removes the random-measure
qualification, at the cost of using filters which differ only by a
monomial translation.

## 6. Moving windows, entropy semicontinuity, and slow entropy

Let a normalized filter `p` have span `d`.  The elementary finite-block
ledger (3.2) contains the entire uniformity issue:

```text
0<=H(X_[0,n+d-1])-H((Phi_pX)_[0,n-1])<=d log 2.       (6.1)
```

For fixed `p`, send `n` to infinity and recover equality of KS entropy.  In
the Ramsey limit, one first sends the row/filter index to infinity for each
fixed `n`.  If `d=d_m->infinity`, (6.1) gives no estimate after that order
of limits.  For a finite tuple the union of all moving filter windows has
the same problem; its diameter or number of separated components can grow
with every label.

For stationary processes on a finite alphabet,

```text
mu_m ->mu locally  ==>  limsup_m h(mu_m)<=h(mu).       (6.2)
```

This is upper semicontinuity, because entropy rate is the infimum of the
continuous normalized block entropies.  Equation (6.2) is in the wrong
direction for passing the cap (3.4).  The Bernoulli example has strict
inequality already for one row and an arbitrarily large jump for row
tuples.

### Zero KS entropy

If `h(X)=0`, every finite prelimit row and cross-output tuple has entropy
zero.  This still does not make entropy upper bounds closed under a moving
local limit.  If the limiting marginal is independently known to have zero
entropy, then its conditional entropy is automatically zero, but no
determinism or compactness follows.  Conditionally iid copies of a
zero-entropy weakly mixing process are a basic abstract counterexample.

The fixed-label Theorem 2.2 is different: its finite-fiber conclusion does
give a finite periodic row law when two labels differ.  That conclusion
comes from the surviving operation, not from zero KS entropy.

### Slow entropy and name complexity

A fixed-radius finite-to-one cellular factor changes finite-block recovery
by only a fixed boundary and therefore often preserves a chosen slow-entropy
class.  A sequence of radii `d_m->infinity` has no uniform version of that
statement.  To use slow entropy here one would need a common diagonal of
window lengths `n_m`.  At the ordinary KS normalization, even suppressing
the cellular boundary term requires at least

```text
d_m=o(n_m)                                             (6.3)
```

For a slow-entropy normalization `a_n`, suppressing the `2^(d_m)` fiber
ambiguity generally requires the stronger, scale-dependent condition
`d_m=o(a_(n_m))`, together with uniform control of source name complexity
at every enlarged window appearing in a finite row tuple.  The exact
condition depends on the chosen slow-entropy definition.  Process-valued
Ramsey convergence instead fixes the window and then moves the row indices.
Neither zero entropy nor qualitative mixing supplies any such diagonal on
the required Ramsey tail.  Inserting one would be the missing rate
assumption in another form.

Slow entropy can therefore record how badly the graph origin escapes, but
it does not presently close the graph-origin relation or force a compact
factor.

## 7. Relation to R-064, R-067, and R-068

This investigation was derived independently and then checked against the
three closest entries.

### R-064

R-064 proves the finite-fiber and entropy-preservation facts used in Lemma
3.1, the sharp one-filter pressure bound, and the moving-span boundary
`d log 2`.  It leaves open a cross-filter invariant for one fixed input
measure.  R-079 supplies a precise candidate: the one-anchor family (0.3)
has constant joint KS entropy at every finite stage, while its other
presentation uses moving filters of one fixed row.  The candidate fails to
be closed under local weak limits; Sections 5 and 6 give an explicit
stationary Bernoulli failure, not merely a warning about quantifiers.

### R-067

R-067 identifies opposite iterated limits for fixed whole-row templates and
shows that no simultaneous diagonal factorization follows from qualitative
mixing.  Process-valued Ramsey extraction does produce a simultaneous
exchangeable row law, but it does not freeze the cellular operations.  The
pair-latent array (5.10) shows that even a fully exchangeable decorated
diagonal can retain every cross equality while evading fixed operation
evaluation.  Thus de Finetti does not repair the R-067 two-rate problem; it
moves the missing uniformity from row laws to graph origins.

### R-068

R-068 retains exact residues and compatible moving coboundary potentials in
all finite cyclic quotients, but no common potential.  R-079 explains the
same failure in process topology.  Profinite labels act on periodic test
processes, while the de Finetti rows can be aperiodic and do not admit a
continuous action of the profinite label.  Example (4.3) has profinite
label zero and a nonconstant local output.  The fixed-label rigidity theorem
would give a finite periodic factor if a nonzero action descended, but the
descent itself is precisely what the profinite ledger lacks.

## 8. Strongest lemma, gap strength, and objections

The strongest unconditional statement peculiar to this route is the
combination of Propositions 3.2 and 3.3:

> Every finite original row tuple and every finite anchored cross-output
> tuple has exactly `h(X)`.  Any process-valued exchangeable limit which
> retains a uniform finite joint-entropy cap has zero conditional row
> entropy.

The strongest exact rigidity statement is Theorem 2.2:

> A fixed nonzero operational cross-syzygy on conditionally iid row
> processes collapses every cellular image to one directing-tail value;
> distinct fixed filters force a finite periodic row law.

The first unresolved assertion is a graph-origin closure theorem specialized
to a centered least-order bad family:

```text
The local spreading limit of the anchored identities
Phi_(p_a)Y_j=Phi_(p_j)Y_a
retains either the one-source entropy cap, or a nonzero fixed Laurent
operation on the limiting rows, or a compact phase descending to the
original system.                                        (8.1)
```

For arbitrary stationary inputs, (8.1) is false by Section 5.  To prove it
from the genuine obstruction one must use the centered fixed observable,
lower-order mixing of all proper sparse subrows, and persistent top bias in
a way that forbids the Bernoulli subset-latent hierarchy.  No such use has
been found.  The strength ledger has two levels.  Retaining only the joint
entropy cap would prove zero conditional row entropy and is strictly weaker
than the target; it is compatible with conditionally iid copies of a
zero-entropy weakly mixing row law.  Retaining a
fixed operational identity with two distinct labels would force a finite
periodic phase in the **limit**, a stronger but still intermediate result.
Weak limits of mixing factors can have such phases.  Descending that phase
to a compact factor of the original mixing system would close the
least-failed-order obstruction.  This final descent uses exactly the missing
one-orbit hypotheses and is theorem-strength rather than a compactness
formality.

Any reopening must answer all of the following objections.

1. **Directing law:** diagonal stationarity makes `Theta` equivariant in
   law, not invariant almost surely.
2. **Decorated equality:** equality of the two names for `W_(ij)` does not
   make `W_(ij)` row-measurable after moving graph maps are lost.
3. **Pair and subset latents:** the Bernoulli hierarchy preserves every
   finite operation-order identity and full label exchangeability.
4. **Entropy direction:** local weak limits can increase KS entropy; the
   exact finite-stage cap is not closed.
5. **Moving boundary:** finite-to-one recovery costs `d_m log 2`, with no
   uniform control as the filter span grows.
6. **Profinite action:** stabilized residues act only on periodic tests;
   `p_m ->0` profinitely can have nonconstant Bernoulli outputs locally.
7. **Zero entropy:** zero conditional KS entropy alone does not imply a
   compact, deterministic, or common row process.
8. **Limit compactness:** a finite periodic phase in a limit or ultrapower
   need not descend to a compact factor of the original mixing system.
9. **Opposite limits:** freezing the two filter labels requires opposite
   iterated limits; Ramsey symmetry does not make evaluation jointly
   continuous.
10. **No uniform rates:** any window/slow-entropy diagonal large relative
    to all filter radii is an additional moving-observable uniformity
    hypothesis.

Status: the fixed operational theorem is complete and the finite/local,
profinite, decorated, entropy, zero-entropy, and operation-exchangeability
versions are audited.  The route is blocked at an origin-sensitive closure
principle for the moving finite-to-one graph joinings in (0.3).
