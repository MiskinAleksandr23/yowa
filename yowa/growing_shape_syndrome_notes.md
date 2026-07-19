# R-044 — growing-shape syndromes, the affine Plotkin ceiling, and Sidon cuts

## Status and conclusion

This branch addresses the precise loophole left in R-039: use `K` genuinely
different moving shapes, so that the degree of a fixed endpoint can grow at
the same rate as the number of checks.  The degree obstruction from a fixed
shape family then disappears.  A different finite obstruction survives and
is independent of all translation geometry.

Let `B` be any finite binary check matrix, with rows indexed by a multiset
`E`, and suppose

```text
B^T 1_E=b != 0.
```

Put

```text
d_b(B)=min{|Bx|: <b,x>=1}.
```

If no row of `B` is the logical row `b` itself and no row is zero, then

```text
d_b(B) <= |E|/2.                                      (0.1)
```

More exactly, if `q` rows equal `b` and `z` rows are zero, then

```text
d_b(B) <= oddfloor((|E|+q-z)/2),                       (0.2)
```

where `oddfloor(t)` is the largest odd integer at most `t`.  Thus relative
soundness strictly above `1/2` requires a positive density of checks which
are literally the fixed endpoint check.  This is the exceptional **star
geometry**.  Such a row already has the desired fixed endpoint correlation,
so it is not an amplification mechanism.

The estimate is an affine-hyperplane version of the binary Plotkin bound.
It is sharp.  In the star-free equality case the rows must occur in
complementary pairs `a,a+b`; conversely, an odd number of such pairs has
`d_b=|E|/2`.  Translated, pairwise-separated shapes with dense cross-shape
relations can realize this construction using genuinely different shapes.

There is a stronger geometric statement in an important Sidon case.  If a
two-colour projection of the shapes has lag set `D`, the projected boundary
is a binomial in one colour and zero in the other, and

```text
R_D(N)=#{(d,d') in D^2: d-d'=N},
```

then, after literal duplicate rows are removed,

```text
d_b(B)/|E| <= 1/4 + R_D(N)/(2|E|).                     (0.3)
```

For a strongly Sidon lag set, `R_D(N)<=1`, so the asymptotic ceiling is
`1/4`.  This bound is also sharp: one two-edge path and many edge-disjoint
four-edge commutator paths give `d_b/|E| -> 1/4`.  The construction lifts to
arbitrary `r` while keeping every shape internally separated.  It shows why
Sidon uniqueness kills the `1/2` theta graph but does not force soundness to
zero: formal Laurent/Koszul cycles remain.

Consequently the first-moment route in R-039 is closed for a general nonzero
local bias.  It requires

```text
d_b(B)/|E| > 1-c,
```

while `c` may be arbitrarily small and every nonstar binary construction has
relative distance at most `1/2`.  In the Sidon binomial-projection case the
ceiling is `1/4+o(1)`.  Dense additive relations can give a genuine positive
theorem only for large bias (`c>1/2` at the Plotkin ceiling, or `c>3/4` at the
Sidon ceiling), or after one supplies the within-template concentration which
ordinary twofold mixing does not provide.

The remaining stronger combinatorial question — whether full vector
bounded-dissociation forces `d_b(B)/|E| -> 0` for every fixed endpoint pattern
and arbitrary Laurent selectors — is not settled here.  It is no longer a
missing step for the first-moment proof: even the sharp universal `1/2`
ceiling is already on the wrong side of `1-c` for small `c`.

---

## 1. Finite typed check matrices

All variables which occur in a finite template form a finite-dimensional
binary vector space `V`.  A check is a linear functional `a_e in V^*`, and

```text
(Bx)_e=a_e(x).
```

For translated typed shapes one takes

```text
a_(m,t)=sum_(i=0)^(r-1) e_(i,t+n_i(m)),                (1.1)
```

which is the coefficient vector of

```text
u^t v_m,
v_m=sum_i u^(n_i(m)) e_i.
```

The check list is allowed to use arbitrary shapes, arbitrary translations,
and arbitrary negative Laurent exponents.  Only the finitely many resulting
coordinate labels matter.  Translating all labels to nonnegative integers
does not change `B`, `d_b`, or any proof below.

The certificate condition is

```text
sum_(e in E) a_e=b,                                    (1.2)
```

where the sum is over `F_2`.  It implies the pointwise identity

```text
sum_e (Bx)_e=<b,x>.                                    (1.3)
```

Hence every syndrome admitted in the definition of `d_b` has odd Hamming
weight.  Equivalently, if `C=im B subset F_2^E`, then

```text
C_1={Bx:<b,x>=1}={y in C:<1_E,y>=1}                   (1.4)
```

is an odd-weight affine coset, and `d_b` is its distance from zero.

The endpoint pattern may depend on an endpoint gap, for example
`b_N=(1+u^N)b_0`, as long as the two endpoint blocks have fixed finite
patterns.  Every statement below is applied separately at each `N` and is
uniform in the positions of the blocks.

---

## 2. The affine Plotkin lemma

### Theorem 2.1 (exact binary ceiling)

Let `a_e in V^*` be a finite multiset satisfying (1.2), with `b!=0`.  Set

```text
q=#{e:a_e=b},
z=#{e:a_e=0},
M=|E|.
```

Then

```text
d_b(B) <= oddfloor((M+q-z)/2).                         (2.1)
```

In particular,

```text
d_b(B)/M <= 1/2+(q-z)/(2M),                            (2.2)
```

and if all rows are nonzero and none equals `b`, then `d_b(B)<=M/2`.

#### Proof

Average the syndrome weight over the affine hyperplane

```text
H_b={x in V:<b,x>=1}.
```

A linear functional `a` is constant on `H_b` exactly when
`a in {0,b}`.  The zero functional contributes zero, `b` contributes one,
and every other functional is balanced and contributes `1/2`.  Therefore

```text
E_(x uniform on H_b) |Bx|
 =q+(M-q-z)/2=(M+q-z)/2.                               (2.3)
```

The minimum is at most the average.  By (1.3), all the weights being
minimized are odd, which gives the odd floor in (2.1).  `square`

No probability law of the dynamical process is used in this averaging.  It
is an averaging over adversarial binary assignments solely to upper-bound a
finite coset distance.

### Affine orientations and weighted repetitions

Suppose preferred check values have been oriented individually and the error
bit is

```text
epsilon_e(x)=a_e(x)+s_e.
```

Then

```text
sum_e epsilon_e(x)=b(x)+sum_e s_e.
```

Average over the logical-failure hyperplane on which this last expression is
one.  An affine check is constant there exactly when its linear part is `0`
or `b`.  If `q_1` such checks are constantly bad and `q_0` are constantly
good on that hyperplane, then

```text
min_(logical failure) sum_e epsilon_e
 <= (M+q_1-q_0)/2.                                    (2.4)
```

This is the full affine version of Theorem 2.1.  Oppositely oriented copies
of the same random parity cannot both have positive bias, so affine
orientation does not provide a repetition loophole.

The same proof permits nonnegative check weights.  A nonstar check contributes
half its weight on average; a constantly bad star contributes all of it.  In
particular, treating repeated identical checks as a weighted query does not
evade the ceiling.

### Corollary 2.2 (quantitative star alternative)

If there are no zero rows and

```text
d_b(B)/M >= 1/2+eta,
```

then at least `2 eta M` rows equal `b`.  More generally, the affine statement
requires star-bad weight minus star-good weight at least `2 eta M`.

Thus a sequence with relative distance strictly above `1/2` has a positive
density of literal endpoint checks.  If `b=b_N` is a fixed left block plus a
far translate of a fixed right block, the bias of even one such check is
already the forbidden fixed-block correlation.  The star branch closes
directly; it is not a decoder.

For genuinely different normalized shapes, a translated row can equal a
given `b` for at most one matching shape.  If rows themselves are not
repeated, `q<=1`, so even allowing that exceptional shape gives

```text
d_b(B)/M <= 1/2+1/(2M).                                (2.5)
```

For separated superlacunary shapes and a literally fixed `b`, eventually
`q=0`.  For moving two-block `b_N`, equality `a_(m,t)=b_N` is precisely the
direct endpoint/star case and should be split off before amplification.

---

## 3. Equality, matroid structure, and dense relations

The Plotkin ceiling is not merely an averaging artefact.

### Theorem 3.1 (classification of star-free equality)

Assume every row is nonzero and no row equals `b`.  Let `mu(a)` be the
multiplicity of the row `a`.  Then

```text
d_b(B)=M/2                                             (3.1)
```

if and only if

```text
mu(a)=mu(a+b) for every a in V^*.                      (3.2)
```

Equivalently, the row multiset is a union of complementary pairs
`{a,a+b}`.  Under the certificate condition (1.2), the number `M/2` of
pairs is odd; in particular `M=2 mod 4`.

#### Proof

For `x in H_b`, put

```text
S(x)=sum_e (-1)^(a_e(x))=M-2|Bx|.                      (3.3)
```

The average of `|Bx|` on `H_b` is `M/2`.  If its minimum is `M/2`, it is
identically `M/2`, hence `S` vanishes identically on `H_b`.

The restrictions to `H_b` of the characters indexed by `a` and `a+b` are
opposites.  After choosing one representative from each coset of
`<b>` in `V^*`, these restricted characters are an orthogonal basis on the
affine hyperplane.  The Fourier coefficient of the coset `{a,a+b}` in
`S|H_b` is, up to sign,

```text
mu(a)-mu(a+b).
```

Thus `S|H_b=0` iff (3.2) holds.  Conversely, every complementary pair has
exactly one failed check on `H_b`, proving (3.1).  Finally each pair sums to
`b`, so (1.2) says that the number of pairs is odd.  `square`

This is also the exact cycle/matroid diagnosis.  A generic row family has
large rank and a small coset leader (if `B` has full row rank then `d_b=1`).
Distance `M/2` requires a large space of dependencies, organized exactly as
translation by the logical row.  Laurent ideal membership alone does not
supply those dependencies.

### Construction 3.2 (the sharp dense-pair amplifier)

Let `K` be odd and choose arbitrary rows `a_1,...,a_K` such that all
`a_j,a_j+b` are nonzero and are not `b`.  Use the `2K` checks

```text
a_1,a_1+b, ..., a_K,a_K+b.                             (3.4)
```

Their sum is `Kb=b`.  On `<b,x>=1`, each pair has exactly one failed check,
so

```text
d_b=K,   |E|=2K,   d_b/|E|=1/2.                        (3.5)
```

This can be realized by genuinely different translated `r`-shapes.  For
the endpoint

```text
b_N=e_(0,0)+e_(0,N),                                   (3.6)
```

choose, for `1<=j<=K`, widely separated integers `L_(i,j)` and the two
normalized shapes

```text
v_j^+ =e_0+sum_(i=1)^(r-1) u^(L_(i,j)) e_i,
v_j^- =e_0+sum_(i=1)^(r-1) u^(L_(i,j)-N) e_i.          (3.7)
```

Use `v_j^+` at translate zero and `v_j^-` at translate `N`.  All nonzero
types coincide at the sites `L_(i,j)`, while the type-zero sites are `0`
and `N`; hence the two rows sum to `b_N`.  Taking successive blocks with
`N` and every internal pair gap tending to infinity produces pairwise
separated moving shapes.  What fails is dissociation across shapes: the same
directed vector difference `N(1,...,1)` occurs `K` times.  This is precisely
the dense additive relation responsible for (3.5).

Thus no universal star-free upper bound below `1/2` is possible for arbitrary
separated shape sequences.  Separation of sites inside each shape is much
weaker than cross-shape dissociation.

---

## 4. A Sidon Tanner min-cut bound

The next result gives a sharper answer when one two-colour projection is
Sidon and the endpoint is a binomial in one of those colours.

Fix two types `i,j`.  Project every translated check (1.1) to an edge between

```text
(i,t+n_i(m)) and (j,t+n_j(m)).                         (4.1)
```

The edge label has lag

```text
d_m=n_j(m)-n_i(m).                                     (4.2)
```

Let `G_ij` be the resulting bipartite graph.  Literal repetitions of the
same full check are omitted in the statement below.  If the lags `d_m` are
distinct, two different full checks cannot project to parallel edges.

### Lemma 4.1 (projection to a Tanner cut)

Let `b_ij` be the projection of `b` to types `i,j`.  Then

```text
d_b(B) <= min{|delta_G X|:<b_ij,1_X>=1}.               (4.3)
```

#### Proof

Given a projected vertex set `X`, set the corresponding variables of types
`i,j` equal to one and every other variable equal to zero.  A full check is
then violated exactly when its projected edge crosses `X`.  The logical
parity is `<b_ij,1_X>`.  This gives an admissible competitor in the
definition of `d_b`.  `square`

### Theorem 4.2 (bounded-difference-multiplicity ceiling)

Assume

```text
b_i=e_(i,s)+e_(i,t),   b_j=0,   N=t-s !=0.             (4.4)
```

Let `D` be the set of projected lags used by the template and put

```text
R_D(N)=#{(d,d') in D^2:d-d'=N}.                        (4.5)
```

For a simple projected graph with `M=|E|` edges,

```text
d_b(B)/M <= 1/4+R_D(N)/(2M).                           (4.6)
```

In particular, if `D` is strongly Sidon, then

```text
d_b(B)/M <= 1/4+1/(2M).                                (4.7)
```

#### Proof

By (1.2), the odd-degree vertices of `G_ij` are exactly the two vertices in
(4.4), so they lie in the same component.  Let `lambda` be their edge
min-cut.  Lemma 4.1 gives `d_b<=lambda`.

By the edge form of Menger's theorem there are `lambda` edge-disjoint paths
between the endpoints.  They have even length.  A length-two path has a
common type-`j` vertex and therefore gives an ordered representation

```text
d-d'=N.
```

There are at most `R_D(N)` such paths.  Every remaining path has length at
least four.  Since the paths are edge-disjoint,

```text
M >= 2h+4(lambda-h)=4lambda-2h
  >= 4lambda-2R_D(N),                                  (4.8)
```

where `h` is their number of length-two paths.  Thus
`lambda/M<=1/4+R_D(N)/(2M)`, proving (4.6).  Strong Sidonicity gives
`R_D(N)<=1`.  `square`

The same proof gives a `1/3+O(1/M)` ceiling when the two projected endpoints
have opposite types and direct one-edge paths are bounded: apart from those
direct paths, every path has odd length at least three.

### Construction 4.3 (sharpness at `1/4`)

Take two-site shapes

```text
v_d=e_0+u^d e_1
```

with lags in a strongly Sidon set `D`.  Choose distinct `a,b in D`, put
`N=a-b`, and choose further distinct `c_1,...,c_(lambda-1) in D`, where
`lambda` is odd.  There is one two-edge path

```text
L_0 --a-- R_a --b-- L_N.                               (4.9)
```

For each `c=c_k`, use the four-edge path

```text
L_0 --c-- R_c --b-- L_(c-b)
    --a-- R_(c+N) --c-- L_N.                           (4.10)
```

These paths are edge-disjoint.  Their union has boundary
`L_0+L_N` because `lambda` is odd.  The endpoint degree is `lambda`, while
Menger gives a min-cut of at least `lambda`; hence

```text
d_b=lambda,
M=2+4(lambda-1)=4lambda-2,
d_b/M=1/4+1/(2M).                                     (4.11)
```

This saturates (4.7).  Notice that the alternative paths are formal
commutator/Koszul cycles.  Sidon uniqueness removes extra two-edge paths but
does not remove these universal longer cycles.

The construction lifts to every `r>=2`.  At one scale choose large mutually
separated offsets `L_2,...,L_(r-1)` and set

```text
v_d=e_0+u^d e_1+sum_(i=2)^(r-1)u^(d+L_i)e_i.           (4.12)
```

For a row translated by `t`, every type `i>=1` is a relabeled copy, shifted
by `L_i`, of the right vertex `t+d`.  Thus all extra typed occurrences cancel
at the even-degree right vertices of (4.9)--(4.10), and the boundary remains
`e_(0,0)+e_(0,N)`.  Moreover, the extra columns are duplicates of the
type-one columns after relabeling, so they do not create a smaller syndrome:
the full `d_b` still equals the graph min-cut.  Letting the `d`'s, the `L_i`'s,
and all their pairwise gaps grow from scale to scale makes every `r`-shape
pairwise separated.

This lift can have a strongly Sidon projected lag sequence and even unique
directed differences of normalized shape vectors.  It is not fully
coordinate-dissociated: within a scale the offsets `n_i(d)-n_1(d)=L_i` are
shared.  That distinction is essential.

---

## 5. Superlacunary and Laurent-syzygy audit

### 5.1 What dissociation does prove

For a normalized shape vector

```text
D_m=(n_1(m)-n_0(m),...,n_(r-1)(m)-n_0(m)),             (5.1)
```

a complementary-row identity

```text
a_(m,t)+a_(m',t')=b                                   (5.2)
```

is a bounded system of additive equalities among `D_m,D_m'` and the fixed
endpoint offsets in `b`.  For the binomial endpoint (3.6), it requires

```text
D_m-D_m'=N(1,...,1).                                   (5.3)
```

A vector-Sidon sequence admits at most one such ordered pair for each `N`.
Consequently the exact `1/2` equality structure in Theorem 3.1 cannot occur
with an unbounded number of distinct rows in a vector-Sidon tail.

If one projected lag column is strongly Sidon and the projected endpoint has
the form (4.4), Theorem 4.2 gives the quantitative `1/4+o(1)` conclusion.  In
particular this applies to the corresponding projections of the explicit
superincreasing triples in R-038 whenever the target boundary is a binomial
in one colour and zero in another.

### 5.2 What dissociation does not prove by itself

Strong Sidonicity is not high girth for the translation graph.  With three
formal lags `a,b,c`, the word

```text
+a-b+c-a+b-c=0                                         (5.4)
```

gives a universal six-cycle.  The four-edge paths in Construction 4.3 are
the alternative side of exactly this cycle.  Thus an argument saying
"Sidon implies every Tanner cycle is long" is false.

For three or more types, the extra typed coordinates turn formal two-colour
cycles into Laurent Pluecker/determinant boundaries.  The cycle-relation
lemma of R-038 proves that a fully superincreasing tail can make every fixed
binomial presentation expensive.  That is a presentation-cost lower bound,
not automatically a relative coset-distance bound when the number `K` of
different shapes grows with `M`.  The endpoint degree estimate gives only

```text
d_b(B) <= K,                                           (5.5)
```

and cost divergence alone does not force `K/M ->0`.

Accordingly, the following stronger statement remains open in this branch:

```text
full bounded dissociation of all exponent coordinates
 + fixed endpoint block
 => d_b(B)/|E| -> 0                                    (5.6)
```

for arbitrary finite Laurent selectors and a growing number of shapes.  A
proof would need to charge the many matching/cycle relations of the typed
Tanner hypergraph to repeated occurrences, not merely extract one short
integer relation.  Conversely, a counterexample would have to build a
constant-distance affine syndrome coset while respecting all typed
coincidences.  Neither outcome is needed to rule out the small-bias
first-moment route because Theorem 2.1 already gives the universal ceiling
`1/2`.

### 5.3 Determinants and negative Laurent times

A Laurent selector `q_m` is just a finite list of translated rows of shape
`m`; after equal monomials are reduced modulo two, its Hamming support is the
actual row list.  Smith factors, determinants, and Pluecker circuits decide
whether the sum of those rows can equal `b`.  Once it does, Theorem 2.1
applies to the expanded finite matrix, regardless of how the certificate was
found.

Negative exponents cause no exception.  Multiplying every polynomial and the
endpoint by a sufficiently large Laurent monomial only relabels variables.
Typed cancellations remain legal only at the same type and the same exponent;
all proofs above use exactly that row equality and no untyped cancellation.

---

## 6. Repeated checks and fixed endpoints

Literal repetitions must be kept separate in the probability and algebra
ledgers.

1. In `B^T1=b`, an even number of identical rows cancels and an odd number
   reduces to one.
2. In `d_b`, repeated rows are weighted copies of the same syndrome bit.
   The affine Plotkin proof counts this weight and still caps every nonstar
   contribution at one half.
3. In a concentration argument, identical error variables have covariance
   equal to their variance.  Repetition therefore does not satisfy the
   vanishing-covariance hypothesis from R-039.
4. Repeating the row `b` itself can give distance close to one, but every copy
   is the same fixed logical observable.  One copy already supplies the
   endpoint correlation.

If normalized shapes are genuinely different, two translated full rows can
be identical only when the two normalized shape vectors agree.  Hence all
nontrivial duplicate multiplicity comes from querying the same shape at the
same translate again.  In the Sidon min-cut statement, such parallel weight
must either be collapsed or explicitly included in the representation
multiplicity; it is not a family of genuinely different paths.

The fixedness requirement is equally strict.  A block decoder whose support
grows with `K` is not a fixed observable.  Here `b_N=(1+u^N)b_0` is allowed
because `b_0` is fixed and only its translate moves.  None of the finite
averaging proofs replaces `b_0` by a moving bad shape.

---

## 7. Noise tests and sharpness of the probabilistic gap

Let every oriented check sign have mean at least `c>0`, so its error
probability is at most

```text
p=(1-c)/2.
```

The first-moment ledger of R-039 says

```text
P(logical failure) <= p/(d_b/M).                       (7.1)
```

To force a positive endpoint sign from this upper bound alone requires
`d_b/M>2p=1-c`.

### Test A: complementary-pair common noise

Take the equality design (3.4), with the restricted functionals `a_j`
independent, and let the logical bit `L=b(x)` be fair.  Conditional on `L=1`,
make `a_j(x)` fair; then exactly one check in every complementary pair fails.
Conditional on `L=0`, make `a_j(x)` Bernoulli with parameter

```text
beta=1/2-c,                                             (7.2)
```

which is legal for every `0<c<=1/2`; then either both checks in a pair fail
or neither does.  Each individual check has error probability

```text
(1/2)(1/2)+(1/2)beta=(1-c)/2=p,                        (7.3)
```

and hence bias `c`, while the endpoint sign has expectation zero because
`L` is fair.  This is a finite affine model showing that local bias plus the
optimal star-free distance `1/2` cannot force an endpoint correlation when
`c<=1/2`.  The hidden logical bit is common noise shared by all pairs.

### Test B: iid noisy parity

When `B` has full row rank, every syndrome is realizable and `d_b=1`.  Taking
independent check signs of mean `c` gives endpoint sign equal to their product,
with expectation `c^M`.  It tends to zero along a growing certificate.  This
is the opposite extreme from the complementary-pair code and confirms that
rank/exact solvability alone carries no robust signal.

### Test C: repeated and vanishing common noise

Repeating a check produces perfectly correlated errors, so neither pair
mixing nor a decoder theorem may count the copies as new samples.  More
generally, checks may have a hidden common displacement tending to zero while
the number of checks grows quickly enough to recover the hidden bit.  Ordinary
mixing controls every fixed observable and fixed translation tail, not this
moving triangular array.  The deterministic Plotkin bound is unaffected;
the concentration improvement in R-039 still needs an independently proved
within-template variance bound.

At the dense ceiling `delta=1/2`, such concentration would require only
`delta>p` and would work for every `c>0`.  At the Sidon ceiling
`delta<=1/4+o(1)`, it could work only for `c>1/2`.  Ordinary twofold mixing
supplies neither conclusion at the forced overlaps.

---

## 8. Exact gap and route classification

The finite part of the growing-shape proposal now has the following complete
trichotomy.

1. **Star rows.**  A positive density of checks is literally the endpoint
   row `b`; relative distance may exceed `1/2`, but a single such biased row
   is already the desired fixed correlation.
2. **Dense complementary relations.**  Distinct moving shapes can attain the
   optimal nonstar distance `1/2`.  First moments then close only for
   `c>1/2`; arbitrary positive bias still requires unavailable joint-error
   concentration.
3. **Sidon binomial projection.**  Bounded representation multiplicity gives
   `d_b/M<=1/4+o(1)`, sharply.  First moments close only for `c>3/4`, and even
   the concentrated threshold needs `c>1/2`.

For the universal multiple-mixing problem the local parity bias obtained
from a bad correlation can be as small as desired.  Therefore no binary
first-moment growing-shape amplifier with a fixed finite endpoint block can
complete the proof.  The exact remaining possibilities are genuinely
probabilistic or nonbinary: derive a uniform within-template error law from
off-diagonal origin, find extra structure which rules out the finite common
noise models, or replace binary parity by a mechanism with a different
soundness threshold.  Smith/Pluecker membership, endpoint degree growth, and
ordinary twofold mixing by themselves do not do so.

