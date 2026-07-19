# R-054: sequence-specific homoclinic invariance and the full-group barrier

This branch asks whether an arbitrary separated off-diagonal limit has an
extra one-coordinate symmetry.  No ergodicity of a centralizer, homoclinic
group, or weakly homoclinic group is assumed.  The conclusions below separate
three issues which are often conflated:

1. strong convergence of *individual* conjugates is exactly strong enough to
   pass through a singular moving joining;
2. Cesaro convergence of conjugates gives only a synchronous averaged
   identity, and has no uniform consequence along a prescribed sparse set;
3. orbit-full-group or Rokhlin-tower permutations cannot supply a nontrivial
   fixed homoclinic automorphism for a mixing transformation.

The strongest positive statement is a fully sequence-specific conditional
criterion (Theorem 3.1).  The finite-partition interpolation theorem in
Section 7 shows that constructing its missing symmetries by moving tower
maps is equivalent to the desired coordinate invariance of the limiting
joining; it is not a consequence of twofold mixing.

## 1. Conventions and the exact graph symmetry

Write

```text
C_n(S)=T^n S T^(-n).                                    (1)
```

Throughout, the Koopman convention is

```text
V_R f = f o R.                                          (1a)
```

If the opposite convention `T^(-n) S T^n` is used, replace every time below
by its negative.  This sign change is harmless because mixing is assumed as
`|n| -> infinity`.

Let `a_0(m),...,a_(r-1)(m)` be pairwise separated.  Translation of all times
by `-a_0(m)` and invariance of `mu` allow us to put `a_0(m)=0`.  Define the
off-diagonal graph joining

```text
lambda_m = (Id,T^(a_1(m)),...,T^(a_(r-1)(m)))_* mu.     (2)
```

For every `S in Aut(X,mu)`, changing the base point `x` to `Sx` gives the
exact identity

```text
(S,C_(a_1(m))(S),...,C_(a_(r-1)(m))(S))_* lambda_m
    = lambda_m.                                         (3)
```

No mixing is used in (3), and `S` may depend on `m`.  Formula (3) is the
only automatic homoclinic-looking invariance of a graph joining.

After taking a subsequence, the order of the `r` times is fixed.  Choosing
the least time as the anchor and translating it to zero makes all remaining
differences tend to `+infinity`.  Thus negative original times cause no
loss, and no assertion that every original time tends to infinity is being
made.

## 2. The topology needed to pass a singular joining

The following elementary lemma is useful because `lambda_m` is singular and
also moves with `m`.

**Lemma 2.1 (marginal telescoping).**  Let `rho_m` be probability measures on
`X^r`, all of whose one-coordinate marginals are `mu`.  Suppose
`R_(i,m),R_i in Aut(X,mu)` and, for every bounded measurable `f`,

```text
||f o R_(i,m) - f o R_i||_1 -> 0.                       (4)
```

If `rho_m -> rho` on measurable rectangles and each `rho_m` is invariant
under `R_(0,m) x ... x R_(r-1,m)`, then `rho` is invariant under
`R_0 x ... x R_(r-1)`.

**Proof.**  For bounded `f_i`, telescope the difference of the two products.
The term in which only coordinate `i` changes is bounded by

```text
product_(j != i)||f_j||_infinity
    ||f_i o R_(i,m)-f_i o R_i||_(L^1(mu)),              (5)
```

because the `i`th marginal of `rho_m` is `mu`.  Sum over `i`, use the exact
invariance, and pass to the rectangle limit.  Indicators and monotone-class
extension give the assertion.  QED.

Thus strong Koopman convergence (equivalently convergence in the usual weak
topology of `Aut(X,mu)`) is sufficient even though the joining is singular.
There is no extra uniform absolute-continuity requirement.

For a sequence of Koopman unitaries, weak-operator convergence to the
identity is already strong: if `V_m -> I` weakly, then

```text
||V_m f-f||_2^2
 = 2||f||_2^2-2 Re <V_m f,f> -> 0.                      (6)
```

This observation does **not** apply when the weak limit is a nonunitary
Markov operator, or when only Cesaro averages of the `V_m` converge.  The
distinction is sharp.  In a Bernoulli shift, `V_(T^m) -> Theta` weakly, where
`Theta` is projection onto constants.  For

```text
rho_m = Law(x,T^m x),
R_m = T^(-m),                                           (7)
```

one has `rho_m -> mu tensor mu`, but

```text
int f(x_0) g(R_m x_1) d rho_m = int f g dmu,            (8)
```

whereas the corresponding product-measure expression tends to
`int f dmu int g dmu`.  A nonunitary weak limit cannot be inserted into one
coordinate of a moving singular graph joining.

## 3. The exact sequence-specific homoclinic criterion

For difference sequences `d_i(m)`, `1<=i<s`, define

```text
H_d(T) = {S in Aut(X,mu):
          C_(d_i(m))(S) -> Id strongly for every i}.    (9)
```

Products and inverses are continuous in the strong topology on Koopman
unitaries, so `H_d(T)` is a group.

**Theorem 3.1 (one-coordinate invariance).**  Suppose `lambda_m` in (2)
converges to `lambda`, and put `d_i(m)=a_i(m)`.  Then

```text
S in H_d(T)
  => (S x Id x ... x Id)_* lambda=lambda.               (10)
```

**Proof.**  Apply Lemma 2.1 to (3), with the anchor map constantly `S` and
all other coordinate maps converging strongly to `Id`.  QED.

**Corollary 3.2.**  If `H_d(T)` acts ergodically on `(X,mu)`, then

```text
lambda = mu tensor lambda_(1,...,r-1).                  (11)
```

Indeed, for bounded `F` on the remote coordinates, the conditional function

```text
x_0 |-> E_lambda(F(x_1,...,x_(r-1)) | x_0)              (12)
```

is fixed by `H_d(T)` and hence is constant.  At a least failed order `r`, all
proper marginals are product, so (11) says `lambda=mu^r`, a contradiction.

This is the precise homoclinic proof template.  It requires ergodicity of the
**common prescribed-sequence group** in (9), not merely a nontrivial global
homoclinic element, a large centralizer, or an averaged homoclinic group.
Requiring (9) to be ergodic for every separated family would prove the full
conjecture, but it is a strictly stronger structural hypothesis and is not
necessary even in known special classes.

## 4. What weak homoclinicity actually gives

Define the one-sided weakly homoclinic condition by

```text
A_N(S)=(1/N) sum_(k=1)^N V_(C_k(S)) -> I strongly.      (13)
```

For fixed `f`, (13) also gives

```text
(1/N)sum_(k=1)^N ||V_(C_k(S))f-f||_2^2 -> 0,            (14)
```

because the left side equals
`2||f||_2^2-2 Re <A_N(S)f,f>`.  The test `f` must be
fixed.  Conjugating the average by `T^d` replaces it by

```text
V_(T^d) A_N(S) V_(T^(-d)),                              (15)
```

which is not uniformly close to `I` on the moving vectors
`V_(T^(-d))f`.

There is an exact averaged identity, but it does not isolate one coordinate.
Put `d_0(m)=0`.  From (3), with `S` replaced by `C_k(S)`, one gets for every
`m,N` and bounded `f_i`

```text
(1/N)sum_(k=1)^N
 int product_i f_i(C_(d_i(m)+k)(S)x_i) d lambda_m
 = int product_i f_i(x_i) d lambda_m.                  (16)
```

Weak homoclinicity controls each coordinate average in (16) only for fixed
translations and fixed tests.  The translations `d_i(m)` and the vectors
they create move with `m`; moreover (16) is a synchronous average of a
product, not a product of averages.  Sending `N` to infinity for a fixed
`m` reduces (16) to the identity already on its right-hand side.  It gives no
ordinary limit as `m -> infinity`.

### 4.1 A Bernoulli sparse-flip countertest

The moving-translation defect is realizable by genuine automorphisms.  Let
`T` be the fair Bernoulli shift on `{+1,-1}^Z`.  For `A subset Z`, let `S_A`
flip every coordinate indexed by `A`.  With a fixed convention for the
shift,

```text
C_k(S_A)=S_(A-k).                                       (17)
```

If `A` has zero natural density in the positive direction, then `S_A`
satisfies (13).  For a cylinder function supported on a finite set `F`, the
conjugate in (17) fixes that function unless

```text
k in A-F.                                               (18)
```

The exceptional `k` have density zero.  Cylinder functions are dense, so
(13) follows for every `L^2` function.

Now let `d_m -> +infinity` be superlacunary and put `A={d_m:m>=1}`.  Then
`A` has density zero, but `C_(d_m)(S_A)` flips coordinate zero for every
`m`; in particular it does not converge to `Id` even weakly.  For finitely
many prescribed difference sequences, thin them simultaneously so that
their union is density zero and use that union as `A`.

Consequently, even membership in `WH(T)` can coexist with maximal failure of
homoclinicity on every member of a prescribed superlacunary difference
sequence.  A bad off-diagonal sequence may always be thinned
superlacunarily without changing its nonproduct cluster limit.  Thus weak
homoclinicity alone does not yield (10).

## 5. Orbit full groups cannot supply a fixed element

Let `[T]` denote the orbit full group.  Since a nontrivial mixing
transformation is aperiodic, every `S in [T]` has an essentially unique
integer cocycle

```text
Sx=T^(c(x))x,
E_j={x:c(x)=j}.                                         (19)
```

**Theorem 5.1 (full-group conjugate limit).**  If `T` is mixing and
`S in [T]`, then, as `|n| -> infinity`,

```text
V_(C_n(S)) -> P_S := sum_(j in Z) mu(E_j) V_(T^j)       (20)
```

in the weak operator topology.  Consequently, for every unbounded sequence
`p_m`,

```text
C_(p_m)(S) -> Id strongly  => S=Id.                     (21)
```

Also `[T] intersect WH(T)={Id}`.

**Proof.**  For bounded `f,g`, (19) gives

```text
<V_(C_n(S))f,g>
 = sum_j int_(T^n E_j) f(T^j x) conjugate(g(x)) dmu(x).
                                                               (22)
```

Indeed, under the convention (1a), `x in T^nE_j` implies
`C_n(S)x=T^j x`.  Thus both the sign in (22) and the sign in
`P_S=sum_j mu(E_j)V_(T^j)` are fixed by (1) and (1a).  Under the alternative
convention `V_Rf=f o R^(-1)`, every displayed `j` in the Koopman powers is
replaced by `-j`, with no change to the conclusion.

For a fixed `j`, twofold mixing sends the `j`th summand to

```text
mu(E_j) <V_(T^j)f,g>.                                  (23)
```

The tail of the sum in (22) is bounded by
`||f||_infinity||g||_infinity sum_(|j|>J)mu(E_j)`,
uniformly in `n`.  First let `n` tend to infinity, then `J` tend to infinity,
and finally extend from bounded functions to `L^2`.  This proves (20).

If the left side converges strongly to `Id`, then `P_S=I`.  For every unit
vector `f`,

```text
f=sum_j mu(E_j)V_(T^j)f.                               (24)
```

Strict convexity of Hilbert space forces `V_(T^j)f=f` whenever
`mu(E_j)>0`.  Since this holds for every `f`, `T^j=Id`; mixing and
aperiodicity force `j=0`.  Hence `c=0` almost everywhere and `S=Id`.
The Cesaro averages in (13) have the same weak limit `P_S`, proving the last
claim.  QED.

Every permutation of levels of a Rokhlin tower is an element of `[T]`.
Theorem 5.1 therefore rules out the most direct proposal: construct one
nontrivial fixed `S` by orbitwise tower modifications and hope its remote
conjugates converge to the identity.  This failure is not a tower-error
estimate; the exact limiting operator (20) is nonidentity.

Maps `Q_m in [T]` which vary with the off-diagonal tuple are not covered by
Theorem 5.1.  Their cocycle distributions and test functions move with `m`.
Section 7 identifies exactly what is required for such a moving tower
construction to converge to a useful fixed automorphism.

## 6. Centralizers, deterministic codings, and known hostile systems

If `S` commutes with `T`, then `C_n(S)=S` for every `n`.  Hence

```text
C(T) intersect H_d(T)={Id}.                             (25)
```

A trivial centralizer gives no homoclinic symmetry at all; a large
centralizer gives only diagonal symmetries of `lambda`, not the
one-coordinate symmetry (10).  Triviality of the centralizer does not by
itself imply triviality of the homoclinic group, since homoclinic elements
need not commute with `T`.

Finite symbolic codings at zero entropy provide a useful audit of a tempting
but invalid argument.  If `P` is a finite generator and `h(T)=0`, then

```text
H(P | join_(n>=1) T^(-n)P)=0.                           (26)
```

Thus the whole sigma algebra is measurable in every remote past tail: the
process is bilaterally deterministic.  If `C_n(S)->Id`, then `S`
asymptotically fixes each fixed-width block translated to the remote past.
It is tempting to combine this with (26) and conclude `S=Id`.  The argument
is invalid: a decoder of the present from coordinates beyond `-N` may use a
block whose width and Boolean complexity grow with `N`.  Strong convergence
tests one fixed block before `n` tends to infinity and is not uniform over
those moving decoders.

This is not merely a formal warning.  King's 1997 construction has the exact
hypotheses/conclusion: an invertible zero-entropy probability-preserving
automorphism whose two-sided strong homoclinic group acts ergodically.  Such
ergodicity forces the automorphism to be mixing.  Hence zero entropy and
bilateral determinism do not imply homoclinic triviality.

The opposite behavior also occurs under a special hypothesis.  The exact
rank theorem used only as a stress test is: if a mixing probability
automorphism has rank one, then its weakly homoclinic group is trivial
`WH(T)={Id}` (Ryzhikov, *Weakly homoclinic groups of ergodic actions*,
Theorem 8).  This does not enter a universal proof, and rank one may not be
assumed.  It shows that even ordinary mixing together with known multiple
mixing in a special class need not furnish any weak-homoclinic averaging
mechanism.  Homoclinic richness is sufficient in Theorem 3.1, not necessary.

## 7. Moving tower interpolation is equivalent to coordinate invariance

The next finite lemma makes the remaining compatibility issue exact.

**Lemma 7.1 (partition matching inside fixed fibers).**  Let the standard
probability space be nonatomic, let

```text
alpha={A_1,...,A_p},   beta={B_1,...,B_q}               (27)
```

be finite measurable partitions, and let `S in Aut(X,mu)`.  Then

```text
inf_(Q B_b=B_b for every b)
 sum_a mu(QA_a triangle SA_a)
 = sum_(a,b) |mu(A_a intersect B_b)
                  -mu(SA_a intersect B_b)|.            (28)
```

**Proof.**  Inside `B_b`, the source label masses are
`p_(a,b)=mu(A_a intersect B_b)` and the desired label masses are
`q_(a,b)=mu(SA_a intersect B_b)`.  Any measure-preserving map of `B_b`
mislabels mass at least

```text
(1/2)sum_a |p_(a,b)-q_(a,b)|.                           (29)
```

The nonatomic pieces can be cut and matched so that equality holds.  In the
sum of symmetric differences every mislabeled point is counted twice.
Summing over `b` gives (28).  QED.

If `T` is ergodic, the minimizer can moreover be chosen in `[T]`.  The
standard orbit-matching lemma says that two sets of equal measure in an
ergodic aperiodic `Z`-relation can be partitioned into countably many pieces,
each sent to its partner by an integer power of `T`.  Apply this inside each
`B_b` (equivalently, to the induced orbit relation on `B_b`) to every matched
source/target piece in the construction above, and then join the partial
maps.  The resulting global map has an integer orbit cocycle, preserves each
`B_b`, and attains (28).

Apply this with finite anchor partition `alpha`, fixed remote partitions
`gamma_i`, and

```text
beta_m = join_(i=1)^(r-1) T^(-d_i(m)) gamma_i.          (30)
```

The condition `Q beta_m=beta_m` implies

```text
C_(d_i(m))(Q) gamma_i=gamma_i.                          (31)
```

The entries on the right of (28) are exactly differences between the
rectangle probabilities of `lambda_m` and those with `S` applied in the
anchor coordinate.  Therefore, along a convergent subsequence
`lambda_m->lambda`, they tend to zero for all finite partitions if and only
if

```text
(S x Id x ... x Id)_*lambda=lambda.                     (32)
```

Using nested finite generators and a diagonal choice gives the following
equivalence.

**Theorem 7.2 (interpolation equivalence).**  For a fixed `S`, (32) holds if
and only if there are automorphisms `Q_m` (after a further subsequence) such
that

```text
Q_m -> S strongly,
C_(d_i(m))(Q_m) -> Id strongly for every i.             (33)
```

Here is the diagonal choice in the forward implication.  Fix nested finite
partitions

```text
alpha^(l) increasing to B,
gamma_i^(l) increasing to B,                            (33a)
```

chosen from one countable generating algebra.  For the `k`th member of the
original convergent subsequence put

```text
beta_(k,l)=join_i T^(-d_i(k)) gamma_i^(l),              (33b)

Delta_l(k)=sum_(A in alpha^(l), B in beta_(k,l))
 |mu(A intersect B)-mu(SA intersect B)|.                (33c)
```

For each fixed `l`, (32) and rectangle convergence give
`Delta_l(k)->0` as `k->infinity`.  Recursively choose strictly increasing
original indices `k_l` so large that

```text
Delta_l(k_l)<2^(-l).                                    (33d)
```

Lemma 7.1 produces `Q_l` fixing every atom of `beta_(k_l,l)` and satisfying

```text
sum_(A in alpha^(l))mu(Q_l A triangle SA)<2^(-l).       (33e)
```

Consequently `Q_l->S` on the generating algebra and hence strongly.  By
(31), `C_(d_i(k_l))(Q_l)` fixes every atom of `gamma_i^(l)`; the nesting in
(33a) implies strong convergence of every remote conjugate to `Id`.
Renaming the retained tuple index `k_l` as `l` gives (33).  Since `T` is
mixing and hence ergodic and aperiodic, the last paragraph of Lemma 7.1 lets
one choose every `Q_l` inside `[T]` if desired.  The reverse implication is
Lemma 2.1 applied to the exact graph invariance (3).

Thus allowing `m`-dependent Rokhlin-tower or full-group maps does not by
itself escape the problem.  Constructing (33) for an ergodic family of
fixed limits `S` is precisely constructing the missing one-coordinate
invariance of `lambda`.  Twofold mixing controls every fixed pair in the
atom table (28); at a least failed order, lower-order mixing controls every
proper subtable.  It does not control the full remote fiber partition
`beta_m`, whose atoms may encode the pure `r`-way defect.

## 8. A general averaged interpolation lemma

For completeness, random moving tower maps give no hidden advantage.

**Lemma 8.1.**  Let `eta_m` be probability measures on `Aut(X,mu)`.  If for
every bounded `f`,

```text
int ||f o Q-f o S||_1 d eta_m(Q) -> 0,                  (34)

int ||f o C_(d_i(m))(Q)-f||_1 d eta_m(Q) -> 0           (35)
```

for every remote coordinate `i`, then (32) holds.

**Proof.**  Average the exact invariance (3) over `Q`, telescope the product,
and use the one-coordinate marginals exactly as in Lemma 2.1.  QED.

Conversely, Lemma 7.1 supplies point masses `eta_m=delta_(Q_m)` whenever
(32) holds.  Hence the existence of such randomized interpolation for all
tests is equivalent to coordinate invariance, not weaker than it.

## 9. Surviving lemma and exact gap classification

The branch leaves the following rigorously proved structure.

```text
prescribed individual homoclinicity
       + ergodicity of the common group
    => one-coordinate invariance
    => product at a least failed order;                  (36)

orbit-full-group / fixed tower maps
    => explicit nonidentity convolution limit P_S;       (37)

weak homoclinicity
    => synchronous Cesaro identity only,
       with a genuine Bernoulli sparse-flip failure
       on prescribed differences;                        (38)

moving tower interpolation
    <=> invariance of the limiting joining under the
        proposed fixed anchor map.                        (39)
```

The first unresolved assertion is not topological passage: Lemma 2.1 settles
that.  It is to derive, from ordinary twofold mixing alone, enough
one-coordinate invariance of every prescribed off-diagonal cluster joining.
As formulated through (33) or (34)--(35), that assertion is equivalent in
theorem strength to the missing invariance; asking the common group (9) to
be ergodic is stronger than the target and fails as a universal structural
principle in homoclinically trivial special systems.

Concrete audits used here are: arbitrary positive and negative separated
times; Bernoulli finite-coordinate and sparse infinite-coordinate flips;
singular graph joinings; countable cocycles in the orbit full group;
Rokhlin-tower level permutations; finite partition fiber matching;
zero-entropy bilaterally deterministic codings; a zero-entropy example with
ergodic strong homoclinic group; mixing rank-one systems with trivial weakly
homoclinic group; and transformations with trivial centralizer.  None
supplies the unrestricted missing invariance without an additional
hypothesis.

**Status.**  The fixed homoclinic/full-group route is blocked at the exact
sequence-specific invariance in (32).  Reopen it only with a new construction
of non-orbit, fixed automorphisms satisfying prescribed individual
homoclinicity, or with an origin-specific identity which proves (32) without
assuming an ergodic homoclinic group.  Weak/Cesaro averaging, ordinary tower
permutations, and finite-fiber matching alone are exhausted by the exact
countertests above.
