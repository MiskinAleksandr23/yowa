# R-224 — Minimal failure, deletion martingales, and moving finite partitions

## Verdict

No proof of the unrestricted multiple-mixing assertion is obtained.  The
minimal-failed-order argument has an exact pointwise reduction, but its
residue is a pure highest-order conditional interaction in a nontrivial
one-sided tail factor.  Strong mixing does not make that tail trivial and
does not give uniform mixing against the tuple-dependent atoms.  The first
statement that would eliminate the residue is equivalent to the desired
induction step on finite partitions.  Tail triviality is a stronger
sufficient statement and is false for zero-entropy mixing generators.

The useful output is:

1. a fully normalized minimal-failure lemma for arbitrary signed integer
   tuples;
2. an exact deletion-martingale formula: every proper remote coalition has
   vanishing prediction, while the complete coalition has prediction bounded
   away from zero;
3. a pointwise reverse-martingale estimate, with no Cesaro or density-one
   loss, localizing the complete-coalition residue in one fixed remote-past
   tail;
4. a finite-simplex/Hoeffding description of every cluster law;
5. exact noisy-parity, Bernoulli-joining, zero-entropy, and rank-one stress
   tests separating static pairwise-independent joinings from separated
   off-diagonal limits of one generator.

## 1. Conventions and the target quantifiers

Let `(X,F,mu,T)` be an invertible probability-preserving system and put

`U^n f = f o T^n`,  `n in Z`.

For `r>=2`, write `(M_r)` for the following assertion: for every bounded
`f_1,...,f_r` and every integer array `t_1(k),...,t_r(k)` satisfying

`D_k := min_(i!=j) |t_i(k)-t_j(k)| -> infinity`,                         (1.1)

one has

`int product_(i=1)^r U^(t_i(k)) f_i dmu -> product_(i=1)^r int f_i dmu`. (1.2)

Strong mixing is `(M_2)`.  Invertibility makes positive and negative
two-point separations equivalent.  Common translation is harmless:

`int product_i U^(t_i)f_i dmu
 = int product_i U^(t_i-a)f_i dmu`                                      (1.3)

for every integer `a`.

## 2. Minimal failure with correct ordering and centering

### Lemma 2.1 (normalized least failed order)

Assume `(M_s)` for `2<=s<q` and that `(M_q)` fails.  Then there are measurable
sets `A_1,...,A_q`, centered functions

`f_i = 1_(A_i)-mu(A_i)`,                                                 (2.1)

a number `eta>0`, and, after relabeling the functions once and passing to a
subsequence, integers

`s_1(k)<...<s_(q-1)(k)<s_q(k)=0`                                        (2.2)

such that

`min_(i!=j)|s_i(k)-s_j(k)| -> infinity`                                 (2.3)

and

`c_k := int product_(i=1)^q U^(s_i(k))f_i dmu >= eta`                   (2.4)

for every `k`.

#### Proof

Failure on rectangles gives fixed `A_i`, a separated tuple sequence, and a
subsequence on which the rectangle discrepancy has absolute value at least
some `2 eta>0`.  There are only `q!` orderings of the labeled times, so take a
further subsequence with one ordering.  Relabel once, subtract the largest
time using (1.3), and obtain (2.2)--(2.3).

Expand `1_(A_i)=mu(A_i)+f_i`.  Every nonempty proper term in the expansion
contains `s<q` centered functions at pairwise-separated times and tends to
zero by `(M_s)`; singleton terms are already zero.  There are only `2^q-2`
such terms, so no uniformity exchange is involved.  The rectangle
discrepancy is therefore

`int product_i U^(s_i(k))f_i dmu + o(1)`.

Take a further subsequence with fixed sign and, if necessary, replace one
`f_i` by its negative.  Shrinking `eta` proves (2.4).  This use of a
subsequence is a contradiction normalization: any failure of ordinary
convergence supplies such a bad subsequence.  It is not a density-one or
good-subsequence conclusion.  QED

## 3. Finite partitions and the exact deletion martingale

Let `alpha_i={A_i,A_i^c}` and, for `J subseteq {1,...,q-1}`, define

`G_(J,k) = join_(i in J) U^(s_i(k)) sigma(alpha_i)`,                      (3.1)

`G_k = G_({1,...,q-1},k)`,                                               (3.2)

`F_k = product_(i=1)^(q-1) U^(s_i(k))f_i`.                              (3.3)

Every `G_k` has at most `2^(q-1)` atoms, independently of `k`, but the atoms
themselves move with the whole tuple.

### Lemma 3.1 (complete prediction survives)

For every `k`,

`||E(f_q|G_k)||_1 >= c_k >= eta`.                                       (3.4)

#### Proof

The function `F_k` is `G_k`-measurable and `||F_k||_infinity<=1`.  Hence

`c_k = int F_k E(f_q|G_k)dmu`

and (3.4) follows by Holder.  QED

### Lemma 3.2 (every proper prediction vanishes)

For every fixed proper `J subsetneq {1,...,q-1}`,

`||E(f_q|G_(J,k))||_1 -> 0`.                                            (3.5)

#### Proof

Index the atoms of `alpha_i` by `A_(i,a)`.  The nonnull atoms of `G_(J,k)`
have the form

`B_(a,k)=intersection_(i in J) U^(s_i(k)) A_(i,a_i)`.

For a finite partition `beta`, the denominator-free identity

`||E(f|beta)||_1 = sum_(B in beta) |int_B f dmu|`                        (3.6)

holds, including zero-measure atoms.  Thus the left side of (3.5) equals

`sum_a |int f_q product_(i in J)U^(s_i(k))1_(A_(i,a_i)) dmu|`.           (3.7)

If `J` is empty, the expression is exactly `|int f_q|=0`.  Otherwise each
summand is a correlation of `2<=|J|+1<=q-1` fixed functions at separated
times.  Since `int f_q=0`, `(M_(|J|+1))` makes it tend to zero.  The number of
summands is fixed, so the sum tends to zero.  QED

### Corollary 3.3 (pure final martingale jump)

Put `H_k=E(f_q|G_k)`.  Then

`||H_k||_1>=eta`,                                                        (3.8)

while, for every proper `J`,

`E(H_k|G_(J,k))=E(f_q|G_(J,k)) -> 0 in L^1`.                            (3.9)

The equality is the tower property.  Therefore deleting any one or more of
the remote coordinates destroys the prediction, but adding the final remote
coordinate creates a nonvanishing martingale increment.  Minimality does not
bound that increment; it says only that all its lower faces vanish.

The orthogonal-projection identity gives the additional exact energy ledger

`int f_q H_k dmu=||H_k||_2^2>=||H_k||_1^2>=eta^2`.                      (3.10)

After a subsequence, let `H_k` converge weakly in `L^2` to `H` and let
`||H_k||_2^2->e`.  Since `G_k subseteq P_(D_k)(alpha)` for the tail algebras
defined below,

`H in L^2(P_infinity(alpha))`,

`e=int f_q H dmu=int E(f_q|P_infinity(alpha))H dmu>=eta^2`,              (3.11)

while weak lower semicontinuity gives only

`||H||_2^2<=e`.                                                         (3.12)

There is no justified equality in (3.12), hence no strong compactness of the
moving predictors.  Convex-block convergence to `H` does not restore
pointwise control of the individual `H_k`.

## 4. Finite-law cluster and highest Hoeffding sector

The same obstruction can be recorded without conditional expectations.
Let `X_(i,k)` be the atom label of `U^(s_i(k))alpha_i` for `i<q`, and let
`X_(q,k)` be the atom label of `alpha_q` at time zero.  Let `nu_k` be their
joint law on the fixed finite product alphabet, and let `p_i` be the fixed
one-coordinate law.

### Lemma 4.1 (proper-product cluster law)

After a subsequence, `nu_k -> nu` in the finite simplex, where

`nu_J = tensor_(i in J)p_i` for every proper `J subsetneq {1,...,q}`,     (4.1)

but `nu != tensor_i p_i`.

#### Proof

Finite-simplex compactness gives a cluster law.  For each proper `J` with
`2<=|J|<q`, every atom probability of `nu_(k,J)` is an order-`|J|` separated
correlation, so `(M_|J|)` gives (4.1), atom by atom.  Empty and singleton
marginals are automatic.  The selected rectangle discrepancy in Lemma 2.1
keeps the full law nonproduct.  QED

Discard null letters.  With `p=tensor_i p_i`, define

`kappa = dnu/dp - 1`.                                                    (4.2)

Then (4.1) is exactly

`E_p(kappa | X_J)=0` for every proper `J subsetneq {1,...,q}`.            (4.3)

Consequently

`kappa in tensor_(i=1)^q L^2_0(p_i)`,                                   (4.4)

the highest Hoeffding component.  For binary alphabets each centered
one-coordinate space is one-dimensional.  If `phi_i` is its normalized
centered basis, then

`kappa(x_1,...,x_q)=rho product_i phi_i(x_i)`                            (4.5)

for one nonzero `rho`, subject only to positivity of `1+kappa`.  Thus the
finite limiting law is not made smaller by deletion induction; it is exactly
the component invisible on every proper face.

## 5. The pointwise reverse-martingale estimate

Fix the finite partition

`alpha = join_(i=1)^q alpha_i`                                           (5.1)

and its remote-past algebras

`P_N(alpha)=join_(m>=N) U^(-m)sigma(alpha)`,

`P_infinity(alpha)=intersection_(N>=0)P_N(alpha)`.                       (5.2)

Let

`h=E(f_q|P_infinity(alpha))`.                                            (5.3)

If `D_k` is the minimum separation in (2.3), then every `s_i(k)`, `i<q`, is
at most `-D_k`; hence

`G_k subseteq P_(D_k)(alpha)`.                                          (5.4)

### Lemma 5.1 (exact tail replacement)

For the correlations in Lemma 2.1,

`|c_k-int h F_k dmu|
 <= ||E(f_q|P_(D_k)(alpha))-h||_1 -> 0`.                                (5.5)

More generally,

`||E(f_q|G_k)-E(h|G_k)||_2
 <= ||E(f_q|P_(D_k)(alpha))-h||_2 -> 0`.                                (5.6)

#### Proof

Reverse-martingale convergence gives

`E(f_q|P_N(alpha)) -> h` in `L^2`, hence also in `L^1`.  By (5.4),

`c_k=int E(f_q|P_(D_k))F_k dmu`.

Also `h` is `P_(D_k)`-measurable and `||F_k||_infinity<=1`, which proves
(5.5).  For (5.6), conditional expectation from the larger algebra
`P_(D_k)` to `G_k` is an `L^2` contraction, and

`E(f_q-h|P_(D_k))=E(f_q|P_(D_k))-h`.

QED

This is an ordinary pointwise estimate in the actual gap `D_k`.  No
averaging, density-one thinning, or tuple-dependent martingale limit occurs.

### Corollary 5.2 (what failure really forces)

In a least-order failure,

`h != 0`, and in fact `||h||_1>=eta`.                                   (5.7)

Indeed (5.5), (2.4), and `||F_k||_infinity<=1` give
`liminf_k |int hF_k|>=eta`.

There is also a tail witness on the predictor side.  After a subsequence,
`F_k` converges weakly in `L^2` to some `g`.  For each fixed `N`, all late
`F_k` lie in the weakly closed subspace `L^2(P_N(alpha))`; hence

`g in intersection_N L^2(P_N(alpha))=L^2(P_infinity(alpha))`.            (5.8)

Moreover `(M_(q-1))` and centering give `int g=0`, while

`int f_q g dmu = lim_k c_k !=0`.                                        (5.9)

The algebra `P_infinity(alpha)` is invariant as a sigma-algebra because
`U^(-1)P_N=P_(N+1)`.  This creates no ergodicity contradiction: invariance of
a factor algebra means that `T` permutes its events, not that every event in
it is individually invariant.  A factor of a strongly mixing system can be
nontrivial and strongly mixing in its own right.

### Theorem 5.3 (tail-orthogonality criterion, pointwise)

Let `alpha` be finite and let `f_1,...,f_r` be bounded,
`sigma(alpha)`-measurable, centered functions.  Suppose that

`E(f_j|P_infinity(alpha))=0` for every `j`.                              (5.10)

Then for every arbitrary integer tuple array satisfying (1.1),

`int product_(i=1)^r U^(t_i(k))f_i dmu ->0`.                             (5.11)

#### Proof

If (5.11) fails, take a bad subsequence and then a finite-permutation
subsequence on which the label `j` of the largest time is fixed.  Translate
that largest time to zero.  The product `F_k` of all other coordinates is
`P_(D_k)(alpha)`-measurable.  Therefore

`|int f_jF_k dmu|
 <= (product_(i!=j)||f_i||_infinity)
    ||E(f_j|P_(D_k)(alpha))||_1 ->0`                                    (5.12)

by (5.10) and reverse-martingale convergence, a contradiction.  QED

If `P_infinity(alpha)` is trivial, (5.10) holds for every centered
`alpha`-observable, and expansion into centered parts gives factorization
for all bounded `alpha`-observables and all finite orders.

### Corollary 5.4 (standard K-case, including approximation audit)

If the system has a countable generating partition `gamma` with trivial
remote-past tail, then it is mixing of all finite orders.

#### Proof

First take bounded cylinder functions.  They are measurable with respect to
a finite partition `alpha` subordinate to a finite window
`join_(|l|<=L)U^l gamma`.  For every `N>L`,

`P_N(alpha) subseteq P_(N-L)(gamma)`,                                   (5.13)

so `P_infinity(alpha)` is trivial and Theorem 5.3 applies.  General bounded
functions are approximated in `L^1` by bounded cylinder functions.  For
functions bounded by one, the telescoping estimate

`|int product_i U^(t_i)f_i - int product_i U^(t_i)g_i|
 <= sum_i ||f_i-g_i||_1`                                                 (5.14)

is uniform in every signed tuple.  The same bound applies to the products of
means.  Approximate first, then let the tuple gaps tend to infinity.  QED

This conditional theorem is not a proof for strongly mixing systems:
strong mixing does not imply the tail premise.

## 6. Zero entropy makes the tail envelope maximal

### Lemma 6.1 (zero-entropy finite generator)

Let `alpha` be a finite generating partition and assume `h(T,alpha)=0`.
Then

`P_N(alpha)=F` modulo null sets for every `N>=0`; in particular
`P_infinity(alpha)=F`.                                                   (6.1)

#### Proof

Let `P_0=join_(m>=0)U^(-m)alpha` and `P_1=join_(m>=1)U^(-m)alpha`.  The
entropy-rate formula gives

`H(alpha|P_1)=h(T,alpha)=0`,                                             (6.2)

so `alpha subseteq P_1` modulo null sets and hence `P_0=P_1`.  Applying
`U^(-N)` gives `P_N=P_(N+1)` for every `N`.  Thus `P_0=P_infinity` and
`U^(-1)P_0=P_0`.  Since `T` is invertible, `P_0` is invariant as a sigma
algebra.  It contains `alpha`, so it contains every `U^n alpha`; generation
then gives `P_0=F`.  QED

Therefore the reverse-martingale estimate becomes the tautology
`E(f|P_N)=f` for a zero-entropy generator.  Mixing zero-entropy systems, in
particular the standard mixing rank-one stress class with a finite generator,
are fully compatible with this maximal remote-past reconstruction.  This is
a stress against the martingale mechanism, not an off-diagonal
multiple-mixing counterexample.

## 7. Why data-dependent finite sigma-algebras do not close the induction

### 7.1 Bounded atom count is not compactness

Although each `G_k` has at most `2^(q-1)` atoms, the collection of such
partitions need not be precompact in the Rokhlin metric or in `L^2`.  Taking

`K_N=join_(k:D_k>=N)G_k`                                                 (7.1)

does make a decreasing family, but it joins all moving decoders and can be
the full sigma-algebra.  Reverse martingales then converge to
`intersection_N K_N`, which failure itself forces to contain a nontrivial
predictive component.  Replacing the individual `G_k` by (7.1) loses the
bounded atom count.

The sign table of `E(f_q|G_k)` takes only finitely many possible patterns, so
one may stabilize that table along a subsequence.  This does not stabilize
the atoms

`intersection_i U^(s_i(k))A_(i,a_i)`,                                   (7.2)

and hence supplies no fixed event to which strong mixing applies.

### 7.2 Strong mixing is not uniform over moving tests

On `L^2_0`, for every nonzero fixed `f` and every integer `n`,

`sup_(||g||_2<=1) |<f,U^n g>| = ||f||_2`,                               (7.3)

because `g=U^(-n)f/||f||_2` attains the upper bound.  Strong mixing says
`<f,U^n g>->0` for each fixed `g`; it never gives the operator-norm
uniformity in (7.3).  In the proposed induction, an atom or decoder built
from the other `q-1` sites is exactly such a tuple-dependent test.

Likewise, weak convergence `F_k weakly -> g` does not imply

`U^(-s_j(k))(F_k-g) weakly ->0`,                                        (7.4)

because testing (7.4) against a fixed vector tests `F_k-g` against a moving
vector.  Translating one remote coordinate to the origin in order to delete
it therefore destroys the only fixed-test weak convergence available.

### 7.3 The exact unresolved assertion

For fixed finite partitions `alpha_1,...,alpha_q`, the assertion

`||E(f_q | join_(i<q)U^(s_i(k))alpha_i)||_1 ->0`                         (7.5)

for every centered `alpha_q`-simple `f_q` and every pairwise-separated
negative tuple is equivalent, after summing the finite atom formula (3.6),
to total-variation convergence of the associated `q`-coordinate finite law
to product.  Required for all finite partitions, (7.5) is exactly `(M_q)`.
Thus (7.5) is not a weaker martingale lemma furnished by `(M_s)`, `s<q`; it
is the desired induction conclusion in conditional-expectation notation.

The alternative assertion

`P_infinity(alpha) is trivial for every finite alpha`                    (7.6)

is stronger than needed and false by Lemma 6.1.  A compactness assertion for
the normalized moving predictors would also be stronger than the available
hypotheses; no such compactness follows from finite alphabet or atom count.

## 8. Noisy-parity/XOR stress

### 8.1 Exact finite law

Let `X_1,...,X_(q-1)` be independent fair signs.  Let `N` be an independent
sign with `E N=rho`, where `0<|rho|<=1`, and put

`Y=N product_(i=1)^(q-1)X_i`.                                           (8.1)

Then, for every proper `J subsetneq {1,...,q-1}`,

`E(Y|X_j:j in J)=0`,                                                     (8.2)

whereas

`E(Y|X_1,...,X_(q-1))=rho product_i X_i`,                               (8.3)

`||E(Y|X_1,...,X_(q-1))||_1=|rho|`,                                    (8.4)

and

`E(Y product_i X_i)=rho`.                                                (8.5)

The joint mass function is

`P(X=x,Y=y)=2^(-q)(1+rho y product_i x_i)`;                              (8.6)

equivalently, its Radon--Nikodym density relative to the uniform product law
is `1+rho y product_i x_i`.

Every proper marginal is product.  Equations (8.2)--(8.4) satisfy the exact
deletion-martingale conclusions (3.8)--(3.9), with a nonzero final jump.
Therefore those conclusions alone cannot imply order reduction.

### 8.2 It is an invariant Bernoulli self-joining, but not an off-diagonal
cluster of the Bernoulli generator

Let each `X_i=(X_(i,n))_(n in Z)` be an independent fair Bernoulli process,
let `N=(N_n)` be iid with `E N_n=rho`, and set

`Y_n=N_n product_i X_(i,n)`.                                             (8.7)

Then every coordinate process `X_i` and `Y` is the fair Bernoulli shift.
Their joint law `lambda_rho` is invariant under the diagonal shift, every
proper coordinate marginal is product, and

`int y_0 product_i x_(i,0) dlambda_rho=rho`.                             (8.8)

Thus even a Bernoulli automorphism has nonproduct, all-proper-marginal-product
self-joinings.

However `lambda_rho` cannot be a separated off-diagonal limit of powers of
that Bernoulli generator.  For cylinder functions supported on finite
coordinate sets `K_i`, the functions `U^(t_i)f_i` depend on disjoint iid
coordinates once all `|t_i-t_j|` exceed
`max_(i,j) diam(K_i union K_j)`.  Their joint integral is then exactly the
product.  Approximation by cylinders and (5.14) proves convergence for all
measurable bounded functions.  Hence every separated off-diagonal Bernoulli
joining tends to product, while `lambda_rho` is nonproduct.

This distinguishes two claims that a martingale proof must not conflate:

* diagonal invariance plus all proper product marginals allows noisy parity;
* being a separated graph/off-diagonal limit of powers of one specified
  mixing generator is strictly stronger.

### 8.3 Arbitrary pairwise-independent joinings

For a fixed `T`, define the separated off-diagonal cluster class

`O_q(T)= {weak cluster points of
 (x -> (T^(t_1(k))x,...,T^(t_q(k))x))_*mu with D_k->infinity}`.           (8.9)

A least-order failure gives a nonproduct member of `O_q(T)` whose every
proper marginal is product.  An arbitrary pairwise-independent invariant
self-joining need not belong to `O_q(T)`; `lambda_rho` for the Bernoulli
shift is the explicit example.  Conversely, proving that a nonproduct XOR
joining lies in `O_q(T)` for some strongly mixing `Z`-generator would already
produce the sought counterexample to multiple mixing.  It cannot be used as
a known dynamical stress.  Static self-joinings test only arguments that have
discarded the graph-origin tag.

## 9. Rank-one and tower stress

For a zero-entropy mixing rank-one automorphism, choose a finite generating
partition.  Lemma 6.1 gives `P_N=F` at every cutoff.  Thus:

1. present observables can have arbitrarily accurate reconstructions in
   successively more remote past blocks;
2. the reconstruction length and the mixing threshold can both grow with
   the tuple;
3. qualitative strong mixing gives no common bound relating those two
   growth rates;
4. the constant atom count of one sparse coalition does not control the
   tower complexity of its moving atoms.

This class therefore invalidates the inference “remote-past measurable plus
strong mixing implies constant.”  It does not supply a failed separated
off-diagonal limit.  Any rank-one-specific tower theorem proving multiple
mixing uses information absent from the reverse-martingale envelope and
cannot be silently imported as a consequence of strong mixing alone.

## 10. Approximation and uniformity ledger

1. **Signed times.**  The largest time is translated to zero only after a
   finite-permutation subsequence fixes its label.  All other times are then
   negative by at least the actual minimum gap `D_k`.

2. **Centering.**  Only finitely many proper-subset terms occur.  Each uses a
   previously assumed mixing order; no supremum over subsets or shapes is
   taken.

3. **Finite partitions.**  Formula (3.6) avoids division by small atom
   probabilities.  The atom count is fixed before `k->infinity`.

4. **Martingale direction.**  `P_N` decreases as `N` increases, and all
   remote predictors lie in `P_(D_k)`.  Reverse-martingale convergence is
   applied to the one fixed `f_q` and the one fixed partition `alpha`.

5. **Weak limits.**  Weak compactness is used only after a bad subsequence is
   fixed.  No norm convergence of `F_k`, its translates, or its conditional
   expectations onto moving algebras is claimed.

6. **Cylinder approximation.**  The `L^1` telescoping bound (5.14) is uniform
   in every tuple, so the approximation scale is fixed before the tuple
   limit.  No growing cylinder is inserted into a use of mixing.

7. **No Cesaro substitution.**  Banach--Saks, Mazur convexification, or a
   density-one conclusion would control averages or convex blocks, not each
   prescribed correlation `c_k`.  Nothing in Sections 2--7 upgrades such a
   conclusion to (1.2).

8. **No static-joining substitution.**  The finite cluster law in Section 4
   retains only proper marginals and the top Hoeffding coefficient.  The
   Bernoulli construction in Section 8 proves that those static data do not
   characterize `O_q(T)`.

## 11. Strength classification and exact gap

The strongest unconditional conclusion from a least-order failure is the
pointwise asymptotic identity

`int f_q F_k dmu
 = int E(f_q|P_infinity(alpha)) F_k dmu + o(1)`,                  (11.1)

together with the pure-deletion identities

`||E(f_q|G_k)||_1>=eta`,

`||E(f_q|G_(J,k))||_1->0` for every proper `J`.                           (11.2)

These are strictly weaker than the target.  The noisy-parity law satisfies
the whole finite conditional package, and zero-entropy mixing generators
make the tail projection in (11.1) completely nontrivial.

The first missing pointwise assertion is any one of the equivalent
finite-partition forms:

`E(f_q|G_k)->0 in L^1`,                                                   (11.3)

`nu_k->tensor_i p_i in total variation`,                                 (11.4)

or vanishing of every fixed full `q`-atom correlation along the arbitrary
separated tuple.  Required for all finite partitions, these statements are
exactly the induction step `(M_2)+...+(M_(q-1)) => (M_q)`.  They are not a
strictly weaker martingale lemma.

The stronger shortcut `P_infinity(alpha)` trivial is valid for K generators
and gives a complete pointwise all-orders proof by Theorem 5.3 and Corollary
5.4, but it is false under strong mixing alone.  A successful continuation
must use a new origin-sensitive fact about the moving sparse products
`F_k` inside the nontrivial tail—something not shared by arbitrary
highest-Hoeffding self-joinings and not reducible to uniform mixing over a
moving family.

Accordingly, R-224 is completed as a sharp obstruction audit, not as a proof
of the unrestricted Rokhlin multiple-mixing assertion.
