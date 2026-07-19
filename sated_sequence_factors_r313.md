# R-313 — Sated extensions, sparse-sequence isotropy, and the missing characteristic formula

## 0. Exact outcome

Fix a least possibly failed order `r=s+1>=3`, a mixing automorphism `T`,
and one normalized pairwise-separated row

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| ->infinity.                 (0.1)
```

Let `lambda_m` be the corresponding off-diagonal graph joinings and let
`lambda` be a nonproduct ordinary cluster.  Every proper marginal of
`lambda` is product by the least-order hypothesis.

This note tests whether sated or pleasant extensions and idempotent-class
characteristic factors can force `lambda` to be product.  The exact outcome
is as follows.

1. The standard sated-extension theorem is available with its usual exact
   quantifiers: for any countable family of idempotent classes there is a
   countably generated extension sated for all of them.  Satedness gives an
   extension/base relative-independence identity.  It does **not** by itself
   give relative independence among the `r` coordinates of an ordinary
   sparse off-diagonal cluster.
2. An arbitrary extension of a mixing system need not be mixing.  Factors
   and inverse limits preserve every already established fixed mixing order,
   but the energy-increment construction of a sated extension uses arbitrary
   extensions and supplies no mixing-order preservation.  Restricting the
   construction to mixing extensions gives only “sated against mixing
   extensions,” which is too weak for the usual pleasant-extension
   argument.
3. Bad correlations lift through every extension with the **same fixed
   observables** and at every finite stage:

   ```text
   int product_i f_i o pi o S^(p_i(m)) dnu
     =int product_i f_i o T^(p_i(m)) dmu.             (0.2)
   ```

   Hence satedization cannot erase a bad cluster; it can only hope to expose
   a characteristic factor for it.
4. For a single mixing `Z`-action, every ordinary nonzero-subgroup isotropy
   factor is trivial.  More strongly, the base is already sated relative to
   every class of `T^k`-invariant systems and relative to compact systems.
   For each escaping difference sequence
   `q_ij(m)=p_i(m)-p_j(m)`, the base is also relatively orthogonal in every
   extension to the `q_ij`-rigid and `q_ij`-compact sectors.  Thus individual
   pair-isotropy satedness adds no new factor.
5. The relevant pleasant factor would be a **join** of several pair-isotropy
   factors.  Orthogonality to each factor separately does not imply
   orthogonality to their join; an XOR variable is the finite probability
   model of this synergy.  A countable sated extension can enforce
   extension/base independence from that join class, but no theorem makes
   the sparse cluster characteristic over it.
6. Encoding the arbitrary row by the free abelian group

   ```text
   G=direct_sum_(m>=1) Z e_m,
   phi_i(e_m)=p_i(m)                                  (0.3)
   ```

   creates legitimate fixed isotropy subgroups.  However the sampled points
   `e_m` are not a Folner sequence.  Cesaro characteristic-factor theorems
   on `G` therefore say nothing about the ordinary limit along `e_m`.
7. The first missing step in a pleasant proof is explicit.  View
   `(X^r,lambda,T^(times r))` as an extension of coordinate `i`.  To invoke
   satedness, one must prove that the complementary response belongs to the
   proposed isotropy class.  Cesaro proofs obtain this invariance from the
   averaging action.  An ordinary graph cluster has only common diagonal
   invariance, and its response may be a zero-entropy weakly mixing synergy
   factor.  No isotropy conclusion follows.
8. A sequence-specific inverse-limit satedization can retain the graph
   provenance and the fixed bad observables by nested subsequences.  What it
   does not retain is a uniform characteristic estimate: static projection
   energies do not control the moving graph correlations.  Defining the
   class from the actual response factor makes the construction tautological.
9. The Ledrappier `Z^2` action is the sharp stress permitted here.  It is
   mixing, its nonzero-direction isotropy factors are trivial, but

   ```text
   int f . f o S^(2^n e_1) . f o S^(2^n e_2) dmu=1   (0.4)
   ```

   for every `n`.  Thus sparse ordinary correlations are not characterized
   by isotropy factors even in a mixing algebraic action.  R-284's fully
   divisible `Q^s direct sum Z` parity action adds coherent roots and the
   same conclusion.

The strongest rigorous conclusion is therefore a no-go with a precise
frontier.  Ordinary satedness can make lifted base functions orthogonal to
extension isotropy factors.  To finish the conjecture one would additionally
need, for the particular same-sequence graph cluster, the formula

```text
int product_i f_i d lambda
 =int product_i E(f_i|xi_i) d lambda                 (0.5)
```

with `xi_i` built from proper/isotropy factors.  For trivial `xi_i`, (0.5)
is exactly the desired multiple-mixing conclusion.  Satedness does not
prove (0.5), and sparse group-action examples show that no general
pointwise-sequence version of such a theorem is valid.

---

## 1. Satedness with exact types and quantifiers

### 1.1 Idempotent classes

An idempotent class `C` of probability-preserving `G`-systems contains the
trivial system and is closed under measure-theoretic isomorphism, joinings,
and inverse limits.  Every standard system `X` has a maximal `C`-factor,
denoted

```text
zeta_C^X:X->X_C.                                     (1.1)
```

Let `pi:Y->X` be an extension.  The system `X` is `C`-sated if for every
such extension and every `f in L2(X)`,

```text
E_Y(f o pi | zeta_C^Y)
 =E_X(f|zeta_C^X) o pi.                              (1.2)
```

Equivalently, the factor maps `pi` and `zeta_C^Y` are relatively independent
over their common factor `zeta_C^X o pi`.  In scalar form, for every
`g in L-infinity(zeta_C^Y)`,

```text
int (f o pi)g dnu
 =int (E_X(f|zeta_C^X) o pi)g dnu.                   (1.3)
```

The common factor in (1.2) is a factor of the **base coordinate**.  This is
not yet a statement about several coordinate factors in a self-joining.

### 1.2 Countable sated-extension theorem

For every standard probability-preserving system and every countable list
`C_1,C_2,...` of idempotent classes, there is a standard extension which is
`C_j`-sated for every `j`.

The exact energy construction is worth recording.  Choose dense bounded
functions `(f_n)` and schedule every pair `(C_j,f_n)` infinitely often.  If
`pi:Y->X`, define

```text
E_(C,f)(Y|X)=||E_Y(f o pi|zeta_C^Y)||_2^2.           (1.4)
```

At stage `N`, choose a further extension whose energy is within `2^(-N)` of
the supremum over all further extensions for the scheduled pair.  Take the
inverse limit.  Martingale convergence makes every scheduled energy converge.
If the limit were not `C_j`-sated, one further extension and one dense test
would increase the relevant energy by a fixed amount, contradicting the
near-maximal stage chosen later in the schedule.

This theorem has no time-sequence hypothesis and no characteristic-factor
conclusion.  It is a static extension theorem.

### 1.3 What pleasantness would additionally require

Let `rho` be an `r`-fold self-joining of a system `Y`, and let
`xi_i` be factors of its coordinate systems.  The characteristic replacement
formula is

```text
int product_i h_i(y_i)d rho
 =int product_i E_Y(h_i|xi_i)(y_i)d rho              (1.5)
```

for every bounded `h_i`.  Formula (1.5) follows from a suitable family of
coordinate relative-independence statements, but it does not follow from
(1.2): the latter has one extension map and one `C`-factor, whereas (1.5)
compares `r` different coordinate algebras inside `rho`.

In pleasant-extension theorems for nonconventional **Cesaro averages**, a
van der Corput/mean-ergodic argument first proves that a complementary
coordinate response is invariant under a fixed subgroup.  Satedness then
converts that invariance into (1.5).  The averaging step, not the definition
of satedness, creates the characteristic factor.

---

## 2. Mixing under factors, extensions, and inverse limits

### Proposition 2.1 (direction ledger)

Let `pi:(Y,nu,S)->(X,mu,T)` be a probability-preserving extension.

1. If `S` is mixing of order `k`, then its factor `T` is mixing of order
   `k`.
2. A mixing base can have a nonmixing extension.
3. An inverse limit of systems all mixing of one fixed order `k` is mixing
   of order `k`.
4. Every correlation of fixed base observables lifts exactly:

   ```text
   int product_(i<k) (f_i o pi)(S^(n_i)y)dnu
    =int product_(i<k) f_i(T^(n_i)x)dmu.              (2.1)
   ```

#### Proof

Items 1 and 4 follow by pulling measurable sets or functions through `pi`.
For item 2, take `Y=X times K` and `S=T times R`, where `R` is a nontrivial
compact rotation (or the identity).  A function of `K` has nondecaying
correlations.

For item 3, approximate each bounded inverse-limit observable in `L2` by an
observable from one common finite stage.  The multilinear correlation error
is bounded uniformly in all times by the sum of the `L2` approximation
errors times the other `L-infinity` norms.  Apply order-`k` mixing at that
fixed stage and then send the approximation error to zero.  QED.

The ordinary sated construction in Section 1 chooses arbitrary extensions,
so Proposition 2.1 gives no mixing conclusion for it.  One may run the
energy construction with the supremum restricted to extensions already
mixing through order `k`; Proposition 2.1(3) then keeps that order in the
inverse limit.  The result is only

```text
sated relative to further order-k-mixing extensions. (2.2)
```

The auxiliary relative products and Furstenberg self-joinings used to prove
pleasantness need not be mixing through order `k`, so (2.2) is insufficient
for the usual argument.

### Corollary 2.2 (a bad correlation survives every satedization)

If fixed bounded `f_0,...,f_s` witness a nonproduct cluster along (0.1),
then their lifts through any extension witness exactly the same defect along
the same rows.  This remains true after an inverse-limit extension.

No change of extension can remove the defect without changing the
observables or replacing the graph sequence.

---

## 3. Ordinary `Z`-isotropy classes are already exhausted by mixing

### 3.1 Fixed subgroups

For a nonzero `k in Z`, let `C_k` be the idempotent class of systems on
which `S^k=id`.  Its maximal factor in a system `Y` is

```text
I_k^Y={A:S^(-k)A=A mod 0}.                            (3.1)
```

### Proposition 3.1 (a mixing `Z`-system is `C_k`-sated)

If `T` is mixing and `pi:Y->X` is any extension, then

```text
E_Y(f o pi|I_k^Y)=int f dmu                           (3.2)
```

for every `f in L2(X)`.  In particular `I_k^X` is trivial and `X` is
`C_k`-sated without passing to an extension.

#### Proof

For centered `f` and `g in L2(I_k^Y)`,

```text
<f o pi,g>
 =<(f o T^(kn)) o pi,g>                              (3.3)
```

for every integer `n`.  As `|n|->infinity`, mixing makes
`f o T^(kn)->0` weakly in `L2(X)`.  Hence (3.3) is zero.  QED.

The same proof handles every nonzero finite-index subgroup of `Z`.

### 3.2 Compact factors in arbitrary extensions

### Proposition 3.2 (mixing bases are compact-sated)

Let `K^Y` be the maximal compact factor of an arbitrary extension `Y` of a
mixing system `X`.  Then

```text
E_Y(f o pi|K^Y)=int f dmu.                            (3.4)
```

#### Proof

For centered `f` and a compact vector `g`, choose `n_l->infinity` so that
`S^(n_l)g` converges strongly.  Since

```text
<f o pi,g>=<(f o T^(n_l)) o pi,S^(n_l)g>,            (3.5)
```

the weak convergence of the first factor to zero and strong convergence of
the second give zero.  Compact vectors are dense in `L2(K^Y)`.  QED.

Thus adjoining finite, profinite, Kronecker, or compact phase factors cannot
reveal a hidden component of a fixed centered base observable.  It can only
make the extension nonmixing.

---

## 4. Sequence-specific rigidity factors

Fix an escaping integer sequence `q=(q_m)`.  In a system `(Y,S)`, define

```text
I_q^Y={g in L2(Y):||g o S^(q_m)-g||_2->0}.           (4.1)
```

The bounded members of (4.1) form a conjugation-closed algebra, and
truncation shows that (4.1) is `L2` of a completed factor.  The class of
systems for which this factor is the whole system is closed under joinings
and inverse limits, hence is an idempotent sequence-specific class.

One may similarly consider the Hilbert sector

```text
K_q^Y={g:{g o S^(q_m):m>=1} has precompact L2 closure}. (4.2)
```

Only its orthogonality property is needed below.

### Proposition 4.1 (sequence-rigid and sequence-compact orthogonality)

If `T` is mixing, `|q_m|->infinity`, and `pi:Y->X` is any extension, then

```text
E_Y(f o pi|I_q^Y)=int f dmu                           (4.3)
```

for every `f in L2(X)`.  A centered lifted `f` is also orthogonal to every
vector in `K_q^Y`.

#### Proof

For centered `f` and `g in I_q^Y`, invariance of the inner product gives

```text
<f o pi,g>
 =<(f o T^(q_m)) o pi,g o S^(q_m)>.                  (4.4)
```

The first factor converges weakly to zero and the second converges strongly
to `g`, proving (4.3).  If `g in K_q^Y`, pass to a subsequence on which the
second factor converges strongly and repeat the argument.  QED.

Apply this to every pair difference

```text
q_ij(m)=p_i(m)-p_j(m).                                (4.5)
```

All individual sequence-isotropy sectors are trivial on the base and are
relatively orthogonal to lifted base observables in every extension.

### 4.2 The join-synergy obstruction

The pleasant factor suggested by pairwise arguments has the form

```text
xi_i=join_(j!=i) I_(q_ij).                            (4.6)
```

Proposition 4.1 controls each member separately, not their join.  There is
no single sequence under which an arbitrary product of functions from the
different factors in (4.6) is rigid or compact.

The finite model is exact: let `A,B` be independent fair signs and put
`Z=AB`.  Then `Z` is independent of `sigma(A)` and of `sigma(B)` separately,
but is measurable from their join.  Thus

```text
E(Z|sigma(A))=E(Z|sigma(B))=0,
E(Z|sigma(A,B))=Z.                                   (4.7)
```

Satedness for every individual class does not imply satedness for their
join.  One may include the join class in the countable sated construction,
but a characteristic formula for the sparse cluster is still a separate
claim.

---

## 5. Free-abelian and rational-root formulations

### 5.1 A fixed group which encodes every row entry

Let

```text
G=direct_sum_(m>=1) Z e_m                             (5.1)
```

and define homomorphisms

```text
phi_i:G->Z,             phi_i(e_m)=p_i(m).            (5.2)
```

The role-`i` action of `G` is `g |->T^(phi_i(g))`.  For a pair `i,j`, the
difference action has image

```text
(phi_i-phi_j)(G)=d_ij Z,                              (5.3)
```

where `d_ij` is the gcd of the integer differences over all stages (or over
a fixed tail if tail classes are scheduled).  Since no pair difference is
identically zero, `d_ij>=1`; mixing makes the corresponding base isotropy
factor trivial.

This encoding does not convert the desired limit into an amenable average.
The sampled group points are `e_m`.  Even the finite sets

```text
F_N={e_1,...,e_N}                                    (5.4)
```

are not Folner: translation by `e_1` makes `F_N` and `e_1+F_N` disjoint,
so

```text
|(e_1+F_N) triangle F_N|/|F_N|=2.                    (5.5)
```

Averaging over genuine Folner boxes of `G` introduces many new integer
linear combinations of rows and gives a Cesaro statement for a different
family.  It cannot be restricted back to the ordinary values at `e_m`.

### 5.2 Rational tangent isotropy

In the rational tangent group `E` of R-284, a fixed difference direction
`v_i-v_j` suggests the idempotent class of systems on which the subgroup

```text
L_ij=Q(v_i-v_j)                                      (5.6)
```

acts trivially.  If the full `E`-action is mixing in every nonzero direction,
these factors are trivial.  Yet R-284's rational simplex action has an exact
pure-top parity relation along the sparse dilates `2^n v_i`.

Thus coherent roots enlarge the list of well-defined isotropy classes but
do not create a pointwise characteristic theorem.  The sparse dilates are
not a Folner family in `E`.

---

## 6. The exact missing step in a pleasant-extension proof

Fix a target role `i` and view

```text
(X^r,lambda,S=T^(times r)) --pi_i--> (X,mu,T)        (6.1)
```

as an extension.  For a bounded complement test `G(x_hat(i))`, put

```text
h_G(x_i)=E_lambda(G(X_hat(i))|X_i=x_i).              (6.2)
```

The nonproduct defect is equivalent to some centered `h_G` being nonzero.
To use `C`-satedness of the base in the extension (6.1), one must first show
that `G`, or the factor generated by the relevant complement responses, is
measurable with respect to `zeta_C^(X^r,lambda)`.

For a fixed homomorphism average, the Furstenberg joining is invariant under
coordinate transformations obtained from differences of the homomorphisms;
this places the response in an isotropy factor.  In the present setting,
`lambda` has only the guaranteed invariance

```text
(T times...times T)_*lambda=lambda.                  (6.3)
```

There is no fixed automorphism of `(X^r,lambda)` which acts by
`T^(p_j(m)-p_i(m))` on one selected coordinate for all `m`.  The differences
move with `m`, and weak graph convergence does not turn them into an
invariance group.

Consequently the implication

```text
nonzero response h_G
   => G belongs to a proper/isotropy factor of (X^r,lambda)             (6.4)
```

is unproved and false for general sparse group-action clusters.  It is the
first missing line, before satedness can be invoked.

### 6.1 What is characteristic without isotropy

Let `B_i` be the minimal response factor generated by all functions (6.2).
Then, by definition and conditional expectation,

```text
int f_i(x_i)G(x_hat(i))d lambda
 =int E(f_i|B_i)(x_i)G(x_hat(i))d lambda.             (6.5)
```

The simultaneous typed projection theorem gives the corresponding
all-coordinate replacement by the role response factors.  This is an exact
sequence-specific characteristic-factor statement, but it is tautological:
`B_i` is nontrivial precisely when the defect is nontrivial.  R-272/R-294
place it in a zero-entropy Pinsker factor, not in a fixed isotropy factor.

Defining an idempotent class after declaring `B_i` to be its maximal factor
does not prove `B_i` trivial and does not add relative independence.  The
missing content is an origin-specific identification of `B_i` with a
trivial proper/isotropy factor.

---

## 7. Extension clusters and a formal no-go theorem

Let `pi:(Y,nu,S)->(X,mu,T)` be any extension.  For each `m`, let

```text
tilde lambda_m=(S^(p_0(m)),...,S^(p_s(m)))_*nu.       (7.1)
```

After a subsequence, let `tilde lambda_m->tilde lambda`.  Then

```text
(pi^(times r))_*tilde lambda=lambda                  (7.2)
```

provided the same subsequence defines `lambda`.

### Theorem 7.1 (satedness cannot manufacture the characteristic formula)

Suppose `xi_i^Y` are factors of `Y` such that for the fixed lifted witnesses

```text
E_Y(f_i o pi|xi_i^Y)=int f_i dmu.                    (7.3)
```

If `tilde lambda` satisfied

```text
int product_i (f_i o pi)(y_i)d tilde lambda
 =int product_i E_Y(f_i o pi|xi_i^Y)(y_i)d tilde lambda, (7.4)
```

then the original cluster correlation would be product.  Hence a bad
cluster admits no extension satisfying both (7.3) and (7.4) for its fixed
witnesses.

#### Proof

By (7.2), the left side of (7.4) is

```text
int product_i f_i(x_i)d lambda.                      (7.5)
```

By (7.3), the right side is `product_i int f_i dmu`.
This contradicts the choice of the witnesses.  QED.

For a `C`-sated extension with trivial base `C`-factor, (1.2) gives (7.3)
when `xi_i^Y=zeta_C^Y`.  Theorem 7.1 then isolates exactly what satedness
does **not** give: (7.4).

### 7.2 Sequence-specific inverse-limit construction

One can combine countable satedization with graph provenance as follows.

1. At stage `n`, take an extension sated to accuracy `2^(-n)` for the first
   `n` classes and dense tests.
2. Choose a nested subsequence of the original row along which all graph
   correlations from the first `n` stages and first `n` tests converge.
3. Take the inverse limit of the systems and a diagonal of the nested
   subsequences.

Every fixed finite-stage graph correlation then converges along the final
ordinary subsequence.  The inverse-limit graph joining projects to the
original cluster, and (2.1) keeps the bad lifted correlation exactly.  Thus
graph provenance itself need not be lost by the diagonal construction.

What is absent is a uniform estimate implying (7.4).  The energy increments
control static norms

```text
||E(f o pi|zeta_C)||_2,                               (7.6)
```

whereas (7.4) concerns moving products at the same late graph stage.  No
bound converts (7.6) into a uniform error over all separated row tuples.
Changing the cluster subsequence after each extension is harmless for fixed
base observables but can change every new response factor.  Iterating until
those factors stabilize is exactly a sequence-specific characteristic-
factor theorem, not a consequence of martingale convergence.

If every extension stage were required to remain mixing through order `s`,
the inverse limit would retain that order by Proposition 2.1.  The static
sated energy supremum over this restricted category does not test the
nonmixing graph/self-joining extensions needed to establish (6.4), so it
does not repair the gap.

---

## 8. Ledrappier and divisible-parity stresses

### 8.1 The sparse `Z^2` stress

Let `X` be the compact subgroup of `F_2^(Z^2)` defined by

```text
x_g+x_(g+e_1)+x_(g+e_2)=0             for every g,   (8.1)
```

with Haar measure and the shift action `S` of `Z^2`.  This action is mixing.
Let

```text
f(x)=(-1)^(x_0).                                      (8.2)
```

In characteristic two,

```text
(1+u+v)^(2^n)=1+u^(2^n)+v^(2^n).                     (8.3)
```

Therefore (8.1) gives pointwise

```text
f(x)f(S^(2^n e_1)x)f(S^(2^n e_2)x)=1,               (8.4)
```

while `int f=0` and all pairwise differences escape.

Mixing makes every factor invariant under a nonzero group element trivial:
if `g` were invariant under `S^h`, then
`<g o S^(nh),g>=||g||_2^2` for all `n`, contradicting mixing for centered
`g`.  Thus all pairwise isotropy factors relevant to (8.4) are trivial, but
the ordinary triple correlation is one.

This is not a `Z`-counterexample and is used only as an exact stress.  It
proves that no general theorem for arbitrary amenable actions may replace a
sparse ordinary sequence by its isotropy characteristic factors.  Cesaro
theorems do not contradict (8.4).

### 8.2 The rational-root stress

R-284 supplies a mixing action of `Q^s direct sum Z` with coherent roots,
proper independence of every proper family of complete central-process
lines, and one fixed observable satisfying an exact full parity relation
along sparse rational dilates.  Every nonzero-direction isotropy factor is
trivial, yet the full ordinary correlation persists.

Thus adding rational affine/root configurations and their idempotent
isotropy classes strengthens the stress rather than the proof.  The datum
missing from both stresses is precisely fixed-observable realization by one
standard mixing `Z`-automorphism along the original row.

---

## 9. Factor/extension and convergence audit

1. The bad correlation is lifted by the exact finite-stage identity (2.1),
   not merely by convergence of joinings.
2. Mixing is used in the factor-to-extension direction only when licensed:
   factors inherit it; arbitrary extensions do not.
3. An inverse limit is claimed to preserve only one fixed mixing order
   already present at every stage.
4. Standard satedness gives (1.2), not the coordinate replacement (1.5).
5. Every isotropy subgroup for the single `Z` action is a fixed nonzero
   subgroup before Proposition 3.1 is applied.
6. Sequence-rigid factors use ordinary strong convergence along the whole
   specified difference sequence.  Subsequence compactness is used only to
   prove orthogonality in Proposition 4.1.
7. Orthogonality to individual factors is never promoted to their join;
   (4.7) records the exact failure.
8. The free-abelian encoding is a genuine action, but the sampled basis is
   explicitly proved non-Folner.
9. No Cesaro or density-one conclusion is substituted for the ordinary
   cluster limit.
10. The response factor `B_i` in (6.5) is acknowledged as a tautological
    characteristic factor and is not called isotropy.
11. A nested-subsequence inverse-limit construction preserves fixed base
    graph correlations but supplies no uniform moving-tuple estimate.
12. Ledrappier and rational parity are group-action stresses only, not
    counterexamples for a mixing `Z`-automorphism.

---

## 10. Registry conclusion

The strongest positive statements are:

```text
mixing Z base
  => already sated against every fixed-subgroup isotropy class,
     compact factors, and each individual escaping sequence-rigidity class;

any extension
  => the original bad correlation lifts with the same fixed observables;

mixing inverse-limit stages of fixed order k
  => a mixing inverse limit of order k.                              (10.1)
```

The exact missing pleasantness statement is

```text
complement response in the graph cluster
  belongs to a join of proper/isotropy factors
  => coordinate relative independence (0.5).                         (10.2)
```

Neither arrow in (10.2) follows from ordinary satedness.  The first normally
comes from Cesaro averaging and has no sparse pointwise analogue; the second
requires the exact coordinate formula, not only extension/base
relative independence.  A sequence-specific sated inverse limit can retain
the graph and the defect, but cannot create the missing uniformity.

Full proofs, exact relative-independence formulas, free-abelian non-Folner
audit, extension-direction ledger, and algebraic stresses are in this note.

**Status:** completed/registered.
