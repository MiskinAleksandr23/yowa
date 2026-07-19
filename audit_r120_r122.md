# R-126: independent adversarial audit of R-120--R-122

## 0. Scope, standards, and verdict

This is an independent line-by-line audit of

```text
translate_hypergraph_rank.md       (R-120),
ergodic_component_recovery.md      (R-121),
adaptive_scale_diagonal.md         (R-122).
```

The audit uses the following classifications.

* A **fatal** error invalidates a named main theorem or makes a claimed
  implication require the target multiple-mixing theorem.
* A **local** error leaves the main mechanism intact but requires an
  additional standard lemma, a corrected hypothesis, or a corrected proof
  at the indicated point.
* A **wording** error is literally false or ambiguous as written but has a
  unique evident correction and is not used in a later deduction.

Verdict:

```text
fatal errors:                         none found;
unrepaired local errors:              none found;
repaired local justification gap:     one (R-120, Gibbs symmetry);
repaired wording errors/ambiguities:  three.
```

The three branches prove only the restricted conclusions they advertise.
In particular, none silently proves a higher mixing order, none inserts a
moving function into an application of ordinary mixing, and none turns a
subsequence, sparse placement, conditioning, or replica limit into the
unweighted all-orders conclusion.

The strongest surviving statements are:

1. the exact anchored-petal total-correlation identity and the exact
   projective/Singer obstruction of R-120;
2. ordinary conditioned recovery of an invariant singular component by
   slow almost-invariant Boolean selectors in R-121;
3. the fresh-shift typed-support conservation theorem, the fixed-modulus
   Laurent fork, and the `2r-2` fixed-anchor replica boundary in R-122.

Their advertised missing steps remain theorem-strength.  This audit does
not promote any of them to a proof of multiple mixing.

## 1. Audit of R-120: translated hypergraph rank

### 1.1 Petal extraction

After a common translation, every remote mark `a_(m,i)`, `i>0`, satisfies

```text
|a_(m,i)| >= gap(F_m) -> infinity.
```

For a fixed finite set `Q`, this implies `dist(P_m,Q)->infinity`: for each
`q in Q`,

```text
|a_(m,i)-q| >= |a_(m,i)|-|q|.
```

There are only `r-1` marks in a petal.  The recursive extraction in Lemma
1.1 therefore gives (1.3), pairwise disjoint petals, and the prescribed
internal gap simultaneously.  It uses no ordering and remains valid for
negative and interlaced marks.  No growth comparison between successive
diameters is assumed.

Classification: **valid**.

### 1.2 Petal-capacity identity

Direct subtraction gives

```text
TC(B_1,...,B_M)-TC(B_1,...,B_M|A)
 =sum_j[H(B_j)-H(B_j|A)]
   -[H(B_1,...,B_M)-H(B_1,...,B_M|A)]
 =sum_j I(A;B_j)-I(A;B_1,...,B_M).
```

This is exactly (2.3).  Conditional subadditivity and
`I(A;B_1,...,B_M)<=H(A)` give (2.4).  The chain rule

```text
TC(B_1,...,B_M)
 =sum_(j=2)^M I(B_j;B_1,...,B_(j-1))
```

gives (2.5).  If `k` of those terms exceed `tau/2`, bounding the remaining
terms by `tau/2` and the selected terms by `L` gives (2.6).  The displayed
bound is slightly weaker than the one obtained by remembering that the
chain has only `M-1` terms, but it is correct.

For a pure row, every proper marginal is product.  In particular the petal
marginal is product, so its internal total correlation vanishes and (2.8)
gives (2.9).  On a fixed finite alphabet, Fannes-type continuity makes the
passage to asymptotically pure proper marginals legitimate.  Applying the
identity to the disjoint extracted petals proves (2.11) without a spatial
density or rate hypothesis.

The conditional-iid soft-star model realizes

```text
TC(B_1,...,B_M)=M I(A;B_1)-I(A;B_1,...,B_M),
```

so the sign and the location of the dependence in (2.11) are sharp.  For
the sign kernel

```text
2^(-r)(1+rho a product_i z_i),
```

two petals have law

```text
2^(-2(r-1))(1+rho^2 product_i z_i product_i z'_i),
```

confirming the claimed pure coefficient `rho^2` and absence of lower
moments.

Classification: **valid**.

### 1.3 Shearer and incidence-space statements

The relative-entropy form (3.5) follows by completing the edge family with
`Delta-deg(v)` singleton copies at each vertex.  Every coordinate then
occurs exactly `Delta` times, and Shearer's entropy inequality gives

```text
sum_e H(X_e)+sum_v(Delta-deg(v))H(X_v) >= Delta H(X_V).
```

Rearranging is precisely

```text
sum_e TC(e) <= Delta TC(V).
```

For `M` translated `r`-shapes, the domain of the incidence map has
dimension `MN` and its image has dimension at most `N`, so (3.3) is exact.
The Koszul word `p_j e_i+p_i e_j` maps to zero in characteristic two.  The
factor `M` in edge count and maximum degree consequently cancels exactly as
claimed in (3.6).

Classification: **valid**.  No stochastic independence is inferred from
the algebraic cycle dimension.

### 1.4 Projective/Singer counts and rank

Put `n=2^d-1`.  Each unordered pair of distinct nonzero vectors occurs in
the unique line `{a,b,a+b}`.  Dividing the `n(n-1)/2` pairs by three pairs
per line gives

```text
|E|=n(n-1)/6.
```

For fixed `a`, the involution `b |-> a+b` pairs all `n-1` remaining
vertices, giving degree `(n-1)/2` and disjoint anchored petals.

For the rank, define

```text
Sigma(z)=sum_v z_v v.
```

Every line vector is in `ker Sigma`.  Conversely, a nonzero kernel word
cannot have weight one or two.  Choose two support points `a,b`; toggling
the line `{a,b,a+b}` lowers the weight by one if `a+b` is absent and by
three if it is present.  Induction expresses every kernel word as a sum of
line rows.  Since `Sigma` is onto `F_2^d`,

```text
rank=n-d,
dim ker(incidence)=n(n-1)/6-(n-d).
```

For the Singer enumeration, every line can be normalized at each of its
three vertices.  Thus all `n` translates of the `(n-1)/2` anchored shapes
give `n(n-1)/2=3|E|` labeled rows and the same row span, so (4.6) is
correct.

For the gap count, a bad anchored shape has one of

```text
alpha, 1+alpha, alpha/(1+alpha)
```

in the multiplicative arc of at most `2L` exponents around one.  Each of
the three rational maps is injective on its domain.  The union bound gives
at most `6L` bad parameter values, hence certainly at most `6L` bad
anchored lines.  Double parametrization of a line only makes this upper
bound looser; it does not invalidate it.

For the probability model, the two characters indexed by distinct nonzero
vectors are linearly independent, and on each line

```text
X_a X_b X_(a+b)=(-1)^E.
```

The full vector determines `(U,E)`: the difference between two candidate
representations would be a nonzero linear functional constant on every
nonzero vector, which is impossible for `d>=2`.  Therefore

```text
H(X_V)=H(U,E)=d+h_2((1+rho)/2)
```

in bits.  Multiplication by a primitive field element permutes the
coordinates cyclically and transports the uniform `U`, proving cyclic
stationarity.

Classification: **valid**.  The notation in (4.12) was changed from the
ambiguous `E(-1)^E` to `E[(-1)^E]`; this is a **wording repair** only.

### 1.5 Laurent certificate

In the sign group, multiplying the checks indexed by `supp q` gives the
check whose binary polynomial is `qr`.  Hence (5.2) gives the pointwise
identity (5.6).  A union bound over the `K` translated error events proves

```text
P(X_tX_(t+D)!=sigma^K)<=K eta,
|E X_tX_(t+D)|>=1-2K eta.
```

Every nonzero binary Laurent polynomial divides a binomial: after removing
a monomial, its constant term is nonzero; its nonzero roots have finite
multiplicative orders in a finite extension, and a sufficiently large
power of two supplies all repeated-root multiplicities in characteristic
two.  This proves the existence assertion but gives no useful uniform
bound on `K`, exactly as R-120 says.

Classification: **valid**.

### 1.6 Finite Gibbs audit

The variational principle gives

```text
h(mu)+beta sum_j b_j >= beta M,
sum_j b_j >= M-(log 2)/beta.
```

Since every `b_l<=1`, fixing `j` and bounding all other `M-1` terms by one
does imply the individual bound

```text
b_j>=1-(log 2)/beta.
```

The proper-moment argument requires one detail.  A recurrence word in
`ker Phi_(h_d)` is generally not fixed by the shift, so addition by that
word need not commute with the shift.  Uniqueness merely among invariant
equilibrium measures would therefore not prove invariance under every
kernel word.  The standard stronger one-dimensional fact does: a
finite-range finite-valued interaction with no hard constraints has a
unique DLR Gibbs law.  Addition by a recurrence word preserves every local
Hamiltonian because each `p_j` lies in `(h_d)`; it maps the DLR
specification to itself and hence maps the unique DLR law to itself.

This missing justification was inserted in R-120.  It is classified as a
**local proof gap, repaired by the standard one-dimensional DLR uniqueness
theorem**.

Kernel invariance kills every finite Fourier character outside the
annihilator of the recurrence kernel.  That annihilator is the Laurent
ideal `(h_d)`.  A proper subword of a projective triple is a monomial or a
binomial.  The primitive polynomial divides `1+u^k` exactly when its root
order `2^d-1` divides `k`; distinct representatives in one period have no
such gap.  Thus all claimed proper moments vanish.

The filter `Phi_(p_1)` has a finite kernel (a two-sided linear recurrence
has finitely many initial states), so it is finite-to-one and has zero
relative entropy.  Its entropy rate equals that of the source and is at
most the entropy of its one-site syndrome, giving (6.5).  At finite beta
the primitive Markov chain has positive transition entropy; as beta tends
to infinity the upper bound tends to zero.  The small-positive-entropy
claim is correct.

No multiple-mixing assertion is used in this finite Gibbs construction.

### 1.7 R-120 countermodel audit and final classification

The finite projective model is explicitly periodic/nonmixing and is used
only against finite hypergraph inequalities.  The finite Gibbs models are
mixing but vary with the chosen finite prefix and have deteriorating range
and constants.  The sparse sequence-entropy construction fixes the old
join before choosing each new time; ordinary twofold mixing suffices, and
the times may have zero density.  None is represented as a counterexample
to the target.

R-120 contains no hidden use of threefold or higher mixing.  Its exact
frontier R-120-M remains stronger than the proved entropy and rank ledgers.

## 2. Audit of R-121: slow invariant selectors

### 2.1 Invariance and the singular separator

For every `m`,

```text
Phi_m(Tx)=S Phi_m(x),
```

so `Delta_m` is `S`-invariant.  Projection to any coordinate has inverse
`T^(-n_i(m))` modulo null sets; hence the graph system is isomorphic to the
mixing source.

For two invariant mutually singular measures, the Radon--Nikodym
derivative with respect to their sum is invariant almost everywhere and is
zero-one valued.  Saturating its exceptional null set over countably many
integer iterates gives the invariant separator in Lemma 1.1.  This works on
completed standard probability spaces after choosing Borel
representatives.

Classification: **valid**.

### 2.2 Slow finite-window recovery

Let `h_j=E_lambda(1_E|Q_j)`.  Martingale convergence gives
`||h_j-1_E||_1->0`.  Since both `lambda` and `E` are `S`-invariant,

```text
||L^(-1)sum_(k<L)h_j o S^k-1_E||_1
 <=||h_j-1_E||_1
```

uniformly in `L`.  The endpoint cancellation in the orbit average gives
the pointwise defect at most `2/L`.

Each of the tests in (2.6) is a finite sum of rectangles.  Indeed, a
translate of a rectangle by diagonal `S^k` is a rectangle, and products
of finite sums of rectangles remain finite sums of rectangles.  Therefore
joining convergence `Delta_m->lambda` applies to each fixed package.  The
slow diagonal first fixes `(j(q),L_q)` and only then takes a tail in `m`.
It does not exchange a moving test with the graph limit.

Because `delta_m>3L_q`, the integer intervals

```text
[n_i(m), n_i(m)+L_q-1]
```

are disjoint for every role pair, regardless of signs or ordering.  The
ordinary diagonal gives

```text
int w_m ->a,
int f_l(Phi_m)w_m ->a int f_l d sigma,
int w_m(1-w_m)->0.
```

For `0<=u<=1`, the threshold inequality

```text
|1_{u>1/2}-u|<=2u(1-u)
```

is exact, including at `u=1/2`.  It implies `L1` replacement of `w_m` by
`1_(B_m)`.  The one-step invariance bound and telescoping prove the result
for every fixed positive or negative integer `k`.  Since `mu(B_m)->a>0`,
normalization yields the ordinary conditioned probability limit (2.18).

The countable rectangular algebra determines probability measures on the
standard product probability algebra.  Uniform boundedness of all tests
and symmetric-difference approximation extend the conclusion to arbitrary
measurable sets.  There is no merely Cesaro, density-one, or subsequential
conclusion hidden in the last extension; the initial extraction of a
convergent `Delta_m` sequence is already fixed.

Classification: **valid**.

### 2.3 Proper marginals

If

```text
lambda=c Pi+(1-c)lambda_perp
```

and a proper marginal of `lambda` equals the corresponding marginal of
`Pi`, then, for `c<1`, the same marginal of `lambda_perp` must equal it by
linearity.  Thus R-121 legitimately inherits all proper product marginals
from R-117.  It does not claim those marginals for the finite conditional
graph measures.

Classification: **valid**.

### 2.4 Weak invisibility and the double limit

A bounded sequence with one-step `L1` invariance defect tending to zero has
only invariant weak-star cluster points.  Ergodicity makes each such point
constant, and convergence of the means identifies the constant as `a`.
Standardness supplies separability if one wants sequential rather than net
language.  Truncation of the test gives Lemma 3.1 for all `L1` functions.

At fixed graph index and fixed finite test, the mean ergodic theorem on the
source makes the orbit average converge to its `Delta_m` mean.  The slow
diagonal instead takes a graph tail for each already fixed window.  These
are genuinely different orders of limits, and ordinary mixing gives no
uniform rate in `m` that identifies them.

Classification: **valid**.  No strong-ergodicity conclusion is used.

### 2.5 Bernoulli pure-top selector

On disjoint odd Bernoulli windows, the majority signs are independent fair
signs.  The product event has probability one half.  After revealing any
proper collection of complete role blocks, at least one independent fair
majority remains, so the product bit is still fair.  Replacing one boundary
bit of an odd window can change its majority only when its old sum is
within a constant of zero; the binomial maximum-atom bound is
`O(L^(-1/2))`.  The union and telescoping bounds prove (3.7) for every
fixed signed shift.

This is an all-order-mixing stress model for the selector shape only.  It
does not retain a prescribed bad off-diagonal coefficient and is not used
against the target.

Classification: **valid**.

### 2.6 Bernoulli centralizer graphs

Conditional on `b`, `C_m` is translation of the Haar `a`-track by a fixed
mask.  It preserves measure, is an involution, and commutes with the shift
because the majority mask is equivariant.  Each graph joining is therefore
isomorphic to the original Bernoulli system.

For a fixed finite coordinate set `K`, all large overlapping majority
windows agree with probability `1-O_K(m^(-1/2))`.  Conditioning on the
finitely many `b` bits changes the threshold by at most a fixed amount, so
the common majority is asymptotically fair and independent of those bits.
Cylinder convergence consequently gives

```text
(Id,C_m)_*mu ->(Delta_Id+Delta_F)/2.
```

The two graph measures are distinct, invariant, mutually singular, and
each ergodic; their mixture is nonergodic.  Conditioning on the source
majority event selects the appropriate component.  The maps are not powers
of the shift, and R-121 states this limitation explicitly.

Classification: **valid**.

### 2.7 Convex, tensor, and permutation audit

Once a sequence converges to `lambda`, every tail subsequence and every
tail convex combination converges to the same measure.  Diagonal shifts
fix each graph measure exactly.  The singleton cluster set in the Bernoulli
example shows why extremality in a restricted tail hull is unrelated to
ergodicity in the full invariant-measure simplex.

The binomial expansion of `lambda^N` is literal.  Finite coordinate
permutations only symmetrize the iid component labels; they cannot select
the all-singular branch without conditioning of probability `a^N`.
Hewitt--Savage triviality of the infinite iid label sequence erases rather
than synchronizes the branch label.  None of these statements assumes a
PID property.

Classification: **valid**.

### 2.8 R-121 final classification

The component-recovery theorem changes the source law to
`mu(.|B_m)`.  Lemma 3.1 only says this change is invisible to each fixed
source test, whereas the retained row test moves with `m`.  R-121 never
deconditions that moving test.  No hidden application of higher-order
mixing or strong ergodicity was found.

No edit to R-121 was necessary.

## 3. Audit of R-122: adaptive diagonals

### 3.1 Past-threshold thinning

After the common rebase `n_0(m)=0`, every edge difference escapes in
absolute value.  For a fixed offset `c`,

```text
|n_i(m)-n_j(m)+c|
 >=|n_i(m)-n_j(m)|-|c| -> infinity.
```

Ordinary twofold mixing for bounded functions proves (1.3), and only
finitely many functions, offsets, and role pairs are imposed at each
stage.  Cellwise application proves the partition form.  The warning about
arbitrary integer linear forms is necessary: `{0,s_m,-s_m}` is separated
but contains the vanishing sum `s_m+(-s_m)`.

The lemma does not factor a complete newly built petal.  In the order-three
notation, `P_m=(U^(a_m)f_1)(U^(b_m)f_2)` varies with the same bundled pair
whose top correlation is bad.  Treating it as a fixed right operand would
be circular.  R-122 does not make that substitution.

Classification: **valid**.

### 3.2 Bernoulli diagonal schedule

For

```text
B_j={X_0=1,X_(L_j)=1},
```

one has `mu(B_j)=1/4`.  Its shift by the overlap displacement imposes the
three bits at `0,L_j,2L_j`, so

```text
mu(B_j intersect T^(-L_j)B_j)=1/8,
1/8-(1/4)^2=1/16.
```

For the `q`-block version the union of the block and its one-step overlap
has `q+1` sites, giving

```text
2^(-(q+1))-2^(-2q)>0  (q>=2).
```

Because only finitely many old thresholds are named at each recursive
stage, `L_j` can exceed all of them and any prescribed growth function.
The event itself depends on `L_j`, so this does not contradict Bernoulli
mixing.  It exactly falsifies the illicit moving-function inference (3.5).

Classification: **valid**.

### 3.3 Sparse innovations

At stage `j`, the preceding join is one fixed finite partition.  Mixing
with a freely chosen translate of the already fixed `P_j` makes their joint
law close to product.  Conditional-entropy continuity gives (4.1), and the
chain rule gives (4.2).  Equivalently, the entropy deficit is mutual
information, so Pinsker converts a chosen small deficit into finite-law
closeness.

The shifts may be required to exceed arbitrary lower bounds.  Therefore
entropy normalized by the number of selected partitions need not give
entropy normalized by the integer span.  The maximal sparse-sequence
entropy statement is compatible with zero KS entropy.

Classification: **valid**.

### 3.4 Fixed Laurent modulus

If `p(0)=1`, the class of `u` is a unit in the finite quotient
`A_p`; hence it has a finite order `L`.  Laurent polynomials also reduce
modulo `p` because this unit represents negative powers.  Finiteness gives
a constant-residue subsequence.

Two anchored `r`-term rows with equal residue have sum in `(p)`, and their
common anchor cancels, so the support has at most `2r-2` terms.  For any
`c in LZ`, multiplication of the second residue by `u^c=1` preserves this
ideal relation.  Once the two row functions are fixed, ordinary mixing
along `|c|->infinity` proves (5.9).  Outside the finite difference set of
their supports there is no cancellation, so the support has exactly `2r`
terms.

For `p=1+u+u^2`, `u^3=1 mod p`, and

```text
1+u^(3A+1)+u^(3B+2)=0 mod p.
```

Low-to-high division before exponent `3A+1` gives the periodic quotient
word `110`, hence at least `2A` nonzero quotient coefficients.  Thus the
claimed unbounded certificate cost is correct.

The original wording said that every new marked time and every cross-row
family could be separated, although all displayed rows share the anchor
zero.  It was changed to say **remote** marked times and separation apart
from the common anchor.  This is a **wording error, repaired**; no argument
used separation of the repeated anchor.

Classification of Theorem 5.2: **valid**.

### 3.5 Typed-support conservation

For fixed finite typed patterns `v,w`, their collision set is finite.  A
shift outside it makes the typed supports disjoint, while ordinary mixing
at sufficiently large absolute shift factors the two fixed functions.
Thus the support weight adds at every fresh node.  Induction proves

```text
w(v_root)=sum_j w(v_j).
```

If a tree has smaller root support, some internal translation necessarily
lies in the corresponding finite collision set.  This is an algebraic
statement; it is independent of any probabilistic approximation error.

An important scope restriction survives the audit.  The theorem does
**not** prove that the expectation at every collision shift fails to
factor.  A particular collision element can accidentally lie beyond the
mixing threshold or factor for another reason.  What ordinary qualitative
mixing does not provide is a uniform guarantee for collision elements
chosen from finite sets depending on moving operands.  Across stages these
elements and the operands both move.  Section 3 shows that the desired
diagonal inference can fail even in Bernoulli.  Statements (6.10), (6.11),
and the final frontier are correct only in this guarantee/no-consequence
sense, which is also the explicit stated scope of Theorem 6.2.

This is not a fatal issue: R-122 expressly calls the result a no-go for
certificates assembled entirely from fresh qualitative-mixing
factorizations, not for all possible multiplicative identities.

Classification: **valid at the stated restricted scope**.

### 3.6 Fixed-anchor replica boundary

R-122 imports the separately audited R-108 theorem.  After one hereditary
reindexing, for every fixed number of rows the remote marked times are
pairwise separated and the rows converge ordinarily to conditionally iid
copies with kernel `eta_x` over the literal anchor.

For

```text
W_a=product_(i=1)^s f_i(Y_i^a),
q(x)=E(W_a|x),
```

conditional independence gives

```text
E(W_1 conjugate(W_2)|x)=|q(x)|^2,
E(W_1 conjugate(W_2))=||q||_2^2>0.
```

The least-order bad coefficient makes `q` nonzero as an `L2` function; it
need not be nonzero pointwise.  Equation (7.1) was changed to say “not
identically zero.”  This is a **wording repair**.

In the homogeneous sign sector the two full rows use the same anchor sign,
which squares to one.  The `2s` remote marks remain separated by the R-108
gliding-hump extraction, so the surviving coefficient has physical arity
`2s=2r-2`.  For cylinder role functions, “site” is read as one fixed
finite block around each separated row center; the homogeneous one-site
sign specialization gives the literal site count used in the Laurent
discussion.

For replica signs `E_(ab)=W_aW_b`, pointwise multiplication gives

```text
product_({a,b} in E)E_(ab)
 =product_(a:deg(a) odd)W_a.
```

Conditional iid replication then gives `q(x)^|boundary|`.  The handshaking
lemma forces even boundary size; cycles give the constant one, and the
smallest nonconstant boundary has two complete remote rows.  If roles are
rematched across more than one replica, each used replica supplies a
nonempty proper role set, whose conditional centered moment is zero; a
closed permutation orbit restores exactly the product of complete rows.
No two-site descent is hidden here.

Classification: **valid**, conditional on the already audited R-108
replica theorem exactly as cited.

### 3.7 Quantifiers and hidden higher-order assumptions

The ordinary-limit claims in R-122 have the following distinct choice
orders, all correctly stated.

* Lemmas 1.1 and 4.1 fix both functions/partitions before selecting a large
  shift.
* Theorem 5.2 fixes two row checks before sending a freely chosen congruence
  shift to infinity.
* Lemma 6.1 fixes the two child patterns before choosing the parent shift.
* Section 7 first performs the R-108 hereditary extraction and then takes
  an ordinary finite-replica graph limit.

None applies mixing to the self-dependent moving petal.  Absolute edge
differences retain arbitrary signed and interlaced configurations.  The
order-three six-versus-four calculation is not used as an induction;
Section 7 separately derives the `2r-2` boundary for every fixed `r`.

R-122 uses lower-order mixing only through the imported least-failed-order
proper-face identities.  It never assumes mixing at the failed order or
above.

## 4. Abstract countermodel attempts

### 4.1 Against R-120

The conditional-iid soft star satisfies every anchored pure-row identity
while storing all cross-scale dependence in complete petals.  It realizes,
rather than contradicts, Theorem 2.1.  The projective model realizes
quadratically many cycles with one syndrome bit and confirms that no pair
edge follows from the rank ledger.  Neither violates a named R-120 theorem.

### 4.2 Against R-121

The Bernoulli centralizer sequence consists of mixing graph systems with a
nonergodic graph limit.  It satisfies the slow-selector theorem and proves
that unweighted component recovery does not follow from general graph
origin.  It fails exactly the additional power-of-one-generator provenance
needed by the target.

An abstract amenable ergodic action with nontrivial almost-invariant sets
also satisfies Lemma 3.1: the indicators converge weakly but not strongly
to their mean.  Thus no strong-ergodicity conclusion can be added.

### 4.3 Against R-122

The moving Bernoulli blocks satisfy all previously named mixing thresholds
while retaining their overlap covariance.  They show that a collision
element tending to infinity across moving operands is not controlled.
Conversely, a collision for two actually fixed operands may factor; this
does not contradict the fresh-tree theorem, whose conclusion is support
additivity only for shifts deliberately chosen outside the collision set.

The projective common-syndrome model realizes the aligned four-site branch,
while freely translating the two fixed line checks exposes six sites and
allows mixing factorization in a mixing realization.  The replica soft
kernel realizes the `2r-2` boundary.  None produces a counterexample to a
named R-122 formula.

## 5. Complete edit ledger

Only the following local edits were made.

1. `translate_hypergraph_rank.md`, (4.12): changed the ambiguous expectation
   notation `E(-1)^E` to `E[(-1)^E]`.
2. `translate_hypergraph_rank.md`, Section 6.3: inserted the required
   one-dimensional DLR uniqueness justification for invariance under
   addition of a non-shift-invariant recurrence word.  This closes a local
   proof gap; no hypothesis was added because the displayed interaction is
   finite-range, finite-valued, and has no hard constraints.
3. `adaptive_scale_diagonal.md`, after (5.13): changed “every new marked
   time” to “every new remote marked time” and stated separation apart from
   the deliberately repeated anchor zero.
4. `adaptive_scale_diagonal.md`, (7.1): changed `q(x)!=0` to “`q` is not
   identically zero,” which is the exact conclusion used to infer
   `||q||_2^2>0`.

No edits were made to `ergodic_component_recovery.md`.

## 6. Final audit classification

```text
R-120 petal identity and consequence:             valid.
R-120 Shearer/incidence calculations:             valid.
R-120 Singer counts, rank, gap count, sign law:    valid.
R-120 Laurent certificate:                        valid.
R-120 finite Gibbs prefix model:                   valid after local DLR repair.

R-121 invariant separator:                        valid.
R-121 slow weighted and Boolean recovery:          valid ordinary convergence.
R-121 weak invisibility/double-limit ledger:        valid.
R-121 Bernoulli selector and centralizer stresses: valid.
R-121 tensor/extreme-point audit:                  valid.

R-122 threshold and sparse-placement lemmas:        valid.
R-122 Bernoulli diagonal adversary:                valid.
R-122 fixed-modulus Laurent fork:                  valid.
R-122 fresh-tree support invariant:                valid at stated scope.
R-122 fixed-anchor `2r-2` boundary:                valid from audited R-108.
```

No claimed result has been strengthened from restricted to arbitrary
configurations, from conditioned to unweighted limits, from sparse to
positive-density entropy, from pairwise to joint independence, or from
replica origin to a new cyclic off-diagonal row.  The unresolved cyclic
localization/deconditioning/collision statements remain unproved and are
not smuggled into these branches.
