# R-208: nested sparse erasure tails, singular sampling, and the Pinsker boundary

## 0. Verdict

Let `X=(X_n)_(n in Z)` be a stationary process on a finite alphabet `A`, and
put it on an independent extension carrying one iid field
`U=(U_n)_(n in Z)`, with `U_n` uniform on `(0,1)`.  For `0<delta<=1`, let

```text
F_delta=sigma(U, X_n:U_n<=delta)                       (0.1)
```

with all sigma-algebras completed in the joint product measure.  The proposed
universal conclusion

```text
(intersection_(delta>0) F_delta) intersection sigma(X)
    is trivial for every mixing X                           (0.2)
```

is **false**.  There is a standard mixing, zero-entropy, binary countermodel
for which the left side of (0.2) is the whole source algebra.  Take a mixing
rank-one automorphism in the Ornstein random-spacer class with singular
maximal spectral type, and choose a fair binary generator.  At every
`delta>0`, embed the visible-erasure alphabet `{-1,1,*}` injectively into
`R` by `iota(+-1)=+-1`, `iota(*)=0`.  The embedded output has the
orthogonal `L2` decomposition

```text
Z_n^delta=iota(O_n^delta)=1_(U_n<=delta)X_n
         =delta X_n+W_n^delta,                         (0.3)
```

where `W^delta` is Haar-white and orthogonal to the source.  A single
singular spectral projection removes `W^delta` and returns `delta X_0`.
Consequently the complete source path is measurable even from
`sigma(Z_n^delta:n in Z)`, hence from `F_delta`, for every positive level.
The nested intersection is therefore maximal, not trivial.

There is nevertheless a sharp universal positive statement.  If

```text
C_infinity=(intersection_(delta>0)F_delta) intersection sigma(X),
```

then

```text
h(C_infinity)=0,       C_infinity subset Pi_X.         (0.4)
```

No mixing assumption is needed for (0.4).  Thus the intersection is trivial
for K processes, or more generally when the source Pinsker algebra is
trivial.  Ordinary twofold mixing is not such a hypothesis: it permits
nonatomic mixing zero-entropy factors and the countermodel above.

For the threshold-minimal bad factor of R-202, full-rank erasure
recoverability gives the opposite of the hoped-for last step.  Minimality
forces that factor to be measurable in every `F_delta`, even when all levels
use the same nested mark field.  Writing `rho_eta` for that factor's fixed
defect, the displayed raw defect is `delta^r rho_eta ->0`, but the exact
common-factor defect remains `rho_eta`; the inverse norms and global decoder
have no uniform limit at `delta=0`.

## 1. Completed product setup and the countable intersection

Let `(Omega_X,A_X,mu,S)` be the canonical standard process system generated
by a finite partition `P`, with alphabet `A`, `|A|=q`, and coordinates

```text
X_n=X_0 o S^n,        X=sigma(X_n:n in Z)=A_X.         (1.1)
```

Let

```text
(Omega_U,A_U,nu,R)=((0,1)^Z,B((0,1))^Z,Leb^Z,shift)   (1.2)
```

be independent.  Work on the completed product

```text
(Omega,A,P,T)
 =(Omega_X x Omega_U, overline(A_X tensor A_U),
   overline(mu tensor nu), S x R).                     (1.3)
```

We identify the completed source and mark algebras with

```text
X=A_X tensor {empty,Omega_U},
U={empty,Omega_X} tensor A_U.                          (1.4)
```

For `0<delta<=1`, define

```text
M_n^delta=1_(U_n<=delta).                              (1.5)
```

The alphabet-valued visible-erasure coordinate is

```text
O_n^delta=X_n if M_n^delta=1, and O_n^delta=* otherwise. (1.6)
```

For the binary sign alphabet, keep the mask, output, and scalar observable
notationally separate.  Define

```text
iota:{-1,1,*}->R,       iota(-1)=-1, iota(1)=1, iota(*)=0,
Z_n^delta=iota(O_n^delta)=M_n^delta X_n.               (1.6a)
```

The map `iota` is injective on the three-symbol erasure alphabet.  Therefore

```text
sigma(O_n^delta:n in Z)=sigma(Z_n^delta:n in Z),
M_n^delta=1_(O_n^delta!=*)=1_(Z_n^delta!=0).           (1.6b)
```

Thus the mask is visible in the output, but it is not being identified with
the masked symbol.  The numerical identities involving `Z` below are
identities of bounded real functions in the joint `L2` space, after applying
this explicit embedding; they are not equations in the abstract finite
alphabet.

Then the precise meaning of (0.1) is

```text
F_delta=overline(U join sigma(O_n^delta:n in Z))
       =overline(U join sigma(Z_n^delta:n in Z))       (1.7)
```

in the binary sign case.  These are invariant completed factors, and the
use of the same `U` makes them literally nested:

```text
0<delta_1<=delta_2  implies F_(delta_1) subset F_(delta_2).
                                                               (1.8)
```

There is no uncountable-completion ambiguity.  The sequence `1/k` is
cofinal at zero, so

```text
intersection_(delta>0)F_delta=intersection_(k>=1)F_(1/k).
                                                               (1.9)
```

Indeed, the left side is contained in every `F_(1/k)`.  Conversely, for
each `delta>0` choose `k` with `1/k<=delta`; then (1.8) gives
`F_(1/k) subset F_delta`.  All simultaneous a.e. claims below therefore
require only countably many levels and shifts.

It is useful to distinguish three objects:

```text
C_delta=F_delta intersection X,
C_infinity=(intersection_delta F_delta) intersection X
           =intersection_delta C_delta,               (1.10)
```

and, after fixing a mark path `u`, the fiber algebra generated on the source
space by the sampled coordinates.  Section 5 treats the latter.  Equality
of completed algebras in (1.10) is equality of their closed `L2` subspaces.

## 2. The universal theorem: only Pinsker information can survive

### Theorem 2.1 (sparse-intersection entropy bound)

For every stationary finite-alphabet process, without ergodicity or mixing,

```text
h(C_delta)<=delta H(X_0)<=delta log q,                 (2.1)
h(C_infinity)=0,
C_infinity subset Pi_X.                               (2.2)
```

In particular, if `Pi_X` is trivial, then `C_infinity` is trivial.

#### Proof

The source factor `C_delta` is independent of the full mark factor `U`.
Therefore its entropy is its relative entropy after adjoining the marks:

```text
h(C_delta)=h(C_delta join U | U).                      (2.3)
```

Since `C_delta join U subset F_delta`, monotonicity of relative entropy and
the finite relative generator `O_0^delta` give

```text
h(C_delta)
 <=h(F_delta|U)
 <=H(O_0^delta|U).                                    (2.4)
```

Conditioning on the whole mark path tells whether time zero was retained.
On `{U_0>delta}` the coordinate is the constant `*`; on
`{U_0<=delta}` it is the independent source symbol `X_0`.  Hence

```text
H(O_0^delta|U)=delta H(X_0)<=delta log q.              (2.5)
```

As `C_infinity subset C_delta` for every `delta>0`, entropy monotonicity and
(2.1) imply `h(C_infinity)=0`.  The Pinsker algebra is the maximal completed
invariant zero-entropy factor, which proves the last inclusion.  QED.

This is the exact universal boundary.  For a Bernoulli process, a mixing
finite-state Markov chain, or any K finite-alphabet process, it proves the
desired triviality.  For a zero-entropy process it gives no reduction at
all, since `Pi_X=X`; this is precisely the regime produced by Pinsker
localization of a hypothetical least-order mixing defect.

The bound also explains why adding positive source entropy does not repair
the claim.  Take the singular zero-entropy countermodel of Section 4 and
its product with a finite Bernoulli shift.  The product is mixing and has
positive entropy, while `C_infinity` still contains the entire singular
zero-entropy factor.  What matters is triviality of the Pinsker factor, not
positivity of the total entropy.

## 3. What an `L2` reverse-martingale proof can and cannot prove

Put

```text
G_k=F_(1/k),       G_infinity=intersection_k G_k.      (3.1)
```

For every `f in L2(P)`, the reverse-martingale theorem gives

```text
E(f|G_k) -> E(f|G_infinity) in L2.                     (3.2)
```

This identifies the limit but does not say that it is constant.  The missing
claim would be an estimate forcing the left side to `Ef` for every
source-measurable `f`.  Twofold mixing does not provide that estimate.

There is a complete elementary proof in the iid case.  Suppose the source
coordinates are independent and `f=f(X_j:j in J)` is a bounded cylinder,
with `J` finite.  On the mark event

```text
A_(k,J)={there exists j in J with U_j<=1/k},           (3.3)
```

some source coordinate used by `f` is revealed.  On its complement none is
revealed, and the infinitely many revealed coordinates outside `J` are
independent of `f`.  Therefore

```text
E(f|G_k)=Ef on A_(k,J)^c,
||E(f|G_k)-Ef||_2
 <=2||f||_infinity P(A_(k,J))^(1/2)
 <=2||f||_infinity (|J|/k)^(1/2) ->0.                 (3.4)
```

Approximation by cylinders extends (3.4) to every source `L2` function.
Together with (3.2), this proves `G_infinity intersection X` trivial for an
iid source.

For a merely mixing process, the sampled algebra contains infinitely many
coordinates on both sides of the origin.  A test measurable in that algebra
may depend on the entire random sparse set and changes with `k`.  Twofold
mixing controls correlations of two fixed tests after one translate tends
to infinity; it neither makes an infinite sparse observation independent
nor gives a uniform bound over its moving tests.  In the countermodel below,

```text
E(f|G_k)=f                                             (3.5)
```

for every source-measurable `f` and every `k`.  Thus no proof using only
twofold mixing and reverse martingales can establish the proposed universal
conclusion.

## 4. A standard mixing binary countermodel

### 4.1 The source

Choose a mixing Ornstein random-spacer rank-one automorphism with singular
maximal spectral type.  Such realizations exist by Ornstein's mixing
construction together with Bourgain's almost-sure singularity theorem for
that random-spacer class.  Denote one by `(Omega_X,A_X,mu,S)`.  It has the
following standard properties:

```text
S is mixing,
h(S)=0,
the maximal spectral type of S on L2_0(mu) is singular to Haar. (4.1)
```

Rank one gives zero entropy; the cited Ornstein and Bourgain theorems supply
the two other assertions.  Since `S` is aperiodic and
`h(S)=0<H(1/2,1/2)`, the prescribed-distribution form of Krieger's generator
theorem supplies a fair binary generating partition.  Write its sign
coordinate as

```text
X_0 in {-1,1},       E X_0=0,
X_n=X_0 o S^n,
sigma(X_n:n in Z)=A_X.                                (4.2)
```

Let `sigma_X` be the spectral measure of `X_0`.  It is singular to normalized
Haar measure `m` on the circle.  Mixing also gives

```text
widehat(sigma_X)(n)=<X_0,X_n> ->0 as |n|->infinity,    (4.3)
```

so `sigma_X` is continuous and Rajchman.  Choose a Borel set `D` with

```text
sigma_X(D^c)=0,       m(D)=0.                          (4.4)
```

### 4.2 Exact recovery from every positive-density erasure

On the independent mark extension of Section 1, fix `delta>0`.  Let
`O_n^delta` be the alphabet-valued erasure output and apply the scalar
embedding `iota` from (1.6a).  In the real joint `L2` space put

```text
Z_n^delta=iota(O_n^delta)=M_n^delta X_n,
W_n^delta=(M_n^delta-delta)X_n,
Z_n^delta=delta X_n+W_n^delta.                        (4.5)
```

For every source-measurable `H in L2(mu)`, independence and centering of the
mark give

```text
<W_n^delta,H>=0.                                      (4.6)
```

For `n!=l`, independence of the two mark coordinates gives

```text
<W_n^delta,W_l^delta>=0,
||W_n^delta||_2^2=delta(1-delta).                     (4.7)
```

Thus the source orbit and innovation orbit are orthogonal invariant
subspaces, and

```text
sigma_(Z_0^delta)
 =delta^2 sigma_X+delta(1-delta)m.                    (4.8)
```

Let `V` be the Koopman operator of the joint shift and `E_V` its spectral
resolution.  Equations (4.4)--(4.8) imply the exact projection identity

```text
E_V(D)Z_0^delta=delta X_0.                            (4.9)
```

The left side belongs to the cyclic subspace generated by `Z_0^delta`.
Indeed, trigonometric polynomials are dense in
`L2(sigma_(Z_0^delta))`, so (4.9) is an `L2` limit of finite linear
combinations of the coordinates `Z_n^delta`.  It is therefore measurable
with respect to the completed output algebra

```text
Y_delta=sigma(Z_n^delta:n in Z).                      (4.10)
```

Since `delta>0`, (4.9) recovers `X_0`; shifting it recovers every `X_n`.
The binary partition generates, hence

```text
X subset Y_delta subset F_delta       for every delta>0. (4.11)
```

No mark information is actually needed by the decoder: zero is already a
visible erasure symbol because the source signs are `+-1`.

Using the countable cofinal family in (1.9), (4.11) gives

```text
(intersection_(delta>0)F_delta) intersection X=X.     (4.12)
```

This is an explicit standard mixing finite-alphabet countermodel to (0.2).
The joint system is mixing because it is the product of the mixing rank-one
system and a Bernoulli shift, and each erasure output is mixing as a factor.
There is no conflict between mixing and the recovered zero-entropy factor.

The decoder is singular at the endpoint.  Formula (4.9) uses multiplication
by `1/delta`, and `E_V(D)` is a global spectral projection rather than a
fixed finite window.  At `delta=0`, the output is identically zero and
recovery fails discontinuously.

## 5. Conditioning on the realized sampling set

The preceding argument is stronger than a completed-product statement.  For
a mark path `u`, define

```text
S_delta(u)={n in Z:u_n<=delta},
R_(delta,u)=sigma_mu(X_n:n in S_delta(u)).             (5.1)
```

For every fixed `delta>0` and `n`, (4.9) gives a Borel output decoder
`d_(delta,n)` such that

```text
d_(delta,n)((M_j^delta X_j)_(j in Z))=X_n             (5.2)
```

for joint almost every `(x,u)`.  Fubini's theorem turns this into a
source-a.e. identity for almost every fixed `u`.  Intersect the resulting
conull mark sets over the countable family

```text
delta=1/k, k>=1, and n in Z.                           (5.3)
```

For every `u` in that one conull set, the erased path in (5.2) is a
measurable function of `(X_j:j in S_(1/k)(u))`; hence

```text
R_(1/k,u)=X       for every k>=1,                     (5.4)
intersection_(delta>0)R_(delta,u)=X.                  (5.5)
```

Thus conditioning on `U` does not restore triviality.  The countermodel is
an exact random-sampling uniqueness theorem: for almost every Bernoulli
subset of every positive density in one nested family, restriction to that
subset is essentially injective on the process measure.  The exceptional
source null set may depend on `u`, which is exactly the correct disintegrated
statement.  Countability in (5.3) makes all completions and versions
legitimate.

## 6. Gaussian, bilateral-deterministic, and rank audits

### 6.1 Gaussian singular spectrum

There is also a direct continuous-alphabet model.  Choose integers
`N_(j+1)>3 sum_(i<=j)N_i` and coefficients
`0<a_j<1`, `a_j->0`, `sum_j a_j^2=infinity`, and take the weak Riesz-product
limit

```text
sigma=weak-lim_J product_(j<=J)(1+a_j cos(2 pi N_j t))m. (6.1a)
```

The standard Riesz-product criterion makes `sigma` singular because the
square sum diverges.  Strong dissociation gives a unique signed-digit
description of every nonzero Fourier coefficient.  Along any frequency
tending to infinity its largest used index tends to infinity, so the
coefficient has modulus at most `a_j/2->0`.  Thus `sigma` is Rajchman.  Use
it as the spectral measure of a centered stationary real Gaussian process
`G_n`.  The Gaussian shift is mixing because its covariance tends to zero.

With `Z_n^delta=M_n^delta G_n`, the same calculation gives

```text
Z_n^delta=delta G_n+(M_n^delta-delta)G_n,
sigma_(Z_0^delta)
 =delta^2 sigma_G+delta(1-delta)E(G_0^2)m.             (6.1)
```

The singular projection recovers `G_0` and hence the entire Gaussian source
at every `delta>0`.  This independently confirms that mixing plus singular
spectrum is compatible with exact sparse recovery.

One must not obtain the finite-alphabet example merely by thresholding this
Gaussian process.  The spectral measures of nonlinear Gaussian observables
are sums of convolution powers of `sigma_G`; they may acquire Lebesgue
components.  Without checking those powers, singular recovery of a
threshold/sign coordinate is not justified.  The rank-one plus Krieger
construction in Section 4 avoids this gap and is already binary.

### 6.2 Bilateral determinism

Every finite generator of a zero-entropy invertible process is determined by
each remote future half-line and by each remote past half-line.  Indeed,

```text
H(X_0 | sigma(X_n:n>=1))
=H(X_0 | sigma(X_n:n<=-1))=h(S,X_0)=0,                (6.2)
```

and shifts plus finite induction give the whole source from every such
half-line.  The binary rank-one example is therefore bilaterally
deterministic.

Bilateral determinism by itself is not a sparse-sampling theorem.  A
Bernoulli sample of arbitrarily small density contains neither a full future
nor a full past half-line.  In Section 4, uniqueness follows from the
singular-versus-Haar spectral split, not from (6.2).  Any argument which
replaces a contiguous half-line by an arbitrary infinite sparse set without
a separate uniqueness theorem has changed the premise.

### 6.3 What rank contributes

Rank one supplies a standard zero-entropy mixing source, while the chosen
Ornstein--Bourgain class supplies the required singular maximal type.  Rank
one alone is not being used as an unproved sampling principle.  Likewise,
an unspecified finite-rank or cutting-and-stacking model gives no recovery
unless one proves an appropriate singular spectral component or a direct
sampling-uniqueness property.  The proof uses exactly (4.4), not a slogan
about low rank.

## 7. Stronger mask variants

### 7.1 Several independent nested mark fields

Let `(U^(j))_(j>=1)` be finitely or countably many independent iid uniform
fields, all independent of the source, on the completed countable product
extension.  Define

```text
F_delta^(j)=overline(sigma(U^(j),
                   X_n:U_n^(j)<=delta)).              (7.1)
```

For the singular binary model, the proof of Section 4 applies to every pair
`(j,delta)` separately.  A countable intersection of decoder domains yields

```text
X subset intersection_(j,k)F_(1/k)^(j).               (7.2)
```

Thus independent repetitions do not wash out the common source.  Their
positive entropy lives in the independent masks; the recovered common
factor has entropy rate zero.  The same conclusion holds fiberwise for
almost every countable family of mark paths, by Fubini and countable
intersection.  No claim is made for an uncountable product, where standard
space and completion issues would have to be specified separately.

### 7.2 Known translates and blocks

A known global translate of one iid mask is again iid, so the same recovery
proof applies.  If several translated streams are retained separately, any
one positive-density stream already recovers the source.  If the full mark
field is known and the observation reveals individual source symbols on a
union of translated masks, one may extract any one constituent erasure
stream, so its algebra contains `Y_delta` from (4.10).

Similarly, suppose a retained center `n` reveals an entire finite block
`X_[n-l,n+l]`, with its center and marks known.  The block observation
contains the singleton observation at its centers.  Enlarging the revealed
blocks, allowing random known radii, or taking finitely many such schemes
therefore preserves (4.11).

This monotonicity argument does **not** cover an observation which reveals
only an aggregate block code, hides which constituent mask fired, or applies
a noninjective random transform to the block.  In that case one must prove a
specific channel-rank or sampling-uniqueness theorem.  The innovation need
not be white for overlapping blocks, and singular projection cannot simply
be asserted.

### 7.3 Intersection after conditioning

There are two legitimate meanings.  First form completed factors in the
joint space and intersect them; this is (1.9) and (4.12).  Or first
disintegrate over the marks and intersect the sampled-coordinate algebras in
the source fiber; this is (5.5).  For the countermodel both are the full
source.  One should not exchange an uncountable family of null-set-dependent
fiber statements.  The cofinal levels `1/k` are what make the exchange
valid here.

## 8. Threshold-minimal bad factors and full-rank erasures

Now assume the R-202 setup: `r>=3` is a least failed mixing order, Pinsker
localization has produced a mixing zero-entropy factor, and after fixing one
cluster joining, one bounded witness tuple, and one threshold `eta>0`, let
`A_eta` be an inclusion-minimal factor with

```text
rho_eta:=Phi(A_eta),       |rho_eta|>=eta.             (8.1)
```

Choose its fair binary generator `X`.  At a fixed `delta>0`, the
visible-erasure channel from `{-1,1}` to `{-1,1,*}` has columns

```text
K_delta(.|-1), K_delta(.|1),                           (8.2)
```

which are linearly independent exactly when `delta>0`.  It is therefore
full column rank.  R-202's exact Pinsker/noise theorem, applied in the
canonical coupling, says that

```text
C_delta^out=A_eta intersection Y_delta,
Phi(C_delta^out)=Phi(A_eta).                           (8.3)
```

The factor `C_delta^out` still satisfies the fixed threshold and is
contained in `A_eta`; minimality forces

```text
A_eta=C_delta^out subset Y_delta subset F_delta.       (8.4)
```

Using one nested uniform field changes no hypothesis.  For each fixed
`delta`, `(M_n^delta)_n` is an iid Bernoulli field independent of the source;
the theorem is marginal in the noise level and never requires different
levels to be independent.  Apply (8.4) to `delta=1/k` and use countability:

```text
A_eta subset intersection_(delta>0)F_delta.           (8.5)
```

So the answer to the proposed stronger question is exact: **yes,
threshold minimality forces recoverability in every `F_delta`**, but that
fact does not force the factor to be trivial.

The apparent amplitude contradiction compares different objects.  If
centered one-letter erasure witnesses are extended by zero at `*`, then
along the bad `r`-tuple

```text
E product_(i<r) g_i(O_(n_i)^delta)
 =delta^r E product_(i<r) g_i(X_(n_i)),                (8.6)
```

so the raw normalized display tends to zero.  In contrast, (8.3) uses the
common Pinsker factor and retains the exact coefficient `rho_eta`.  A
one-letter inverse already costs `delta^(-1)`, a `d`-letter cylinder inverse
can cost `delta^(-d)`, and the ultimate measurable decoder can use the
entire two-sided path.  Neither minimality nor (8.3) supplies a bounded
inverse, finite-window modulus, or limiting decoder as `delta->0`.

The singular model of Section 4 realizes this boundary concretely:
`X_0=delta^(-1)E_V(D)Z_0^delta` at every positive level, while at level zero
the output is constant.  Therefore nested recoverability plus twofold
mixing cannot be used to conclude `rho_eta=0`, and hence cannot close the
original route by proving its starting defect `rho` vanishes.

## 9. Strongest statement and exact frontier

Combining the preceding sections gives the sharp result of this route.

> **Nested sparse-erasure theorem and countertheorem.**  For every stationary
> finite-alphabet process, source information common to all positive levels
> of one nested visible-erasure field has entropy zero and lies in the source
> Pinsker factor.  Hence the intersection is trivial for trivial-Pinsker
> sources.  It need not be trivial for mixing sources: a mixing zero-entropy
> binary rank-one process with singular maximal spectrum is recovered from
> every positive-density sampled set, jointly and for almost every fixed
> nested mark path, so its common intersection is the entire source.

The exact logical ledger is:

1. Reverse martingales give existence of the limiting conditional
   expectation, not its constancy.
2. Twofold mixing has no uniform control over moving tests in an infinite
   sparse observation algebra.
3. Bilateral determinism concerns contiguous half-lines and does not by
   itself imply sparse uniqueness.
4. Singular spectral separation does imply exact sparse uniqueness and is
   compatible with mixing.
5. Multiple independent masks, known translates, and block observations
   which contain a raw erasure stream do not remove a recoverable
   zero-entropy factor.
6. R-202 minimality genuinely forces recovery at every nondegenerate level;
   raw defects vanish only because the inverses lose all uniform control.

To force the contradiction `rho_eta=0` and thereby rule out the original
nonzero defect `rho`, a noise route would need genuinely new input: for
example, a trivial-Pinsker conclusion at the localized factor, a uniform
finite-window decoder bound as retention tends to zero, or an off-diagonal
identity controlling the exploding inverse witnesses.  None is provided by
ordinary mixing, zero entropy, nestedness, or full channel rank.

All inclusions, intersections, Pinsker factors, and decoder equalities in
this note are taken modulo the relevant completed measure.  Independent
noise is always adjoined in the direction `source -> (source,marks)`, and
output factors live inside that completed extension; no equality of source
and output algebras is asserted before embedding them in the canonical
coupling.
