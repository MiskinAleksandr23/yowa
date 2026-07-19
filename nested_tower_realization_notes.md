# Nested tower and finite-process realization attempt

This round tries to realize, rather than merely model, persistent noisy-XOR
defects at superlacunary separated triples of one **fixed** finite partition.
The intended construction is a nested cutting-and-stacking process whose
stage names are LFSR or pairwise-independent finite words, while later
stages enforce ordinary twofold mixing for every measurable set.

The attempt produces several exact construction lemmas and one strict
obstruction.  A nested LFSR trace-word construction imports an unavoidable
relation between a fixed length-two cylinder and a remote single symbol.
The remote lag tends to infinity with the LFSR degree, so the limiting process
cannot be twofold mixing.  Shared-sign noisy XOR does not remove this
obstruction.  Arbitrary masks can remove it, but then preservation of the
chosen superlacunary triple bias is exactly an unsolved synchronization
problem.  Naive rank-one, whole-word nesting, relabeling, and periodic
approximation routes therefore do not produce the requested realization.

## 1. Quantitative tower-to-name estimates

Let

```text
B,TB,...,T^(H-1)B                                      (1)
```

be a Rokhlin tower whose union has measure at least `1-epsilon`.  Let
`f:X->{-1,1}` be constant on its levels with name

```text
w_j=f(T^j B),       0<=j<H.                            (2)
```

For times `0=n_0<=n_1<=...<=n_(r-1)=M`, integration over the interior
levels gives

```text
| integral product_i f o T^(n_i) dmu
  - (1/H) sum_(j=0)^(H-1-M) product_i w_(j+n_i) |
 <= 2 epsilon+2M/H.                                   (3)
```

If `f` is constant on the levels only outside a set of measure `eta`, add
`2r eta` to the right side.

There is no restriction to originally nonnegative times here.  For an
arbitrary finite integer tuple, first permute the sets together with their
times and subtract the minimum time from every coordinate.  Invariance of
`mu` leaves the correlation unchanged and invertibility makes every shifted
iterate legitimate.

**Justification.**  The omitted tower top and the tower complement have
total measure at most `M/H+epsilon`.  On the remaining levels the integral
is exactly the level mass times the displayed word sum.  The tower union has
mass in `[1-epsilon,1]`, which contributes the second copy of the same
error.  If a label is wrong at a point, at most one of its `r` shifted
occurrences is wrong; the union bound and the range `[-1,1]` give `2r eta`.

For a cylinder partition

```text
Q_L=join_(|j|<=L) T^(-j){f=1,f=-1},                   (4)
```

the same proof compares joint atom frequencies at a lag `n` with empirical
pairs of length-`2L+1` subwords, with boundary error
`O(epsilon+(|n|+L)/H)`.  Thus single-symbol pair frequencies are never enough
to prove mixing of the generated process.

## 2. Exact preservation ledgers

Two kinds of later-stage change must be controlled.

### 2.1 Changing the fixed partition

If signs `f,g` differ on a set of measure `eta`, then uniformly in every
time tuple,

```text
| integral product_i f o T^(n_i)
   -integral product_i g o T^(n_i) | <= 2r eta.        (5)
```

The word version says that changing an `eta` fraction of a cyclic name
changes an `r`-point average by at most `2r eta`.

Consequently, if a new stage starts from a name whose proposed new triple
correlation is `o(1)` and creates a defect of modulus at least `delta` only
by relabeling, it must alter at least

```text
delta/(6)+o(1)                                         (6)
```

of the name in the order-three case.  A sequence of binary stage partitions
converging in measure to one fixed partition has successive modification
measures tending to zero.  Hence infinitely many genuinely new defects
cannot be installed by constant-size overwrites.  They must already be
encoded compatibly in the inherited names or be created by rearranging
tower geometry.

### 2.2 Changing the partial transformation

For invertible measure-preserving maps `S,T`, let

```text
eta=d_u(S,T)=mu({x:Sx!=Tx}).                           (7)
```

The uniform metric is invariant under inversion, and induction gives

```text
mu({S^n!=T^n}) <= |n| eta.                             (8)
```

Therefore a correlation involving times of modulus at most `M` changes by
at most `2rM eta`.  If stage transformations `T_k` satisfy

```text
d_u(T_(k+1),T_k)<=eta_k,                              (9)
```

then the direct triangle-inequality method preserves every correlation
already certified through time `M_j` provided the tail ledger

```text
M_j sum_(k>j) eta_k -> 0                               (10)
```

holds at the requested error scale.  Cutting and stacking can make `eta_k`
very small by using very tall towers, but (10) must be stated if this is the
preservation argument: convergence of `T_k` alone gives no estimate on a
superlacunary moving correlation.  Exact cancellations could in principle
provide a different preservation mechanism, so (10) is sufficient for this
perturbative scheme rather than a universal necessary condition.

## 3. What must be proved to obtain genuine mixing

For the symbolic counterexample route under consideration, we are free to
construct a finite-alphabet process, so its coordinate partition is
generating.  This is not being assumed for an arbitrary pre-existing
transformation.  Let that fixed binary partition be generating, and let
`Q_L` be (4).  A sufficient diagonal criterion for twofold mixing is the
following.  Choose

```text
1=N_1<N_2<...,
epsilon_k -> 0.                                       (11)
```

Write `C_k=sigma(Q_k)` for the finite algebra generated by `Q_k`.  At stage
`k`, prove for every two sets `A,B in C_k` and **every** integer

```text
N_k<=|n|<N_(k+1)                                      (12)
```

that

```text
|mu_k(A intersect T_k^(-n)B)-mu_k(A)mu_k(B)|
 <= epsilon_k,                                        (13)
```

and ensure later partition and transformation errors change (13) by
`o(epsilon_k)` uniformly over the entire interval (12).  A stronger
alternative is to bound by `epsilon_k` the total-variation distance between
the joint law of the two `Q_k` names and the product of their marginals.
These two formulations are not equivalent with the same constant, but
either is sufficient.  A bound only for each individual pair of atoms is
not enough unless it is multiplied by the number of atom pairs.  With the
finite-algebra (or stronger total-variation) version, approximation by the
increasing cylinder algebras proves mixing for all measurable sets.

More explicitly, after the tail estimates pass (13) to the final system,
fix measurable `A,B` and approximate them in symmetric difference by
`A',B' in C_L`.  For every interval with index `k>=L`, the refinement
`C_L subset C_k` puts `(A',B')` under (13).  The correlation and the product
of marginals each change by at most the sum of the two symmetric-difference
errors.  First let `|n|`, hence `k`, tend to infinity and then let the
approximation error tend to zero.  This proves the ordinary, not Cesaro,
mixing limit.  In a stage construction, `C_k`, `mu_k`, and `T_k` in (13)
refer to the stage names; the perturbation ledgers must also identify those
names with their final counterparts uniformly over (12).

Checking only:

- the single-symbol partition;
- the selected LFSR lags;
- one subsequence or a density-one set of lags; or
- each fixed lag before choosing the next stage

does not establish (13).  Those checks can yield weak mixing, Cesaro
decorrelation, or selected-subsequence decorrelation while leaving sparse
large bad lags.

## 4. The finite LFSR ingredient

Let `F=GF(2^d)`, let `gamma` generate `F^*`, put `N=2^d-1`, and define

```text
x_t(V)=(-1)^(Tr(gamma^t V)),       t in Z/NZ.           (14)
```

Uniform `V in F` makes every two distinct coordinates exactly independent.
For nonzero `a`, choose `b` by

```text
gamma^b=1+gamma^a.                                    (15)
```

Then

```text
x_t x_(t+a) x_(t+b)=1                                 (16)
```

for every `t,V`.  A cyclic nonzero-state LFSR word has the same empirical
laws up to `O(1/N)`.  Choosing `d` large and avoiding finitely many discrete
logarithms makes the cyclic distances among `0,a,b` arbitrarily large.

Here is the finite counting argument behind the last assertion.  Fix `M`.
The choices with cyclic distance `dist_N(a,0)<=M` number at most `2M+1`.
For each of the at most `2M+1` exponents `b` near zero, (15) determines at
most one `a`.  Finally, if `b-a=k` with `dist_N(k,0)<=M`, then

```text
gamma^a (gamma^k+1)=1,                                (16a)
```

which again determines at most one `a` for every nonzero `k` (and has no
solution for `k=0`).  Thus fewer than `6M+3` choices are bad.  Once
`N>6M+3`, an admissible `a` exists.  This proves separated cyclic shapes
without assuming a distribution theorem for discrete logarithms.

This statement is a law on the **cyclic** index set.  Transferring it to an
ordinary linear tower has a boundary issue which cannot be suppressed by
notation.  If the signed representatives of the three coordinates have
span `D`, one direct implementation uses LFSR-law macrosegments of length
`L>>D`; then (3) loses `O(D/L)` at macrosegment boundaries.  If this is done
by repeating many complete cyclic periods, one additionally has `L>>N`.
That implementation does accomplish the transfer, but it also gives

```text
average_t x_t x_(t+N)=1-o(1),                         (17)
```

so the period lag `N` is already a twofold obstruction.  The hypothesis
`L>>N` is essential for the `1-o(1)` in (17).  A single period does not fix
the point: its boundary loss is `O(D/N)`, and the discrete logarithm `b`
need not be `o(N)`.  Likewise, a sign shared over an entire
macrosegment changes (16) to that sign away from macrosegment boundaries,
but leaves the period obstruction on the macrosegment interior.  Giving
independent signs to individual periods can remove (17), but then the
triples which cross a period boundary no longer have the asserted common
sign, and their proportion need not vanish.

Accordingly, the cyclic LFSR law is a valid finite ingredient, but the bare
phrase "put a full period on a tall tower" is not yet a valid realization
lemma.  Any use below either assumes explicit preservation of the indicated
finite-dimensional cyclic law in the limiting process, or includes a
linear macrosegment and boundary estimate.

This finite input is not enough.  It has a further relation which survives
as a fixed-cylinder twofold obstruction.

## 5. The unavoidable LFSR block obstruction

Define `c_d modulo N` by

```text
gamma^(c_d)=1+gamma.                                   (18)
```

Choose its signed representative `tilde c_d` of least absolute value.  The
same trace calculation as in (16) gives

```text
x_t x_(t+1) x_(t+tilde c_d)=1                         (19)
```

for every phase.

**Lemma 5.1.**  If `d->infinity`, then

```text
|tilde c_d| -> infinity.                               (20)
```

**Proof.**  If `|tilde c_d|<=C` along a subsequence, then `gamma` satisfies
`1+u+u^(tilde c_d)=0`.  After multiplying by `u^C` when the exponent is
negative, this is a nonzero polynomial of degree at most `2C+1`.  The
minimal polynomial degree of `gamma` is `d`: a primitive element of order
`2^d-1` cannot lie in a proper subfield.  This is a contradiction for
`d>2C+1`.  QED.

Let `F_2(x)=f(x)f(Tx)`, a fixed length-two cylinder observable.  Suppose a
linear tower name has the law (19) away from a set of starting levels of
relative size `theta_d`, and suppose also that its complement, top loss, and
label error tend to zero.  Then (3), with the three coordinates rebased if
`tilde c_d<0`, gives

```text
integral F_2 (f o T^(tilde c_d)) dmu
 =1-O(theta_d+epsilon_d+(|tilde c_d|+1)/H_d)-o(1).    (21)
```

Thus, if the displayed error tends to zero and preservation of the LFSR
one-site and adjacent-pair laws gives

```text
integral f dmu=0,             integral F_2 dmu=0,
```

then (20)--(21) contradict twofold mixing.  This applies in particular if
the limiting stationary process preserves those marginal laws together
with the three-coordinate cyclic laws at the rebased shapes: stationarity
then gives (21) directly, without a tower-boundary argument.

The use of mixing for `F_2` and `f` adds no hypothesis: setwise twofold
mixing implies
`integral F (G o T^n)->(integral F)(integral G)` for bounded measurable
`F,G`, first by finite linear combinations of indicators and then by
uniform bounded approximation.

For the shared-sign noisy model `y_t=E x_t`, provided the same sign `E`
multiplies all three sites in the relation,

```text
y_t y_(t+1) y_(t+tilde c_d)=E.                        (22)
```

If `E` is independent of the LFSR phase (or, more generally, the one-site
and adjacent-pair means still tend to zero) and its empirical mean is
`rho!=0`, then

```text
integral [f(f o T)] (f o T^(tilde c_d)) dmu
 = rho+o(1),                                           (23)
```

again contradicting mixing because the two fixed observables have product
of means `o(1)`.

This proves the following strict, but deliberately conditional,
compatibility theorem for the proposed ingredient:

> Any nested construction which preserves the LFSR relation (19), or its
> common-sign version (22), with vanishing linear boundary/error terms at
> unbounded degrees imports a fixed length-two-versus-one correlation at
> lags tending to infinity.  It cannot be twofold mixing, regardless of how
> well its single coordinates are pairwise independent.

Sparse correlation spikes are compatible with weak mixing in principle, so
this obstruction targets ordinary mixing and does not by itself disprove
weak mixing of a separately specified construction.

## 6. Whole-word nesting preserves too much

Suppose periodic process laws `nu_k` are nested by copying complete LFSR
words, and the final process law `nu` preserves the stage-`k` block law with

```text
d_TV((nu)_[0,N_k), (nu_k)_[0,N_k)) <= zeta_k -> 0.    (24)
```

This certainly preserves the desired triple in (16), but it also preserves
the cylinder relation (19), since that relation lies in the same block once
the signed exponent is rebased.  Thus (21) survives with error
`O(zeta_k)` (and (23) does so in the common-sign version).

Weak local convergence of `nu_k` on each **fixed** window avoids this
conclusion, but then it does not preserve the moving triple at `(a_k,b_k)`.
To retain the desired defect while discarding (19), a later stage must
selectively alter the long stage law rather than copy it.  The LFSR finite
model supplies no rule accomplishing that selection.

## 7. Why naive rank-one stacking cannot hide the defect

In a standard rank-one construction, a new tower word is made from inherited
copies of the old word separated by spacer symbols.  Consider three aligned
copies of a balanced old word `w`.  At equal within-copy coordinate `j`,

```text
w_j w_j w_j=w_j,                                      (25)
```

so the aligned triple average is the mean of `w`, which tends to zero.
Complementing whole copies would require relabeling inherited levels or
introducing additional tower types.

Using three identical copies at different within-block offsets can replicate
an old triple relation.  A positive density of two aligned identical copies
then contributes the same positive density to a pair correlation at their
block displacement.  In the usual random-spacer calculation the remaining
terms are `o(1)`, so this contribution is a genuine pair spike.  The bare
alignment observation alone does not exclude a deliberately engineered
cancellation by the other terms; such a cancellation would have to be
verified at every lag by (13).  Randomizing the alignment to make all those
pair terms small also destroys the aligned triple unless three
pairwise-independent block **types** are available.

Hence any successful counterexample construction would have to leave finite
rank.  A growing library of block types coupled pairwise independently but
not jointly is a natural way to try this, but the number of named subblocks
at a stage is not by itself a proof of the transformation's rank.  The
rigorous exclusion is the special-class theorem: mixing finite-rank
transformations mix of all orders.  A viable realization would therefore
need a genuinely infinite-rank limit together with the all-lag estimates
(12)--(13).

The imported theorem here is only the finite-rank special-class theorem for
probability-preserving `Z`-actions: V. V. Ryzhikov, *Joinings and Multiple
Mixing of Finite Rank Actions*, Funct. Anal. Appl. 27 (1993), 128--140,
DOI `10.1007/BF01085983`.  It does not apply to positive local rank in
general, nor does it supply a finite-rank approximation argument for an
infinite-rank construction.

This also audits a common false success mode.  If a claimed construction is
rank one and the proof of twofold mixing is valid, then its persistent triple
defect contradicts the established rank-one multiple-mixing theorem; one of
the tower estimates must have failed.  This conclusion uses the cited
special-class theorem, not the elementary alignment calculation alone.

## 8. Finite-stage pairwise-independent block couplings exist

There is no obstruction at one finite stage.  Take
`W=GF(2)^L` with Haar distribution.  For independent `U,V in W`, the triple

```text
(U,V,U+V)                                              (26)
```

has product two-word marginals and a deterministic coordinatewise XOR
relation.  This can be put into one completely explicit linear name.  Draw
independent pairs `(U_j,V_j)`, `1<=j<=K`, and concatenate

```text
U_1,V_1,U_1+V_1, U_2,V_2,U_2+V_2, ...,
U_K,V_K,U_K+V_K.                                     (26a)
```

Encode bits as signs and take `A=L`, `B=2L`.  Starting in a `U_j` block,
the three aligned signs have product one.  Starting in either of the other
two block phases, the expected product is zero.  Hence the expected
normalized triple sum is `1/3+O(1/K)`.  Every aligned pair at lag `L` or
`2L` has product law (for example `(V,U+V)` and `(U,U+V)` do), so its
expected centered pair sum is zero.  Bounded differences, or just the
second-moment method followed by a union bound for these finitely many
statistics, gives a deterministic choice with triple moment `1/3-o(1)` and
pair moments `o(1)` as `K,L->infinity`.  Since the name length is `3KL`,
the tower top loss for the shape `(0,L,2L)` is `2/(3K)`.  Formula (3)
therefore transfers a genuine separated finite-stage XOR bias to a tower.

Taking `W` instead from an LFSR name space imports the Section 5 relation
whenever the copied blocks preserve it on `1-o(1)` of starting positions;
for a single cyclic period the boundary qualification in Section 4 is still
required.  Taking unrelated word spaces at successive stages avoids that
particular algebraic relation but creates the nesting problem:

1. inherited labels cannot be overwritten on a fixed positive fraction by
   (5)--(6);
2. copying complete old words preserves their unwanted long-block
   dependencies;
3. using unboundedly many new word types creates a compatibility problem not
   captured by the one-stage coupling (and does not, by itself, certify the
   rank of the limit); and
4. finite-stage pair marginals do not provide the uniform all-lag cylinder
   estimates (13).

Thus finite process realizability is strictly weaker than realization in one
fixed mixing process.

## 9. Arbitrary noise masks and the exact remaining compatibility

Multiplying an LFSR word by an arbitrary mask `e_t` changes (16) and (19) to

```text
y_t y_(t+a) y_(t+b)=e_t e_(t+a) e_(t+b),

y_t y_(t+1) y_(t+tilde c_d)
 =e_t e_(t+1) e_(t+tilde c_d).                         (27)
```

A mask can therefore keep a nonzero bias in the first line while making the
second line unbiased.  The four-bit soft-cycle model from the multiscale
round shows this locally even with all vertex pairs independent.  Hence
Lemma 5.1 does not rule out every noisy modification.

But constructing one nested family of masks must satisfy simultaneously:

```text
|average e_t e_(t+a_k)e_(t+b_k)| >= delta             (28)
```

at infinitely many inherited scales, zero asymptotic correlations for every
fixed pair of mask cylinders at all large lags, a valid preservation
mechanism such as the ledger (5)--(10), and the extension of one fixed finite
partition.  Iid unbiased
masks make the left side of (28) vanish, while one common sign on every
tested relation retains the unwanted block relation.  Stage-dependent masks
which are replaced at each scale
violate the fixed-partition ledger unless their changes tend to zero, in
which case they cannot install an independent constant defect by (6).

Proving that every compatible mask family must retain some fixed-cylinder
pair obstruction would resolve the target for this construction class.  No
such theorem follows from pairwise mask statistics alone.  In particular,
iid unbiased masks make the left side of (28) concentrate near zero, while a
single sign shared across each tested triple retains the unwanted relation;
these two extremes do not exhaust compatible dependent masks.  Ruling out
all intermediate masks is the unresolved synchronization step.

## 10. Quantitative invariants sufficient for a perturbative induction

One standard perturbative cutting-and-stacking realization would be complete
if it exhibited, at every stage `k`, all of the following with explicit
summable errors:

```text
(i)   a tower of height H_k and complement epsilon_k;
(ii)  a fixed inherited binary labeling, changed on eta_k^P -> 0;
(iii) a new separated shape 0<a_k<b_k<<H_k;
(iv)  triple defect at least delta-O(epsilon_k+b_k/H_k);
(v)   estimates (13) for every A,B in C_k at every lag in
      [N_k,N_(k+1));
(vi)  tail bounds
      k (N_(k+1)+k) sum_(j>k) eta_j^T=o(epsilon_k) and
      k sum_(j>k) eta_j^P=o(epsilon_k);
(vii) preservation of every earlier triple defect under the same tails.
                                                                  (29)
```

The factors `k` in (vi) are essential: a pair of `Q_k` cylinders contains
`O(k)` shifted labels, and changing the transformation changes their
iterates by the union bound (8).  They can be absorbed into a faster choice
of stage errors, but cannot simply be omitted.

Every LFSR/shared-noise proposal satisfying the preservation hypotheses of
Section 5 fails item (v) by (21) or (23).  Whole-word nesting fails for the
same reason.  Constant relabeling fails (ii) and (vi).
Standard rank-one copying either loses (iv) or violates (v).  Verifying
(v) only outside the tower heights, on a density-one set, or along a chosen
subsequence proves less than mixing.

## 11. Outcome of the constructive round

No mixing counterexample has been constructed.  The strongest rigorous
compatibility conclusion is the LFSR block obstruction (18)--(23): nesting
the exact finite laws that make pairwise independence and noisy XOR most
transparent also preserves a fixed length-two relation, and therefore
creates sparse nonzero pair-correlation spikes at lags tending to infinity.

The tower estimates additionally rule out:

- installing independent defects by nonvanishing relabeling;
- preserving whole finite LFSR process laws;
- naive random-spacer aligned-copy rank-one embeddings (with the general
  rank-one exclusion supplied by the cited special-class theorem); and
- claims based only on single-symbol, subsequential, Cesaro, or
  density-one decorrelation.

Within the nested-word perturbative framework analyzed here, the only
surviving possibility is an increasing-rank system with scale-dependent
masks or block couplings that selectively preserves the chosen triple
biases, destroys every fixed-cylinder LFSR relation, satisfies the
time-weighted perturbation ledgers (or supplies an exact replacement for
them), and proves the all-lag estimates (13).  Producing exactly those
compatible words is a finite-process formulation of the original
multiple-mixing problem, not a completed construction.

## 12. Independent audit record

Two independent audits checked the core round.  The
configuration-compatibility audit confirmed the polynomial proof of
`|tilde c_d|->infinity`, the rebasing of a signed `c_d` into an `N`-block,
the implication from (24) to the fixed cylinder obstruction, the treatment
of negative lags, and the all-interval finite-algebra criterion.  It found
one overstatement in the first draft: the period spike (17) needs
macrosegment length `L>>N`, not merely `L>>D`.  Section 4 now states that
hypothesis explicitly.  The cube/exchangeability audit independently
confirmed Sections 4--8, including the three phases of the explicit
`U,V,U+V` concatenation and its top loss `2/(3K)`.  It also confirmed the
essential limitation already recorded in Section 8: those pair checks cover
only lags `L,2L`, not all-lag mixing.  Neither audit found an error in the
separate obstruction (18)--(24).
