# Independent adversarial audit of R675

Date: 2026-07-16 UTC.

Audited files:

* `sparse_entropy_stability_r675.md`;
* `verify_r675_sparse_entropy.py`;
* `global_soft_parity_fourier_notes.md` (R092);
* `joint_syndrome_entropy_r592.md` (R592);
* `soft_certificate_persistence_r672.md` and its independent audit.

The source report and source verifier were not edited.  The independent
checker written for this audit is `verify_audit_r675_sparse_entropy.py`.

## 0. Verdict

**Theorem 1.1 and Theorem 2.1 are correct as stated.**  The sparse
relative-entropy estimate holds for arbitrary signed finite coordinate sets,
arbitrary finite alphabets, and nonergodic stationary laws.  The coefficient
`|A|-1`, the conversion factor `ln(2)`, the expectation form of Pinsker, and
the iid product factor in Theorem 2.1 are all correct.

**The exact sufficient diagonal is also correct, provided it is read as
(0.6), with cylinder functions as well as cylinder sets quantified and with
`eta_l -> 0` retained.**  No result in R675 proves that this diagonal exists.
The report's main status declaration correctly says so.  Equation (3.7),
however, records only the cardinality window and omits `eta_l -> 0`; the
sentence at line 323 saying that a sequence satisfying (3.7) is sufficient is
not literally correct.  This is a local quantifier repair, not a failure of
(0.6) or Theorem 2.1.

**The hierarchical thinning, arithmetic-progression certificate, common-gcd
finite-prefix compiler, and literal binary derivative-reader construction
survive the audit.**  In particular, the truth-table moments, all-orders
mixing, orientation recovery, entropy upper bound, strict positive slack, and
the scale-`L` residue decomposition are correct.

There is one proof-exposition gap in the derivative-reader discussion.
Pointwise continuity for each fixed cylinder, (4.24), proves that no one fixed
cylinder works as `theta -> 0`; by itself it does not prove that the minimum
number of cylinder coordinates tends to infinity.  The stronger cardinality
conclusion is nevertheless true here.  Section 6 below supplies a short
uniform Fourier bound that repairs it.

Final classification:

```text
Theorem 1.1:                         PASS
Theorem 2.1 / Corollary 2.2:         PASS
Sufficient diagonal (0.6):           PASS, not proved to exist
Cardinality shorthand (3.7):         REPAIR: retain eta_l -> 0
Thinning and AP/common-gcd algebra:   PASS
Binary derivative reader:            PASS, with one uniformity proof added
Original conjecture / moving diagonal: OPEN
```

Thus the theorem content is valid, while the diagonal needed for the original
one-fixed-source problem remains unproved exactly as R675's headline status
says.

## 1. Theorem 1.1: signed sets and nonergodic laws

Let `A={a_1<...<a_k}`.  For every stationary finite-alphabet process,
ergodic or not,

```text
h(W)=H(W_0 | W_(-1),W_(-2),...).
```

The chain rule and monotonicity under additional conditioning give

```text
H(W_A)
 =H(W_(a_1))+sum_(i=2)^k H(W_(a_i)|W_(a_1),...,W_(a_(i-1)))
 >=H(pi)+(k-1)h(W).
```

Nothing in this argument uses an ergodic decomposition.  In particular, the
invariant component can be measurable from the infinite past; conditioning
on the full past already incorporates that information.  Negative sites and
interlacing do not matter, because the finite set is simply sorted before the
chain rule is applied.

Since every coordinate marginal is `pi`, including in the nonergodic case,

```text
D_2(Law(W_A)||pi^A)=kH(pi)-H(W_A).
```

The usual support convention handles a one-site law with zero-probability
symbols: the process itself never uses those symbols, so no infinite KL term
is introduced.  For `k=1` both sides are zero.

The coefficient `k-1` is sharp.  A stationary first-order Markov chain on a
consecutive `k`-block has

```text
H(W_[0,k))=H(pi)+(k-1)h(W)
```

exactly.  The independent checker uses a positive primitive binary chain and
verifies that replacing `k-1` by `k-2` fails strictly.  It also checks the
theorem on a ternary primitive chain at signed sparse sites and on a
nonergodic mixture of two stationary Bernoulli laws.  No finite counterexample
was found because the displayed chain-rule proof is exact.

## 2. Theorem 2.1: exact constants and factorization

R675 measures divergence in bits.  With

```text
TV(P,Q)=(1/2)||P-Q||_1,
```

natural-log Pinsker says

```text
TV(P,Q)<=sqrt(D_nat(P||Q)/2).
```

For any real `f` with `|f|<=1`,

```text
|E_P f-E_Q f|<=2TV(P,Q)
               <=sqrt(2 D_nat(P||Q))
               =sqrt(2 ln(2) D_2(P||Q)).
```

This is exactly the constant in (1.7), (2.4), and (0.4).  The factor two
between total variation and a `[-1,1]` expectation must not be dropped.  The
independent checker gives a two-point perturbation for which the erroneous TV
constant fails and the R675 constant is asymptotically sharp.

For `B=A union F`, Theorem 1.1 gives

```text
D_2(Law(W_B)||pi^B)<=(|B|-1)_+ epsilon.
```

The tested function `g(W_F)chi_A(W)` lies in `[-1,1]`, so the preceding form
of Pinsker applies directly.  Under the product law, split the character into
the coordinates inside and outside the cylinder:

```text
E_(pi^B)[g(Z_F)chi_A(Z)]
 =E_(pi^F)[g(Z_F)chi_(A intersect F)(Z)]
    product_(t in A\F) E Z_t
 =b^|A\F| E_(pi^F)[g(Z_F)chi_(A intersect F)(Z)].
```

This is an equality before absolute values.  It remains correct for negative
`b`; the sign is discarded only in the final upper bound.  It also handles
arbitrary overlap between `A` and `F`.  If `A\F` is empty, the empty product
is one; if `b=0` and `A\F` is nonempty, the factor is exactly zero.

Replacing `H` by `G` costs at most `E|H-G|`, because the character has modulus
one.  There is no factorization involving the dependent reader `H`.  These
observations prove Theorem 2.1 exactly, including empty `A` or `F` and the
optional truncation of the whole bound at one.

The conditional-expectation observation (2.6) is also sound.  A bounded
version can be assigned on zero-law atoms while retaining `|H_F|<=1`; this is
why its `L2(pi^F)` norm is at most one even when `pi^F` sees atoms differently
from `Law(W_F)`.

## 3. The sufficient diagonal and its missing quantifier

The fully quantified sufficient statement is the following.  There must
exist sequences

```text
j_l<m_l,
F_l subset Z finite,
G_l=g_l(W^(j_l)_(F_l)),       |g_l|<=1,
```

such that, with the corresponding moving remainder reader,

```text
eta_l=E|H_(j_l,R_(j_l,m_l))-G_l| ->0,
|supp(A_(j_l,m_l))\F_l| ->infinity,
(|supp(A_(j_l,m_l)) union F_l|-1) epsilon_(j_l) ->0.
```

These are precisely the three conditions in (0.6).  They force all terms on
the right of (3.6) to zero:

* the first by the first displayed limit;
* the Pinsker term by the third;
* the product term because `beta<=1`, the unread count diverges, and
  `|b_(j_l)|` is eventually bounded by a number below one.

The last point implicitly needs `j_l -> infinity`.  It follows from the
listed conditions rather than requiring an extra assumption.  The unread
condition makes the union cardinality diverge.  Since every fixed
`epsilon_j` is strictly positive by R672, the third condition forces the
indices `j_l` to escape every finite set.  Hence `b_(j_l)->rho`, while
`m_l>j_l` gives `m_l->infinity` and `c_(m_l)->rho`.  The estimate would then
say `|rho|=0`, a contradiction.

The coarse cardinality clauses in (0.7) correctly imply the last two clauses
of (0.6):

```text
|A\F|>=|A|-|F|,
|A union F|<=|A|+|F|.
```

The problem is only the shorthand at (3.7).  Its three printed lines control
`|F|`, `|A|`, and the unread count, but do not say that `F` actually
approximates the reader.  Consequently the line-323 sentence should say

```text
One sequence satisfying (3.7), together with eta_l -> 0,
would already contradict c_m -> rho != 0.
```

or simply refer back to (0.6).

The omitted condition is logically independent.  For an explicit analytic
stress, let `W^(n)` be the fair stationary two-state Markov chain with second
eigenvalue `lambda_n=n^(-2)`.  Then

```text
epsilon_n=1-H_2((1+lambda_n)/2)=O(n^(-4)).
```

Take any `n`-site set `A_n`, put `F_n=empty`, and use the moving reader
`H_n=chi_(A_n)(W^(n))`.  Then

```text
|A_n|epsilon_n ->0,
|F_n|epsilon_n=0,
|A_n\F_n|=n->infinity,
```

so all cardinality clauses in (3.7) hold, but

```text
E[H_n chi_(A_n)(W^(n))]=1,
E|H_n-0|=1.
```

This family is not asserted to have the Laurent-remainder provenance of the
original problem.  Its role is only to show that the reader-approximation
quantifier cannot be inferred from the three cardinality clauses.

No input in R092, R592, R672, or R675 supplies `eta_l -> 0` simultaneously
with the cardinality window.  Therefore the moving diagonal remains open.

## 4. Hierarchical thinning

The thinning argument (4.2)--(4.3) is correct.  At the stage when a new row
`P_(n_l)` is selected, require

```text
sep(P_(n_l))
 >=max_(i<l) D_(n_i)(epsilon_(n_i)^(-2)+1).
```

This is possible because only finitely many earlier rows occur in the maximum
and the original separations tend to infinity.  Apply R672's quotient bound
to the fresh Euclidean division by each earlier normalized row:

```text
wt(A_(n_i,n_l))
 >=sep(P_(n_l))/D_(n_i)-1
 >=epsilon_(n_i)^(-2).
```

Multiplication by `epsilon_(n_i)>0` gives (4.3).  The estimate is uniform in
the Euclidean remainder; the remainder has to be frozen only when one wants a
fixed conditional reader, not for quotient-weight growth.

Thinning preserves separation, fixed arity, stationarity of the one source,
and convergence of the selected coefficients and slacks.  Therefore any
universal extraction theorem based only on those subsequence-stable
hypotheses would also have to work on the thinned family, where every cross
quotient overshoots the entropy window.  This is a valid quantifier
obstruction.  As R675 correctly emphasizes, it does not construct the
hypothetical original bad process.

The independent checker constructs a literal three-row hierarchy, performs
every GF(2) Euclidean division, and verifies (4.3) for every earlier/later
pair.  No finite cancellation counterexample was found.

## 5. Arithmetic progressions and the common-gcd compiler

Put `x=u^N`.  Over `F_2`,

```text
(1+x)(1+x+...+x^(r-1))=1+x^r.
```

Thus (4.5) is exact for every `r>=2` and every positive `N`; the certificate
has weight two.  R672's bound with divisor degree `(r-1)N` gives

```text
wt(A_(N,M))>=M/((r-1)N)-1,
```

so the cross quotient can be arbitrarily large while the same-row
certificate stays of weight two.  This is a genuine finite counterexample to
any proposed universal comparison between those two weights.

For the common divisor `g_r(u)=1+u+...+u^(r-1)`,

```text
(1+u)g_r(u)=1+u^r,
```

so `u^r=1` in `F_2[u]/(g_r)`.  When `gcd(N,r)=1`, multiplication by `N`
permutes the residues modulo `r`, and therefore

```text
g_r(u^N)=sum_(j=0)^(r-1)u^(jN)=0 mod g_r(u).
```

This proof remains valid for even `r` and non-squarefree `g_r`; it takes
place in the possibly nonreduced quotient ring and uses only the displayed
polynomial identity.  The independent checker exhausts `2<=r<=9` and a range
of coprime gaps.

Writing `P_N=g_ra_N`, choosing

```text
K=max_j wt(a_j),       b=rho^(1/K),       0<rho<1,
```

and using the uniform-fiber primitive recurrence gives

```text
E chi_(P_N)(X)=b^wt(a_N)>=b^K=rho.
```

The source is centered because the finite recurrence state is uniform, and
it is mixing of all orders because both innovation values have positive
probability and the finite-state transition graph is primitive.  As the
catalogue grows, the fixed-divisor separation bound forces `K->infinity`, so
`b->1` and no uniform mixing modulus survives.  The finite-prefix stress is
therefore correct and is not an infinite one-process counterexample.

One caveat should accompany the comparison with R592 at lines 620--623.
R592's positive finite-range Gibbs law biases any finite catalogue and is
stationary and mixing, but when the catalogue gcd is a unit R592 explicitly
does not guarantee a fair one-site marginal.  Thus it removes the common-gcd
restriction for finite bias realizability, not automatically for the full
centered normal form.  R675 does not literally claim fairness in that
sentence, so this is a scope clarification rather than a false algebraic
claim.

## 6. The literal binary derivative reader

### 6.1 Truth table and dependence

Using the conventional order `-1<+1`, (4.13) means

```text
f(---)=+1, f(--+)=+1, f(-+-)=-1, f(-++)=+1,
f(+--)=-1, f(+-+)=-1, f(++-)=-1, f(+++)=+1.
```

Exact enumeration gives

```text
E F_0=0,
E F_0F_1=1/4,
E F_0F_2=-1/4,
E F_0F_1F_2=1/4.
```

For `X_t=B_tF_t`, the latent variables used at time `t` are
`B_t,Z_t,Z_(t+1),Z_(t+2)`.  Sets more than two apart use disjoint iid latent
variables.  Hence `X` is stationary, fair, two-dependent, and therefore
strongly mixing and mixing through every finite order.  The identities

```text
E W_0=E X_0X_1=theta^2/4,
E X_0X_1X_2=theta^3/4
```

are correct.

### 6.2 Orientation recovery

For `W_t=X_tX_(t+1)`, the derivative path determines

```text
Y_n=product_(k=0)^(n-1)W_k=X_0X_n.
```

Therefore

```text
Y_nY_(n+1)Y_(n+2)=X_0 X_nX_(n+1)X_(n+2).
```

The process `X` is ergodic by finite dependence.  Birkhoff's theorem makes
the empirical average converge to `X_0 theta^3/4`.  For `theta!=0`, its sign,
corrected by the known sign of `theta`, recovers `X_0` measurably from `W`.
Thus (4.18) is literal, not just a nonzero correlation statement.

The global flip of an `X` sample has the same derivative but the opposite odd
triple statistic.  The two stationary lift laws are ergodic and distinct, so
they are mutually singular.  This is consistent with the measurable
orientation selector.

### 6.3 Entropy inequality and strict slack

On an `N`-block, keep the same fair `Z` law and compare the biased iid `B`
law with the fair `B` law.  At `theta=0`, multiplication by the fixed signs
`F_t(Z)` sends the conditionally iid fair `B_t` variables to an exactly fair
iid `X` block.  Data processing gives, in bits,

```text
D_2(Law_theta(X_[0,N)) || fair^N)
 <=D_2(Law_theta(B_[0,N)) || fair^N)
 =N[1-H_2((1+theta)/2)].
```

Since the left side is `N-H(X_[0,N))`, (4.21) and (4.22) follow.  The
derivative has a two-point kernel (or `2^L` points at scale `L`), so it
preserves entropy rate.  Consequently the upper bound in (4.23) is correct
and tends to zero with `theta`.

Strict positivity does not actually need the R092 canonicality lemma.  There
is a two-coordinate witness already present in the truth-table data:

```text
E W_0W_1=E X_0X_2=-theta^2/4,
(E W_0)(E W_1)=theta^4/16.
```

These differ for every `theta!=0`, so `W` is not iid.  Hence

```text
h(W)<=H(W_0,W_1)/2<H(W_0),
```

which proves `epsilon_theta>0` directly.  The R092 proof in the source report
is also valid: equality would make `W` iid, canonicality would kill every
off-ideal correlation with `X_0`, and density of finite `W`-characters would
contradict the recovered norm-one reader.

The original verifier checks the nonnegative entropy upper bound but does not
compute `h(W)` or independently verify strict positivity.  The independent
checker verifies the strict pair-entropy gap above for several positive and
negative rational values of `theta`.

### 6.4 Fixed cylinders versus bounded-cardinality cylinders

At `theta=0`, `X` is fair iid and its derivative orientation is fair over
every finite edge cylinder.  Finite-dimensional probabilities are continuous
at zero, so for each one fixed finite `F`,

```text
||E_theta(X_0|W_F)||_2 ->0.
```

This proves (4.24).  It proves pointwise failure of every fixed cylinder, but
an extra uniformity argument is needed to conclude that cylinders of a fixed
cardinality cannot move with `theta`.

That uniformity is available from the independent `B` layer.  For every
nonzero Laurent polynomial `q`,

```text
|E chi_q(X)|
 =|theta|^wt(q) |E chi_q(F)|
 <=|theta|^wt(q).
```

Let `P=1+u` and let `A` be a nonempty finite derivative character.  Since the
Laurent polynomial ring is a domain, `PA` is nonzero.  Evaluation at `u=1`
shows it has positive even weight, while `1+PA` has positive odd weight.
Thus, uniformly over the positions and shape of `A`,

```text
|E chi_A(W)|=|E chi_(PA)(X)|<=theta^2,
|E[X_0 chi_A(W)]|=|E chi_(1+PA)(X)|<=|theta|.
```

For a cylinder `F` of cardinality `K`, Fourier inversion on
`{-1,+1}^F` now gives

```text
P(W_F=w)>=2^(-K)[1-(2^K-1)theta^2],
|E[X_0 1_(W_F=w)]|<=2^(-K)(2^K-1)|theta|.
```

Whenever `(2^K-1)theta^2<=1/2`,

```text
||E(X_0|W_F)||_infinity<=2(2^K-1)|theta|,
```

uniformly over every `K`-site set `F`.  Therefore the best `L2` approximation
error tends to one uniformly over bounded-cardinality cylinders.  Any family
approximating `X_0` with error tending to zero must have `|F_theta|->infinity`.
This proves the report's intended rate-free complexity divergence, though no
bound involving `epsilon_theta` follows.

### 6.5 Scale `L`

For

```text
F_t=f(Z_t,Z_(t+L),Z_(t+2L)),       P=1+u^L,
```

all latent coordinates preserve their residue modulo `L`.  Different
residue classes use disjoint iid `B` and `Z` families, so they are independent
copies of the unit-scale process.  Interlacing identically distributed
stationary copies is stationary under the unit shift.  The process is
`2L`-dependent and hence still mixes through all orders.

The derivative graph is the disjoint union of `L` bi-infinite paths.  Its
kernel consists of one sign orientation on each path and has exactly `2^L`
elements.  On each residue, the same odd empirical statistic recovers the
corresponding base sign.  It therefore chooses the unique orientation that is
generic for the physical `X` law, and in particular recovers `X_0`.

The uniform Fourier repair above works verbatim with `P=1+u^L`: `P(1)=0`,
`PA` is nonzero of even weight, and `1+PA` has odd weight.  The independent
checker also counts exactly `2^L` orientations on finite unions of residue
paths and verifies disjointness of their latent-coordinate sets.  No scale-`L`
counterexample was found.

## 7. Audit of the supplied verifier

Running

```text
python3 verify_r675_sparse_entropy.py
```

prints the advertised pass line.  Its calculations are internally
consistent:

* the binary Markov kernels are stationary and use valid parameters;
* the sparse KL and consecutive-block equality tests are correct;
* the reader test uses a genuinely `[-1,1]` cylinder function and the exact
  bit-Pinsker constant;
* the negative-bias product equality is tested before absolute values;
* the derivative truth-table moments and finite-block entropy lower bound are
  correctly enumerated;
* the finite derivative orientation identities and fair endpoint fiber are
  correct;
* GF(2) multiplication, division, certificates, overshoot, and common-gcd
  quotient calculations are correct.

The artifact is appropriately described at its head as evidence rather than
a proof.  Its limitations are:

1. it tests only binary ergodic Markov laws for Theorem 1.1;
2. its derivative slack check establishes only that the displayed upper bound
   is nonnegative, not that the actual entropy-rate slack is strict;
3. its finite orientation algebra does not itself prove the ergodic limit;
4. its endpoint check uses consecutive derivative edges, not every finite
   cylinder shape;
5. its hierarchy uses explicitly artificial slacks, so it verifies the
   polynomial arithmetic rather than constructing one bad process.

None is a hidden theorem assumption.  The independent checker supplements
them with a nonergodic mixture, a ternary chain, a sharp Pinsker stress, the
missing-`eta` counterexample, a direct strict pair-entropy gap, the uniform
bounded-cardinality Fourier estimate, scale-`L` orientation counts, and a
fresh AP hierarchy.

Run it with

```text
python3 verify_audit_r675_sparse_entropy.py
```

It prints

```text
R675 independent audit checks: PASS
```

## 8. Novelty against R092, R592, and R672

The novelty claim should be kept modest, as R675 itself mostly does.

* R092 already states after (6.13) that the total correlation of any `K`
  coordinates is at most `K delta_m` and derives local iid convergence for a
  fixed multiplier.  The cardinality-instead-of-span observation is therefore
  registry prior art.  R675 sharpens the elementary coefficient to `K-1`,
  states the finite-alphabet/nonergodic/signed-set version cleanly, and tracks
  the bit-Pinsker constant.
* R592 Proposition 7.2 charges the length of a containing interval.  R675's
  replacement of span by the number of actually read coordinates is a real
  quantitative improvement for sparse quotients, but it does not remove the
  cardinality cost.
* R672 supplies the exact fixed-remainder identity and iid weak-nullity
  against one fixed conditional reader.  R675's Theorem 2.1 is the natural
  near-iid perturbation obtained by combining that identity with the sparse KL
  estimate.  It is useful and correct, but the moving reader and moving
  quotient require the new, still-unproved diagonal.

The literal derivative-reader stress and its vanishing strict slack give a
particularly concrete demonstration of reader nonuniformity.  It still uses
a process depending on `(theta,L)` and a weight-two filter.  It neither
duplicates nor solves the fixed-`r>=3`, one-source infinite-family problem.

Accordingly, R675 is best classified as a sharp continuation and synthesis of
the R092/R592/R672 entropy-saturation branch, not as an independent descent
mechanism and not as a solution of the original conjecture.

## 9. Recommended source repairs

No theorem needs to be withdrawn.  Four local edits would make the report
fully literal.

1. At lines 61--67, quantify the cylinder functions `G_l=g_l(W_(F_l))` as
   well as the sets `F_l`.
2. At line 323, replace “satisfying (3.7)” by “satisfying (3.7) together with
   `eta_l -> 0`,” or refer to (0.6).
3. After (4.24), either weaken “divergence of the necessary cylinder
   complexity” to “failure of every fixed cylinder,” or insert the uniform
   Fourier argument from Section 6.4 above to justify cardinality divergence.
4. In the verifier description, avoid suggesting that finite enumeration by
   itself proves strict entropy-rate slack or the ergodic orientation limit;
   the report's analytic arguments, supplemented by the direct pair witness,
   prove those facts.

With those repairs, the correct final message is unchanged: the span-free
sparse theorem is proved and sharp, the conditional-reader perturbation is
proved, and the diagonal required to use it on the unrestricted soft family
is still open.
