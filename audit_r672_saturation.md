# Independent adversarial audit of R672

Date: 2026-07-16 UTC.

Audited files:

* `soft_certificate_persistence_r672.md`;
* `verify_r672_soft_certificate_persistence.py`;
* the comparison claims against `multi_shape_fourier_pressure_r404.md` and
  `joint_syndrome_entropy_r592.md`.

The audit was performed without editing the R672 report.

## 0. Verdict

**The mathematical content of Lemma 2.1, Lemma 4.1, Theorem 4.2, and
Corollary 4.3 survives the audit.**  I found no finite counterexample and no
quantifier loss in the passage from a fixed iid syndrome to ordinary decay
for every fixed-weight separated Laurent row.

There is one genuinely invalid/ambiguous sentence in the Laurent addendum
to Lemma 2.1: one cannot in general multiply a pre-existing division
identity by monomials so as to normalize the fixed divisor and each
dividend independently.  This does not damage the theorem, because the
legal operation is to normalize first and then perform a fresh Euclidean
division.  Exact replacement text is given in Section 3 below.

There is also one exposition repair needed if (0.6) is to be read without
consulting R671: the endpoint argument `|c_j|=1` should explicitly produce
the fixed-lag eigenrelation and invoke centeredness.  The argument is valid,
but is currently only named.  Exact replacement text is given in Section 6.

The entropy-rate and exact-saturation steps are correct.  They are prior
R592 content, as R672 says.  R672's genuine increment is the fixed-remainder
conditional-reader step: iid attenuation is extended from multiples of the
fixed filter to all separated fixed-weight shapes.  This increment is not
already contained in R404 or R592.

An independent checker,
`verify_audit_r672_saturation.py`, passes.  It searches cancellation patterns
with sparse quotients whose exponents range farther than the primary
checker's bit masks, exhibits why the additive `D` is necessary, and checks
the finite-block bijection behind entropy-rate preservation.

## 1. Lemma 2.1: full cancellation audit

Write the quotient support as

```text
a_1<...<a_k
```

and cut it at gaps larger than `D`.  For a cluster `C` with `k_C` sites,

```text
span(C)<=(k_C-1)D,
supp(PA_C) subset [min C,max C+D].
```

The first and last coefficients of `PA_C` are nonzero: over
`F_2[u]` the extreme terms of a product of two nonzero polynomials cannot
cancel.  Distinct cluster intervals are disjoint because the gap at a cut
is strictly larger than `D`.

There are then exactly two cases.

1. Some cluster interval misses `[0,D)`.  Its two extreme terms cannot be
   touched by the remainder or by another cluster.  They survive in `F`
   at distance at most

   ```text
   span(C)+D<=k_C D<=wt(A)D.
   ```

2. Every cluster interval meets `[0,D)`.  Polynomial quotient exponents
   are nonnegative, so the first exponent of each such cluster is at most
   `D-1`.  Hence a cluster of size `k_C` ends by `k_CD-1`, and all of
   `PA+R_0` is contained in

   ```text
   [0,(wt(A)+1)D-1].
   ```

This proves (2.3), including arbitrary cancellations between `PA` and
`R_0`.  The case `A=0` gives `F=R_0`, whose support lies in `[0,D)`, so it
also satisfies the asserted bound whenever it has at least two terms.

The estimate is uniform in the remainder; fixedness of `R_0` is not needed
for quotient-weight growth.  Fixedness is needed later only to obtain one
fixed conditional reader.  In particular,

```text
wt(A_m) >= sep(F_m)/D-1
```

holds before selecting a remainder subsequence.

The additive `D` cannot be deleted.  For every `D>=2`, take

```text
P=1+u^D,
A=u^(D-1),
R_0=1+u^(D-1).
```

Then

```text
PA+R_0=1+u^(2D-1),
sep(PA+R_0)=2D-1>D wt(A).
```

Thus the R404 multiple-only estimate really does require an extra
remainder-collision allowance; R672's `(wt(A)+1)D` is sharp up to one in
this family.

The independent checker exhausts all normalized divisors through degree
five, every remainder, and every quotient of weight at most three with
sites in `[0,24]`.  It found no violation.

## 2. The conditional-reader identity

Once a normalized row has the fresh division

```text
P_m=A_mP+R_m,
```

the sign-character rules give pointwise

```text
chi_(P_m)(X)=chi_(A_mP)(X)chi_(R_m)(X)
            =chi_(A_m)(Phi_PX)chi_(R_m)(X).
```

For a fixed remainder `R`, conditional expectation onto
`B_W=sigma(W_t:t in Z)` therefore yields

```text
E chi_(P_m)(X)
 =E[chi_(A_m)(W) E(chi_R(X)|B_W)].
```

No independence between the lift/fiber coordinate and `W` is used.  The
reader is an arbitrary element of the unit ball of `L^2(B_W)`.  This point
is what makes R672 stronger than the primitive uniform-fiber calculation.

There are only `2^D` possible remainders, so there are only finitely many
possible readers.  A moving-reader counterexample such as
`H_m=chi_(A_m)(W)` is irrelevant: it cannot arise after one fixed divisor
has been chosen unless the remainder reader itself changes outside this
finite catalogue.

## 3. Laurent and signed-row normalization

The final Laurent paragraph of Lemma 2.1 should be replaced verbatim by:

> For Laurent rows, do not translate a pre-existing division identity.
> First normalize the fixed divisor once.  If
> `ell=min supp(P)`, put `bar P=u^(-ell)P`; then `bar P` is a polynomial
> with constant term one.  The process `Phi_(bar P)X` is an integer shift
> of `Phi_PX`, so iid-ness, its bias, and the two-sided sigma-field it
> generates are unchanged.  Independently for each dividend `F`, put
> `bar F=u^(-min supp(F))F`.  Stationarity preserves the character mean,
> while weight and internal separation are unchanged.  Now perform the
> fresh Euclidean division `bar F=A bar P+R`, with
> `A,R in F_2[u]` and `deg(R)<deg(bar P)`, and apply the polynomial lemma.

Indeed, from

```text
Phi_(u^kP)X at t = Phi_PX at t+k,
```

normalizing the fixed filter only reindexes its syndrome path.  A common
Laurent monomial applied to a row similarly shifts its character in time,
and invertible stationarity preserves its expectation for every signed
integer shift.  Taking `u^(-min supp(P_m))` separately for every row loses
neither negative-time nor interlaced configurations.  No reflection is
used.

The present sentence about multiplying `P`, `F`, and an existing identity
by the required monomials is not literally legal: generally `P` and `F`
have different lowest exponents, and translating them independently does
not preserve the old quotient/remainder identity.  Fresh division after
normalization is the complete repair.

## 4. Lemma 4.1

For any finite cylinder set `F`, independence of the coordinates outside
`F` gives exactly

```text
E[H_F chi_A(W)]
 =E[H_F chi_(A intersect F)(W)] b^|A\F|.
```

The error from replacing `H` by `H_F` is at most
`||H-H_F||_2`, and the remaining finite factor is at most
`||H_F||_2`.  Since finite-coordinate conditional expectations exhaust
the product sigma-field in `L^2`, choose `F` first and then use

```text
|A_m\F|>=|A_m|-|F| -> infinity.
```

This proves weak-nullity for arbitrary signed finite exponent sets; no
diameter, ordering, or separation assumption on `A_m` is being smuggled
in.  Negative `b` is removed by absolute values.  For `b=0`, the finite
factor is exactly zero once `A_m\F` is nonempty, as the report states.

The estimate is genuinely false at `|b|=1`, and the theorem correctly
excludes those endpoints.  It is also false for a monomial divisor in the
form needed by Theorem 4.2: if `P=1` and `X=W` is iid with nonzero mean
`b`, then `E X_0X_n=b^2`, not zero.  Thus the hypotheses
`D>=1`/nonmonomial and `|b|<1` are essential rather than cosmetic.

## 5. Theorem 4.2: ordinary, not merely subsequential, convergence

The report's subsequence criterion is correct.  The clean quantified form
is the following contradiction argument.

Suppose (4.7) fails.  Then there are `epsilon>0` and a subsequence
`m_k` such that

```text
|E chi_(P_(m_k))(X)|>=epsilon
```

for every `k`.  Normalize these Laurent rows legally as in Section 3.  Of
the finitely many Euclidean remainders, one remainder `R_0` occurs on an
infinite further subsequence.  Lemma 2.1 gives

```text
wt(A_(m_k))->infinity
```

on that further subsequence.  The reader

```text
H_(R_0)=E(chi_(R_0)(X)|B_W)
```

is now fixed, so Lemma 4.1 and the exact identity (3.5) force those same
coefficients to tend to zero, contradicting the displayed lower bound.
Therefore the whole original sequence converges to zero.

This proves an ordinary limit for every sequence.  It does not pass to a
single privileged subsequence, a density-one family, or a restricted sign
pattern.  Rowwise Laurent normalization covers arbitrary negative times,
and `sep(P_m)->infinity` is exactly the internal pairwise-separation
condition.  The argument is valid for every fixed finite weight `r>=2`.

## 6. Entropy rate, saturation, and endpoint cases

The imported entropy-rate statement can be checked directly.  Normalize
`P` so that its two endpoint coefficients are one and `deg(P)=D`.  For
each `N`, the map

```text
X_[0,N+D) -> (X_[0,D), (Phi_PX)_[0,N))
```

is a bijection: the initial `D` bits and each successive syndrome bit
determine the next source bit.  Hence, for every input law,

```text
H(W_[0,N))
 <=H(X_[0,N+D))
 <=H(W_[0,N))+D log 2.
```

After division by `N`, this gives `h(W)=h(X)`.  It is valid for arbitrary
stationary laws and does not assume uniform fibers, mixing, or positive
entropy.

For a stationary binary process,

```text
h(W)=lim_n H(W_0|W_(-1),...,W_(-n))<=H(W_0).
```

If equality holds, every finite conditional entropy in the decreasing
sequence equals `H(W_0)`.  Thus `W_0` is independent of every finite past.
Stationarity and the chain rule then make every finite block a product:
`W` is iid, including the degenerate endpoint laws.  Consequently the
exact-saturation implication quoted from R592 is correct.

For the strict-slack conclusion (0.6), the endpoint argument should be
made explicit.  Suggested insertion after the endpoint paragraph:

> In the balanced-sign context of (0.1), suppose `|b|=1`.  Then, on one
> countable conull set, every translated `P`-check equals the same sign
> `s`.  Choose the standard binomial certificate
> `QP=1+u^M`.  It gives
> `X_tX_(t+M)=s^wt(Q)=:epsilon` for every `t`, hence
> `X_(t+kM)=epsilon^kX_t`.  Since `E X_0=0` and `|X_0|=1`, the correlations
> along `kM` have modulus one, contradicting twofold mixing.  Thus every
> fixed member of the persistent family has `|c_j|<1`.

Now `h(X)=h(Phi_(P_j)X)<=H_2((1+|c_j|)/2)`.  Equality would make the fixed
syndrome iid; Theorem 4.2 would then force the entire separated tail
`c_m` to tend to zero, contradicting `c_m->rho!=0`.  Therefore the
inequality is strict for every fixed `j`, exactly as (0.6) claims.

This hard-endpoint proof uses centeredness from R141/R143.  Without that
context the blanket phrase “hard endpoint is nonmixing” would admit the
trivial one-point sign process, so the context should remain explicit.

## 7. Primitive saturation stress

For the uniform-fiber primitive lift with iid syndrome bias
`b in (-1,1)`, averaging a character over a cellular fiber gives zero
unless its polynomial belongs to `(P)`.  If it is `PA`, its character is
`chi_A(W)`, whose mean is `b^wt(A)`.  This verifies (6.1), including
negative `b` and `b=0`.

Both innovation symbols have positive probability.  The order-`D`
recurrence state runs on the full de Bruijn graph, which is irreducible and
has a self-loop; the chain is primitive.  The uniform state law is
stationary because each fixed innovation update is a permutation.  Thus
the stated iid saturation stress is a genuine all-orders-mixing finite
state process for every `-1<b<1`.  The checker correctly treats nonzero
remainders as Fourier-zero in this particular uniform-fiber model; R672's
theorem itself does not make that stronger assertion for arbitrary lifts.

## 8. Novelty comparison

The novelty ledger is accurate after the Laurent wording repair.

* R404 Lemma 4.1 proves
  `sep(gA)<=span(g)wt(A)` only for exact multiples, and R404 Theorem 4.2
  proves attenuation in the canonical uniform-fiber recurrence.  It has no
  arbitrary fixed remainder and no arbitrary conditional fiber reader.
* R592 proves finite-to-one entropy preservation and the exact-saturation
  implication “the fixed syndrome is iid.”  Its Theorem 7.1 then evaluates
  coefficients `gA`, which are measurable functions of that syndrome.  It
  does not evaluate a coefficient `gA+R` for nonzero remainder under an
  arbitrary stationary lift.
* R672 first proves that separated fixed-weight dividends have growing
  quotient weight even after arbitrary cancellations with a fixed
  remainder.  It then replaces the unknown fiber term by one fixed
  `L^2` conditional reader and uses iid weak-nullity.  Since the remainder
  catalogue is finite, this yields the full ordinary limit for arbitrary
  later shapes.

Thus the entropy identity and saturation trigger are prior art, the
primitive compiler is prior art, and the binomial endpoint is prior art.
The fixed-remainder conditional-reader theorem is the genuine R672
increment.  It remains strictly weaker than the target because a merely
near-saturated moving family supplies neither one fixed iid syndrome nor
one fixed reader.  The report does not conceal that remaining gap.

## 9. Checker audit

The primary checker passes.  Its components correctly test:

* all divisors through degree six, all remainders, and dense quotients in a
  bounded exponent window for Lemma 2.1;
* exact finite-cylinder factorization (4.4) for positive, zero, and
  negative rational biases;
* the primitive uniform-fiber Fourier formula;
* a representative data-processing/total-correlation inequality.

It does not by itself prove entropy-rate preservation or the ordinary-limit
subsequence criterion, but both have the short exact proofs above.  The
independent checker supplements it by testing far sparse quotient sites,
the near-sharp remainder cancellation, and every finite filter-block
bijection in its stated range.

Final audit classification: **PASS after the two explicit exposition
repairs (legal Laurent normalization and spelled-out balanced endpoint).**
No theorem-strength missing lemma is used inside Theorem 4.2 or Corollary
4.3.
