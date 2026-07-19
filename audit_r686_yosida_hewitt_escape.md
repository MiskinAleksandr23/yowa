# Independent hostile audit of R-686 — Yosida--Hewitt escape

**Date:** 2026-07-16 UTC

**Scope.**  This audit checks the frozen countable-charge, generalized-limit,
uniform-integrability, proper-pullback, parity, and moving-reader claims in
`yosida_hewitt_escape_r686.md`.  It deliberately does not promote a pure
finitely additive certificate into a fixed proper-role witness.

## Verdict and local repairs

The exact scoped conclusions survive.  Four local repairs were necessary.

1. The redirection estimate

   ```text
   |u+n_k(m)-n_j(m)| >= delta_m-R
   ```

   requires `j != k`.  For `j=k` its left side is merely `|u|`.  The report
   now states the distinct-role hypothesis explicitly.
2. Lemma 7.1 originally used `Z` both for an arbitrary countable target and
   for the integer lag space, and its converse referred to an integer.  It
   now uses an arbitrary countable discrete `Zeta`, tests singleton
   indicators, and mentions bounded intervals only in the specialization
   `Zeta=Z`.
3. In the layered Bernoulli stress, the role-zero reader has radius zero.
   What diverges at the row-diameter scale is the maximum radius of the joint
   reader catalogue.  The source now says exactly this.
4. The phrase “a uniformly-integrable nonzero component” in the frontier was
   not a quantified statement.  It is now the precise condition that, for a
   fixed full-support probability `q`, the response-weighted densities

   ```text
   G_m(s)=b(s)theta_m({s})/q({s})
   ```

   are uniformly integrable.  Since their integrals tend to `rho != 0`, this
   condition would force a nonzero response into a fixed finite `K_N` and
   contradict fixed-coordinate convergence.

None of these repairs supplies the missing localization.  After repair, the
package is an exact obstruction ledger, not a multiple-mixing proof.

## 1. Fixed transcript coordinates and the countable carrier

For fixed `r`, finite alphabet `A`, and complexity bound `N`, there are only
finitely many shapes, roots, query words, values, role sets, and terminal
outputs of complexity at most `N`.  Hence the displayed `K_N` really is a
finite exhaustion of the four-sector address space.

At a least failed order, every fixed proper set of roles has its ordinary
finite-block law converging in total variation to the independent law.  To
check the adaptive quantifier in Lemma 2.1, fix one transcript `s`.  It fixes
one finite cylinder `C_s` in a proper role set.  For an external seed `e`,
the event that the algorithm follows exactly `s` is either empty or `C_s`;
the set of seeds for which it is `C_s` may depend on `m`, but is independent
of whether the input law is `P_m` or `Q`.  Therefore

```text
|P_m(transcript=s)-Q(transcript=s)|
 <= |P_m(C_s)-Q(C_s)| -> 0.
```

Repeated inconsistent queries give the empty event under both laws.  A final
independent coin implementing a bounded output changes only the seed set and
not this estimate.  Thus even an `m`-dependent decision tree cannot turn
fixed proper offsets into a moving cylinder.  The lemma proves only
coordinatewise convergence; it gives no uniform bound over growing words or
offsets.

## 2. Atomic Yosida--Hewitt projection on a countable set

Let `theta` be a bounded finitely additive signed charge on the full power
set of a countable `S`, and set `a_s=theta({s})`.  For every finite `F`, choose
the signs of the singleton partition to obtain

```text
sum_(s in F)|a_s| <= ||theta||.
```

Hence `(a_s)` is absolutely summable and

```text
alpha(A)=sum_(s in A)a_s
```

is countably additive.  The remainder `gamma=theta-alpha` vanishes on every
singleton.  Since variation on a singleton is absolute value,
`|gamma|({s})=0`.  If a positive countably additive `lambda` satisfies
`lambda<=|gamma|`, then every `lambda({s})=0`, and countable additivity on the
countable carrier gives `lambda(S)=0`.  Thus `gamma` is purely finitely
additive.  Uniqueness of the Yosida--Hewitt band decomposition yields

```text
theta_ca(A)=sum_(s in A)theta({s}),
theta pure iff theta({s})=0 for all s.
```

This self-contained countable proof is all that the certificate application
needs; it does not import compactness, invariance, or topology.

A pure charge annihilates every finitely supported function.  Such functions
are uniformly dense in `c_0(S)`, and finitely additive integration is
continuous in the supremum norm, so it annihilates all of `c_0(S)`.  The
converse follows by applying the functional to singleton indicators.  Thus
the annihilator claim and the lower bound

```text
||theta_ca|| >= |theta(h)|/||h||_infinity,  h in c_0(S),
```

are exact, including for signed charges.

## 3. Free ultrafilters, Banach limits, and signed cancellation

Let `theta_m in l^1(S)` be uniformly bounded and let `K_N` be finite.  For a
free ultrafilter `U`, scalar ultralimits commute with continuous absolute
value and finite sums.  Consequently

```text
lim_U |theta_m|(K_N)
 =sum_(s in K_N) lim_U |theta_m({s})|
 =sum_(s in K_N)|lim_U theta_m({s})|.
```

Taking the supremum over the exhaustion gives exactly

```text
||theta_U^ca||
 =sup_N lim_U |theta_m|(K_N).
```

There is no exchange of the ultralimit with an infinite sum: the supremum is
taken only after the exact finite identity.  Freeness is relevant to escape,
not to this finite algebra; multiplicativity/point-evaluation of the scalar
ultralimit is what preserves absolute value.

For a positive shift-invariant Banach limit `B`, finite triangle inequalities
give only

```text
sum_(s in K_N)|B(theta_m({s}))|
 <= B(|theta_m|(K_N)).
```

The inequality can be strict.  With

```text
theta_m=(-1)^m delta_s,
```

shift invariance gives `B((-1)^m)=0`, so the countably additive projection is
zero, whereas `B(||theta_m||)=1`.  A free ultrafilter contains exactly one
parity class and instead gives coefficient `+1` or `-1`; its norm formula
still gives one.  This explicitly rules out the signed Banach-limit equality
and any inference from averaged total variation to surviving signed atoms.

For positive `p_m`, no coordinate cancellation is possible.  Finite
additivity of the generalized limit gives

```text
sum_(s in K_N)L(p_m({s}))=L(p_m(K_N)),
```

and monotone exhaustion of the nonnegative atomic series gives

```text
p_L^ca(S)=sup_N L(p_m(K_N)).
```

Therefore purity is equivalent to zero generalized-limit mass on every
fixed `K_N`.  Uniform tightness makes the right side equal the total mass for
every generalized limit.  Conversely, failure of uniform tightness supplies
`epsilon>0` and a subsequence `m_j` with

```text
p_(m_j)(S\K_j)>=epsilon.
```

For every fixed `N` and all `j>=N`, the mass outside `K_N` is at least
`epsilon`; a free ultrafilter on this subsequence therefore has pure mass at
least `epsilon`.  The positivity/tightness characterization is exact.

## 4. Uniform integrability, Komlos, and the response at infinity

With a full-support probability `q`, the density of a signed law is
`F_m(s)=theta_m({s})/q({s})`.  For a uniformly variation-bounded family,
uniform integrability implies uniform smallness of variation outside a
finite `K_N`, because `q(S\K_N)` can be made arbitrarily small.  Conversely,
after choosing a finite tight core, every density is uniformly bounded on
that core by the common variation bound divided by its least `q`-atom; only
the small tail can exceed a sufficiently high truncation level.  This proves
the discrete UI/tightness equivalence with all quantifiers in the report.

The spike `p_m=delta_(s_m)` at distinct escaping atoms has unit `L^1(q)`
norm, is not UI, and has pointwise-zero Cesaro limits along every distinct
subsequence while every Cesaro integral remains one.  On each fixed finite
`K_j`, all sufficiently late spikes vanish.  Hence Komlos convergence and
the biting lemma can lose the entire response in the exceptional tails; no
ordinary or weak limit with preserved mass follows without UI.

The repaired frontier condition (12.4) is now fully formal.  If
`G_m=b theta_m/q` were UI, choose `N` with

```text
sup_m sum_(s outside K_N)|b(s)theta_m({s})| < |rho|/3.
```

But every coordinate `theta_m({s})` tends to zero, so the finite response on
`K_N` tends to zero.  This contradicts `theta_m(b)->rho`.  Thus UI would
close the induction, but it is not obtained from bounded variation.  The
explicit charge

```text
theta_m=(delta_(s_m^+)-delta_(s_m^-))/2,
b(s_m^+)=1, b(s_m^-)=-1
```

has norm one, pure generalized limits, and response one, and is the exact
countermodel to the unlocalized bounded-response inference.

## 5. Proper pullbacks and fixed two-point tests

For a map `pi:S->Zeta` between countable discrete spaces, properness implies
that every epsilon-superlevel set of `q o pi` is finite whenever `q` is in
`c_0(Zeta)`.  Conversely, if a fibre `pi^(-1)({z})` is infinite, the
singleton indicator `1_{z}` is in `c_0(Zeta)` but its pullback is not in
`c_0(S)`.  Finite unions show that finite fibres are equivalent to finite
preimages of all finite sets.  This also covers empty or finite domains.  In
the integer target, finite-set properness is equivalent to finite preimages
of bounded intervals.

Mixing first gives

```text
<f,U^k g> -> 0 as |k|->infinity
```

for bounded centered simple functions.  Approximation in `L^2`, together
with unitarity of `U^k` and Cauchy--Schwarz, makes the approximation error
uniform in `k`; hence the claim extends to all `f,g in L^2_0`.  The resulting
profile is in `c_0(Z)`.  Its pullback through a fixed proper `pi` is in
`c_0(S)` and is annihilated by every pure charge.

The qualifiers are sharp.  A constant map has one infinite fibre and pulls
a nonzero singleton profile back to a constant.  On the whole shape cone,
the map `a -> a_i-a_j` is likewise nonproper: other coordinates can escape
while this lag remains fixed.  Along a fixed row spine on which every pair
difference tends to infinity, the same map is proper.  Allowing the map,
the two observables, or the readers to vary with `m` falls outside qualitative
twofold mixing and is not repaired by finitely additive integration.

## 6. Parity, one-shape compilation, and moving-reader scope

For both signs and every `|rho|<=1`, the law

```text
lambda_rho(x)=2^(-r)(1+rho product_i x_i)
```

is nonnegative, has total mass one, has all proper marginals equal to fair
product measure, and has top product expectation `rho`.  Summing over any
omitted coordinate cancels the interaction term.  At `rho=+1` and `rho=-1`,
flipping any one queried bit flips the exact hard-parity predicate, so an
exact bit-query decision tree for all `L` site constraints has every one of
the `rL` bits pivotal.  This is a statement in the specified bit-query model,
not a lower bound for arbitrary compressed observables.

The Walsh compiler has empty full symmetric difference and nonempty proper
symmetric differences exactly as claimed.  The primitive Markov compiler's
incoming sum cancels through the predecessor coordinate at zero, while all
allowed transition probabilities are at least `(1-|rho|)/2`; every target
block is reached in `K` steps, so the chain is primitive and its selected
shape has the soft-parity law.

Neither compiler persists with fixed readers along an escaping row.  Walsh
supports and Markov memory are chosen after the one target shape.  In the
layered Bernoulli construction there is one fixed all-orders-mixing ambient
shift, but the observable layer and cylinder offset depend on `m`; only the
maximum radius of the joint catalogue must diverge.  The stationary parity
tail is an abstract joining and is not asserted to be an off-diagonal limit
of one fixed family of observables.  These examples therefore test the
proposed intermediate lemmas without claiming a counterexample to multiple
mixing.

## 7. Quantifier and circularity audit

All surviving identities allow signed, negative, and interlaced times.  The
only asymptotic information about a proper transcript is ordinary
convergence for each fixed finite word.  No supremum over growing radii, no
density-one replacement, and no exchange of a generalized limit with an
infinite atomic sum is made.

For the actual bad shape law, the fixed response profile

```text
C_f(a)=integral product_i f_i o T^(a_i) dmu
```

is bounded but need not lie in `c_0(G_r)`.  Showing that it vanishes on every
fully separated tail is exactly the target multiple-mixing assertion.  The
Yosida--Hewitt decomposition supplies no reason for this profile to be in
`c_0`, no response-bearing countably additive component, and no fixed
proper-role atom.  Accordingly, the exact frontier remains:

> prove, from literal off-diagonal graph origin, that a nonzero full-role
> response has a nonzero response-bearing finite-complexity proper-role
> component.

That assertion would close the least-failed-order induction and is therefore
solution-strength.  It is not proved or silently used in R-686.

**Strongest surviving lemma.**  On a countable physical certificate space,
the countably additive part of a signed generalized-limit charge is exactly
the absolutely summable series of surviving singleton coefficients.  A free
ultrafilter has the exact finite-prefix variation formula; a shift-invariant
Banach limit has only the triangle-inequality upper bound.  The pure part is
exactly the annihilator of `c_0`, so every fixed two-point mixing profile
pulled back by a fixed proper address map is invisible to it.

## 8. Verification commands

```text
python3 verify_r686_yosida_hewitt_escape.py
python3 verify_audit_r686_yosida_hewitt_escape.py
python3 -m py_compile verify_r686_yosida_hewitt_escape.py \
  verify_audit_r686_yosida_hewitt_escape.py
git diff --check -- yosida_hewitt_escape_r686.md \
  verify_r686_yosida_hewitt_escape.py \
  audit_r686_yosida_hewitt_escape.md \
  verify_audit_r686_yosida_hewitt_escape.py
```

The two exact checkers cover both parity signs, signed atomic projection,
free-ultrafilter finite-prefix algebra, Banach cancellation, positive
tightness, `c_0` tail bounds, proper and nonproper pullbacks, the distinct-role
redirection edge case, UI/Komlos spikes, and the one-shape compilers.  They do
not encode the missing localization theorem.
