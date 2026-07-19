# Independent audit of frozen R-669

## Verdict

`REJECT` pending two wording repairs.  The mathematical core audited below
survives; neither defect changes Propositions 8.1, 11.1, or the packing
inequality (12.3).

## Exact defects

1. Lines 497--500 say that (12.3) prevents positive graph-root mass at every
   member of a countable catalogue.  This is false without a uniform or
   nonsummability qualifier.  Let the normalized roots `J_s` be pairwise
   singular and put

   ```text
   eta = sum_(s>=1) 2^(-s) J_s.
   ```

   Then the Lebesgue-decomposition coefficient relative to `J_s` is exactly
   `alpha_s=2^(-s)>0` for every `s`, and `sum_s alpha_s=1`.

   Minimal repair: replace "positive graph-root mass" by "a uniformly
   positive graph-root mass" (or "a nonsummable amount of graph-root mass").

2. The heading at line 459 and the sentence at lines 488--495 call

   ```text
   eta_theta=(1-theta)J_(n^0)+theta J_(n^1)
   ```

   a singular deformation.  For `0<theta<1`, `eta_theta` is not singular to
   either endpoint.  Relative to `J_(n^0)`, its absolutely continuous mass is
   `1-theta` and its singular component is `theta J_(n^1)`; relative to
   `J_(n^1)` the two masses are reversed.  The phrase is not defined as a
   special term elsewhere in the report.

   Minimal repair: use "an exact invariant deformation with singular
   component `theta J_(n^1)` relative to `J_(n^0)`" and adjust the heading to
   "Exact finite deformation with a singular component ...".

## Surviving checks

- Signed chronological rerooting preserves the correlation and handles
  negative times after a fixed-permutation subsequence.
- The maximal-level identity is exact because singleton maximal shells have
  zero conditional expectation.  The pair estimate and
  `sum_(S superset {i,j})2^(|S|-2)=3^(r-2)` are correct.
- `K->infinity` is taken for a fixed tuple; Parseval and Cauchy--Schwarz make
  the infinite collision ledger finite.  The finite bad-row statement chooses
  `K_m` only after `m`.
- The Bernoulli cycle has zero proper Walsh moments, top moment one, and two
  incident edges at the last radial shell for every centre.
- The finite-table fibre, radial endpoint, nonbinary dimension, and the
  limit/prelimit distinction are correct.
- Strictly positive, full-column-rank product channels preserve proper product
  marginals, give full support, and inject the top signed direction.
- Each graph law is isomorphic to `T`; ergodicity kills invariant zero-mass
  signed measures absolutely continuous with respect to it.
- The Folner sign, exact L1 boundary identity, fixed-reader gain, and order of
  limits are correct.
- The invariant Lebesgue decomposition, passage of affine marginal
  constraints, and `2(1-alpha)` bound are correct.
- Distinct normalized graph roots are mutually singular for a nontrivial
  mixing automorphism, and countable additivity proves only
  `sum_s alpha_s<=1`.
- The explicit two-shape Walsh compiler has zero selected proper moments,
  top coefficients `1/64` and `1/32`, and the stated supremum budgets.

## Tool checks and frozen state

- `python3 verify_r669_independent_mechanism.py`: passed.
- `python3 -m py_compile verify_r669_independent_mechanism.py`: passed.
- no whitespace error was reported by the no-index diff check.
- report SHA-256:
  `be62006ed22cf83148af4128c8b100a816fd0a24bdcbb668b9bd467765324846`.
- checker SHA-256:
  `7d0306c779d84158868aaddcd64c23ea84b0a1e40ccd7ff148f4571f2d21c2ed`.

The frozen report and checker were not edited.
