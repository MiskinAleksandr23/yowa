# R-698 repair re-audit addendum

## Verdict

**ACCEPT the repaired primary at SHA-256**

```text
b519705127a0933d53582cf2bbf039b7515a79ea786380e962a33374e70cfbe5  exposed_residual_r698.md
```

The original hostile audit and its **REJECT** verdict remain the correct
record for the earlier primary hash
`321085d7ce73d8db2edd6d4d8ca48dadd4cc3e0b67b179abb6c1ca618311ad75`.
This addendum changes the verdict only for the repaired hash above.

## Repair check

The rejected Section 6 sentence formerly assumed width `<r` only in the
current top/oldest axis.  The repaired statement now requires

```text
width < r in every chronological coordinate,
```

and gives the equivalent slice formulation: every nonzero slice produced
by the recursion has width `<r` in its next oldest coordinate.  This is the
missing inductive hypothesis.

Indeed, decompose a deterministic Walsh character into its nonzero slices
over the current oldest slabs.  Fewer than `r` slices are used, so their
joint marginal is a product of copies of `mu_(n-1)`.  A product of
independent unit-modulus slice characters can be constant only if every
slice character is constant.  Restricting to a slice cannot increase any
remaining coordinate width.  The repaired all-coordinate premise therefore
applies again in `mu_(n-1)`, and induction reaches the trivial base kernel.

The parity tower from the hostile audit is now placed at exactly the right
boundary.  Its deterministic character has top width one but full width
`r` in the next coordinate, so it refutes only the explicitly disclaimed
top-axis-only version and not the repaired lemma.

The report also correctly retains the application scope: the R-698
eight-cell residual lies over four complete-address endpoints, hence has
width at most four in every row and column address digit.  It satisfies the
repaired thinness premise for `r>=5`.  What remains unproved is the physical
same-source/oldest-axis provenance of the recursive square law, not the
finite width induction.

## Reconfirmed material

The prior hostile audit already independently accepted, and the re-audit
reconfirms:

1. R-485 licenses the rightmost `theta_d` letter (`m_d` evaluated first);
   selecting an earlier exposing coordinate would use the unresolved `HA`
   operation or reverse the R-435 ordered limits.
2. Complete-address injectivity is equivalent to empty intersection of the
   coordinate matching edge sets.
3. The four occurrence endpoints of the residual generate exactly the two
   disjoint `2x2` rectangles, hence eight tensor cells.
4. No singleton in a matching coordinate is equivalent to invariance of
   the four-set under its mate involution.
5. `(Q,P)` is a minimal depth-two chronological counterhistory for every
   `r>=3`; `(P,Q,P)` is the first such continuation of the fixed `(P,Q)`
   prefix.
6. A four-cycle component gives a no-coordinate counterhistory for every
   `r>=4`.
7. The exhaustive edge-disjoint/no-coordinate counts are respectively
   `8/0`, `60/4`, and `544/16` for `r=3,4,5`.
8. These conclusions reject only the exposed-coordinate repair.  They do
   not construct a bad residual in one mixing automorphism and do not reject
   the corrected recursive-thin route if its physical provenance is later
   proved.

Both the primary and independent checkers pass unchanged.  The independent
checker deliberately retains its parity-tower test; that test now confirms
the sharp boundary stated in the repaired report.

**Final repaired status:** accepted with no remaining theorem-level or
scope defect found.
