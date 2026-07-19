# Artifact and registry audit: R-690--R-698

Audit snapshot: 2026-07-16 22:50 UTC.  Existing artifacts were not edited.

## Verdict

The current primary and audit checkers all pass.  Every current SHA-256
manifest passes except the intentionally superseded pre-repair R-698 audit
manifest.  I found no scope overclaim in the current mechanism-map summaries
or reservation rows.  There are three bookkeeping items:

1. `audit_r698_exposed_residual.sha256` is stale: it records the old primary
   hash `321085d7...`, while the repaired primary is `b5197051...`.  The
   replacement `audit_r698_exposed_residual_repair.sha256` passes in full and
   includes the repair addendum.  The old manifest should be labelled
   superseded (or omitted from any blanket `sha256sum -c` run).
2. R-690 and R-692 have no standalone `.sha256` manifests.  Their four hashes
   apiece are recorded in `registry.md`, and every recorded hash matches the
   current file.
3. `registry.md` has detailed `###` entries with hashes through R-695, but no
   detailed entries for R-696, R-697, or R-698.  Its top mechanism map and
   `RESERVATIONS.md` do contain current rows.  R-697 and repaired R-698 are
   correctly marked completed/registered; R-696 is correctly still marked
   primary frozen / hostile audit active at this snapshot.

## Checker run

All of the following exited zero:

- R-690: primary and independent-audit checkers.
- R-691: primary and independent-audit checkers.
- R-692: primary and independent-audit checkers.
- R-693: repaired primary and hostile-audit checkers.
- R-694: primary and independent hostile-audit checkers.
- R-695: primary and independent-audit checkers.
- R-696: primary checker.
- R-697: primary and independent hostile-audit checkers.
- R-698: repaired primary and independent hostile-audit checkers.

This is 17/17 current checker programs passing.  In particular, the slower
R-690 and R-696 enumeration ledgers were rerun, not merely hash-checked.

## Manifest run

Passing manifests:

- `audit_r691_configuration_ghost.sha256`
- `audit_r693_cp_rematching.sha256`
- `audit_r693_cp_rematching_repair.sha256`
- `audit_r694_cyclic_bispectrum.sha256`
- `audit_r695_positive_mass_cocycle.sha256`
- `audit_r697_walsh_kernel_salvage.sha256`
- `audit_r698_exposed_residual_repair.sha256`
- all primary manifests for R-693 through R-698

Expected obsolete failure:

- `audit_r698_exposed_residual.sha256`: only
  `exposed_residual_r698.md` fails, because that file was repaired.  Its
  checker and original audit hashes still match.  The repair manifest is the
  authoritative replacement and passes all five entries.

No standalone manifest exists for R-690 or R-692.  R-691 has a combined
primary/audit manifest but no separate primary manifest.

## Registry and scope consistency

- R-690--R-695: status, scope, filenames, and embedded hashes agree with the
  accepted primary/audit artifacts.  The repaired qualifications are present:
  R-690 affine orientation/row-span/majority scope; R-692 window-first shape
  quantifier; R-693 residual faithfulness is conditional; R-694 is only a
  finite-cycle no-go; R-695 is only a cocycle/reader-architecture no-go.
- R-697: both registry files retain the literal inherited oldest-slab
  hypothesis and the unresolved common-square provenance gap.  No universal
  implication is claimed.
- R-698: both registry files reflect the repaired every-coordinate width
  premise, not the rejected top-axis-only premise.  The core chronological
  counterhistories are stated as a negative result, not a mixing counterexample.
- R-696: the registry summary does not claim a solution of the nonlinear
  positive orthogonal-address optimization or of bad-row extraction.  Its
  active-audit status was accurate at the snapshot time.

## Formatting check

`git -C /root/math diff --check` produced no diagnostics.  However,
`rokhlin/` is currently untracked as a directory, so Git's diff check does not
inspect these artifacts; this result is not a substantive whitespace audit of
the new files.
