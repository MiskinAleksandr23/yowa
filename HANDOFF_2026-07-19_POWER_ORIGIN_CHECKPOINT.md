# Rokhlin multiple-mixing project: transfer checkpoint

Date: 2026-07-19 (UTC)

## Objective and honest verdict

Objective: decide whether every invertible p.m.p. `Z`-action which is
twofold mixing is mixing of every finite order under arbitrary signed,
fully pairwise-separated time configurations; construct and independently
audit a proof if one exists.

**The objective is not complete.**  No proof and no same-one-`T`
counterexample has been obtained.  The universal problem is still treated
as open.  The work below gives an audited reduction and identifies the
remaining theorem-strength input.

## Audited reduction now available

At a least failed order `r=s+1`:

1. `T` is mixing through order `s` and has zero entropy.
2. The nonzero top channel can be exposed, before row selection, on fixed
   fair centered signs `F_1,...,F_s`.
3. Literal packet rows

   ```text
   H_j(t)=product_(a=1)^s F_a(n_(a,j)+t)
   ```

   have a strict tail parameter `0<theta<1`; the norm-one branch is already
   excluded.
4. For any `s+1` rows, the monomial incidence matrix
   `M_(a,j)=z^(n_(a,j))` over `F_2[z,z^(-1)]` has a nonzero Laurent-kernel
   vector.  It gives an exact, root-free colored cycle with at most
   `(s+1)s!` shifted packet factors.
5. If the complete row processes could be realized as conditionally iid on
   one common system while retaining that moving cycle, a nonzero row
   polynomial would become conditionally deterministic.  The ratio of two
   replicas would obey a finite binary recurrence, hence be periodic.
   Original-system weak mixing would collapse the ratio, conditional iid
   would make the row kernel Dirac, and `theta=1` would contradict strictness.

Thus no further finite-arity sign algebra is missing.

## Exact remaining gate

For each fixed finite `s`, prove a **transversal moving-cycle
spatialization** for one fixed mixing zero-entropy transformation `T` and
one fixed infinite sequence of genuine power rows:

1. the `s+1` cofactor blocks live in distinct complete conditional-replica
   sigma-fields over one root;
2. their exact product-one identity survives at the row-dependent shifts
   which deliberately create endpoint collisions;
3. the ratio of two replicas is a reader on the original `T`, or its
   extension is relatively weakly mixing, so no nonconstant finite-period
   phase survives.

This gate implies `theta=1` and closes `G_s`.  Proving it for every finite
`s` finishes the least-failed-order induction.  Its `s=2` instance closes
only triple mixing, not all orders.

## Audited positive and negative results

The authoritative registry is `registry.md`.  The newest independently
audited bundles are:

- R-914/R-916: all-arity finite-palette one-site information and uniform
  `3s`-interval `o(N)` complexity.
- R-919/R-922: exact distinct-reader sign rectangle and enlarged-root
  collapse; fair signs densely expose the two-reader channel.
- R-920/R-925: neither triangular order passes fixed-window replicas to a
  moving literal rectangle.
- R-921/R-923: residual spectral multiplicity appears in an ultrapower but
  need not descend to the original Koopman space.
- R-924/R-927: all-arity Laurent/cofactor cycle and recurrence collapse.
  Audit manifest SHA:
  `7d01c3f71fed2c1d93a7c2eeb31dfa626891ce844f6d8f4310e429ae2936986d`.
- R-926/R-930: a mixing, ergodic strict proper-face channel can retain an
  invariant relative `Z/3Z` replica phase and can be approximated by graphs
  of commuting automorphisms.  The explicit carrier has infinite entropy
  and those automorphisms are not powers of one generator.  Audit manifest
  SHA:
  `a9abfb9e4f127ea53b9665eff95b1453abbb4b9a34ea0527637d6f61841ee35c`.
- R-928/R-931: every triangular cofactor selection orients the whole cycle
  into the last replica.  At `s=2` the legal limit is the uniform
  even-parity law, at TV distance `1/2` from the product law.  Audit manifest
  SHA:
  `805f5c9cf4efa81820a55b2d8529921fff4159ee2ced565a0712f4d27a8c7745`.

## Entropy/primitive-cycle checkpoint

R-929 is frozen and its primary checker and manifest pass:

```text
r929_cofactor_cycle_entropy_attack.md
verify_r929_cofactor_cycle_entropy_attack.py
cofactor_cycle_entropy_attack_r929.sha256
```

Its established primary conclusions are:

- a bounded raw cofactor cycle has uniform `O_s H(P_[0,N))=o(N)` block
  complexity but every rank-at-least-two raw cofactor has the temporal
  factor `1+z` and is blind to constant phases;
- after full primitive normalization, already the `s=2` filter can have
  row-gap-sized support, destroying the rows-late uniform short-window
  budget;
- exact parity outputs may live in a mixing zero-entropy system with all
  proper one-site faces independent and still have only `o(N)` block
  information.

R-932 produced only
`verify_audit_r929_cofactor_cycle_entropy_r932.py`; no audit report or
manifest was completed.  Its exhaustive run was stopped after two minutes
with no output.  Therefore **R-929 is primary-verified but not independently
audited and is not registered as an audited theorem**.

## Discarded/unfrozen exploratory branches

R-933 and R-934 ended before producing artifacts.  Do not cite them as
results.  Their useful next questions were:

- pull a hypothetical Furstenberg--Zimmer compact phase back through actual
  power graphs and determine whether the resulting moving, almost-invariant
  double-row functions can be ruled out using the fixed-one-`T` tag;
- exhaust the three two-scale orders for the primitive `s=2` filter:
  rows first then `N`, `N` first then rows, and a joint diagonal.  Preliminary
  reasoning found the same missing transversal spatialization in all three.

## Clean shutdown state

- No subagents are live.
- No verification or Python process is running.
- No theorem-completion or counterexample claim is authorized.
- The persistent objective must remain active, not complete or blocked.

## Recommended first action in the new dialogue

Read this file, `registry.md`, and these four reports:

```text
r924_all_arity_sign_cycle_attack.md
r926_relative_replica_phase_attack.md
r928_hexagon_moving_closure_attack.md
r929_cofactor_cycle_entropy_attack.md
```

Then attack only the fixed-one-`T` power-origin gate.  The most concrete
target is `G_hex-transversal-spatialization` in R-928; for all orders use
`G_all-determinantal-moving-cycle-closure` in R-924.  Do not restart the
spectral, generic entropy, generic graph-limit, or triangular-replica
routes unless a genuinely new fixed-power input is added.

## Verification commands

```bash
cd /root/math/rokhlin
python3 verify_audit_r924_all_arity_sign_cycles_r927.py
python3 verify_audit_r926_relative_replica_phase_r930.py
python3 verify_audit_r928_hexagon_moving_closure_r931.py
sha256sum -c cofactor_cycle_entropy_attack_r929.sha256
python3 verify_r929_cofactor_cycle_entropy_attack.py
```

