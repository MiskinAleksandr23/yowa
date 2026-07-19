# R-894: re-audit of the repaired R-884/R-893 Kalikow transfer

## 0. Verdict

**REPAIR REQUIRED / EVERY R-887 SCOPE REPAIR PASSES / THE LOCAL TWO-INDEX
LIMIT STILL HAS THE WRONG ORDER.**

R-893 correctly separates the one-scale union bound from the full compatible
nested bidirectional transfer, repairs the arbitrary-base typical-name claim,
states the conditioning inputs used by rank one, and preserves the finite
scope of the parity firewall, signed-triple equivalence, and the final `OPEN`
status.

One material quantifier defect remains.  The frozen R-893 report and checker
say that, after a tower height `h` is fixed, sending the graph-row index `j`
late makes

```text
B_h Delta_(h,j) + one_scale_error_(h,j) ->0.              (0.1)
```

This is not what Kalikow's Lemmas 5.37 and 5.40 prove.  For fixed `h`, the
tower error and the largest atom of the fixed-height spacer law can remain
strictly positive.  Row lateness only transfers that fixed-height law to the
relevant conditional fibres, up to a small row-dependent error.  Diffuseness
comes from taking the tower height high.

The exact repair is the iterated outer-height/inner-late-row statement

```text
lim_(h->infinity) limsup_(j->infinity)
  [one_scale_error_(h,j) + B_h Delta_(h,j)] =0,           (0.2)
```

with a uniform late-row tail understood, or equivalently:

> For every finite test algebra, accuracy `epsilon>0`, and direction, choose
> `h` sufficiently high; then there is `J(h,epsilon)` such that every graph
> row `j>=J(h,epsilon)` has local discarded mass plus `B_h Delta_(h,j)` below
> `epsilon`.

For the actual nesting proof, choose the whole finite compatible
height-separated chain `h_0<...<h_g` sufficiently high first.  Only then
choose one common row

```text
j >= max_i J(h_i,epsilon_i),                              (0.3)
```

so that both time directions and every selected scale hold simultaneously.

No primary R-884/R-893 file is changed by this audit.

---

## 1. Frozen boundary

The R-893 manifest
`kalikow_spraying_transfer_attack_repaired_r893.sha256` has SHA-256

```text
58033280940fcbf260b7ae9bc6d38179dca217ff7dbefcb7f4f38324c6f01ea4.
```

It froze the then-current report and checker as

```text
5e971f40bfcf6d025f361a794a14a6aa407e895adf4d01117c218ff31b3d16ff
  r884_kalikow_spraying_transfer_attack.md

7dcc7ea3071c6d9fd8cd79fec9f01a7bc2394d3f81aa87e2b43906cc67773cd5
  verify_r884_kalikow_spraying_transfer_attack.py
```

and pinned the R-887 hostile audit plus the audited direct-route inputs.  At
the time of audit, its manifest, `py_compile`, and checker passed.  Those
mechanical checks do not validate the asserted limit order.

---

## 2. Why the fixed-height zero limit is false

Let `K_h` be the spacer variable at one fixed rank-one tower height.  Kalikow's
Lemma 5.40 gives

```text
delta_h := sup_k P(K_h=k) ->0       as h->infinity.       (2.1)
```

It does not say `delta_h=0` for any fixed finite height.  Lemma 5.37 then uses
exact same-coordinate rung/spacer independence and sufficiently late remote
times to compare conditional spacer atoms with this fixed-height law.  In a
schematic uniform form the result is

```text
limsup_(j->infinity) Delta_(h,j) <= C_h delta_h,           (2.2)
```

where the harmless conditioning constant is controlled after `h` is fixed.
Combining (2.1) and (2.2) gives the outer `h` limit in (0.2), not a zero inner
limit for every `h`.

The same issue affects `one_scale_error_(h,j)`: the geometric tower error is
chosen small by increasing `h`; it does not disappear merely because the
off-diagonal graph times move farther apart.

The R-893 checker encodes the false assertion explicitly.  Its model

```text
Delta_(h,j)=h/(j-h)                                      (2.3)
```

tends to zero in `j` for each fixed `h`.  A correctly typed triangular shadow
has a positive late plateau, for example

```text
Delta_(h,j)=1                  for j<=h^2,
Delta_(h,j)=1/h                for j>h^2.                 (2.4)
```

For fixed `h`, the late value in (2.4) is `1/h>0`; only the outer height limit
vanishes.  For any finite chain there is nevertheless one common row beyond
the maximum of the finitely many thresholds.

---

## 3. All earlier R-887 repairs pass

The remaining repaired content is correctly scoped.

1. `B_h Delta_(h,j)` is called an exact **local one-scale union bound**, not
   the whole proof.
2. The full conclusion separately assumes compatible nested scales,
   generation containment, height/boundary/short-generation control, both
   successor and predecessor releases, finite-scale uniform conditioning, and
   the deterministic nesting recurrence.
3. Zero entropy is stated to give only a **global ambient** typical-name
   catalogue.  The report no longer infers that an arbitrary shrinking base
   samples it, and its later analysis explicitly proceeds “even granting a
   compatible coloured castle”.
4. The conditional atom discussion now names exact current-rung/spacer
   independence, late remote-rung independence, and the nested lower-rung
   return estimate.  It does not replace those inputs by unconditional
   diffuseness.
5. The additive-parity construction remains explicitly finite,
   nonstationary, nonmixing, and non-graph.  It refutes only the bare
   entropy/counting inference.
6. Sorting, translating, and finitely thinning the reader permutation gives
   the correct equivalence between signed pairwise-separated triples and
   Kalikow's positive-gap convention.
7. The triple transfer would close only `G_2`; all higher gates remain
   separate.  No affirmative universal theorem or counterexample is claimed.

Thus the repair is confined to the two-index limit and its checker regression;
the nested/castle/parity/signed/open core should remain unchanged.

---

## 4. Exact repair request

1. Replace every fixed-height assertion “sending `j` late makes (0.1) tend to
   zero” by the epsilon formulation or iterated limit (0.2).
2. State that a fixed-height late conditional atom may plateau at a positive
   value controlled by the fixed-height unconditional spacer atom.
3. For the finite nesting chain, choose all sufficiently high compatible
   scales first and then one common graph row beyond the maximum of their
   finitely many late-row thresholds, as in (0.3).
4. Replace checker model (2.3) by a positive fixed-height plateau model such
   as (2.4), test the outer height decay, and test the common-row maximum
   threshold for a finite chain.
5. Preserve every already correct R-887 repair and the final `OPEN` status.

Until this quantifier repair is made, R-893 is not accepted as the final
audited Kalikow transfer normal form.
