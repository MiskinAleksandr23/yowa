# R-897: final re-audit of repaired R-884/R-896

## 0. Verdict

**PASS / THE R-894 LIMIT-ORDER DEFECT IS REPAIRED / ALL EARLIER R-887
REPAIRS REMAIN IN FORCE / THE GENERAL TRANSFER GATE REMAINS OPEN.**

R-896 now states the local coloured double-bad release with the correct
outer-height/inner-late-row order.  It explicitly permits a positive
fixed-height late plateau, gives the equivalent epsilon formulation, and
chooses one common graph row only after the whole finite compatible high-scale
chain has been frozen.  Its checker models the same quantifiers rather than a
false fixed-height zero limit.

The local release is still separated from the full nested bidirectional
Kalikow package.  The global typical-name/castle correction, conditioning
precision, finite parity-firewall scope, signed-triple equivalence, and exact
`OPEN`/all-orders limitations are unchanged and correct.

This audit accepts R-884/R-896 without further repair.  It proves no new
coloured transfer theorem, `G_2`, or universal multiple-mixing implication.

---

## 1. Frozen provenance and checks

The repaired primary manifest
`kalikow_spraying_transfer_attack_repaired_r896.sha256` has SHA-256

```text
570e30cf14791a042ebfe9d830c8cfb03dd63aca21747d183a6fc0e9fc5ae438.
```

It freezes

```text
c80f8f9db1d90ba3fd450857db7a97db625b8871fe448dc0ccd450777208fb59
  r884_kalikow_spraying_transfer_attack.md

1e112225234b079edacf52f6bdbf887b5e818cbfe3cc785707a0e059a60667f2
  verify_r884_kalikow_spraying_transfer_attack.py
```

and pins the R-887 audit plus the audited direct-route dependencies.  The
primary manifest, `py_compile`, and repaired checker pass.

This final audit also pins the intervening R-894 repair audit through
`audit_kalikow_spraying_quantifiers_r894.sha256`, whose SHA-256 is

```text
c9d5df685fde0aae8d9f42ebb5ab48f9cdafefef2f7af5a841e7851a7caa0482.
```

Thus the provenance chain records both the original R-887 scope defects and
the later R-894 limit-order defect even though the R-896 primary manifest was
created before the R-894 audit artifacts were frozen.

---

## 2. The two-index local quantifier now passes

For the nonnegative local bound

```text
L(h,j)=B_h Delta_(h,j)+one_scale_error_(h,j),             (2.1)
```

R-896 states

```text
lim_(h->infinity) limsup_(j->infinity) L(h,j)=0.          (2.2)
```

The inner late-row limit is not claimed to vanish at a fixed height.  The
report explicitly says that fixed-height graph rows approach the
height-`h` spacer/rung laws and that their tower error and largest spacer atom
may remain positive.  Rank-one diffuseness and tower approximation make those
height-dependent plateaux small only in the outer height limit.

This matches the use of Kalikow's Lemmas 5.37 and 5.40:

* fix the tower scale before requesting remote conditional independence;
* use late graph rows to control the conditional atoms by the already fixed
  height's spacer law;
* make the spacer atom and geometric errors small by choosing the height
  sufficiently high.

The equivalent epsilon statement is printed in the local gate with the full
tail quantifier:

```text
for every epsilon>0, choose h sufficiently high;
then choose J(h,epsilon);
for every j>=J(h,epsilon), L(h,j)<epsilon,                (2.3)
```

in both successor and predecessor directions.  This is the correct usable
form of (2.2), not a favourable diagonal selection and not a pointwise claim
about one late row.

---

## 3. The finite-chain common-row order passes

The full nesting step uses finitely many scales for each fixed test algebra
and target accuracy.  R-896 now requires the following order:

1. choose the mutually compatible, sufficiently high and height-separated
   chain `h_0<...<h_g`;
2. establish the local forward and reverse thresholds at every selected
   scale, including all conditioning, boundary, short-generation, and tower
   errors;
3. choose one common graph row or remote-time pair beyond the maximum of the
   finitely many scale-dependent thresholds;
4. run the deterministic generation-containment/nesting recurrence.

Because the scale chain is finite, the maximum threshold is finite.  The
same row therefore satisfies every scale and both directions simultaneously.
R-896 does not interchange this choice with an infinite scale limit.

The repaired primary checker accurately shadows this order.  Its local model
has the positive fixed-height late plateau `1/h`; the plateau decreases only
with `h`.  It then freezes a finite chain and evaluates one common row at the
maximum threshold.  The independent R-897 checker repeats this with different
thresholds and plateau constants.

---

## 4. The local/full transfer split remains correct

The elementary estimate

```text
P(double bad | fixed data) <= B_h Delta_(h,j)             (4.1)
```

is used only as an exact local union bound.  R-896 says explicitly that this
does not imply productness.  Its separate full gate retains:

* a finite compatible chain of nested coloured scales;
* fixed-reader approximation and all discarded-mass controls;
* generation containment and strong height separation;
* both successor and predecessor local releases;
* conditioning uniform over the finitely selected data;
* one common late graph row after the scale chain;
* the final covering recurrence.

Only this entire package licenses the unchanged final Kalikow argument.  Bare
zero entropy is not asserted to supply either the local release or the nested
package.

---

## 5. The castle, conditioning, parity, and signed scopes still pass

### 5.1 Global names do not automatically colour a shrinking base

R-896 states only the valid global typical-name lemma: a subexponential family
of length-`h` names carries ambient mass tending to one.  It explicitly warns
that an arbitrary shrinking Rokhlin base can concentrate in the exceptional
set.  The later obstruction analysis is conditional on **granting**, not
deriving, a compatible coloured castle.  Even with that grant, entropy rate
does not give colour-uniform mixing or conditional microreturn diffuseness.

### 5.2 Conditional spacer atoms retain their rank-one inputs

The report does not infer conditioned diffuseness from the unconditional
spacer law.  It separately records exact current-rung/spacer independence,
late approximate independence of a remote rung from the current rung/spacer
data, and the nested fixed-lower-rung return estimate.  These are precisely
the extra rank-one inputs absent from bare entropy counting.

### 5.3 The finite additive-parity model is not overextended

For `C=A+B mod q`, all pair faces are product while the top relation is
deterministic.  The example therefore refutes the bare implication from
subexponential colour count and pair faces to conditioned diffuseness.  R-896
continues to label it finite, nonstationary, nonmixing, and non-graph.  It is
not presented as a same-one-`T` counterexample.

### 5.4 Signed triples and higher arities remain separated

Sorting and translating three signed pairwise-separated times gives the two
positive adjacent gaps in Kalikow's convention; one of the six reader
permutations is fixed after finite thinning.  Conversely positive adjacent
gaps give full pairwise separation.  This order-three equivalence is correct.

R-896 also preserves the crucial theorem-wide limitation: even the full
triple transfer would close only `G_2`.  It gives no descent to the separate
strict gates `G_s` for `s>=3`.

---

## 6. Exact accepted status

The repaired status ledger is now sound:

```text
rank-one full nested bidirectional package -> triple product;       PROVED

zero entropy -> global subexponential typical-name catalogue;      PROVED

global catalogue -> compatible coloured castle;                    NOT DERIVED

zero entropy + same-one-T graph origin
  -> correctly ordered local release and full nested package;       OPEN

local one-scale release alone -> product joining;                   FALSE

G_2 -> all G_s for s>=3;                                            NOT DERIVED
```

R-897 therefore accepts R-884/R-896 as a correctly scoped obstruction and
transfer normal form.  The universal theorem remains unresolved.
