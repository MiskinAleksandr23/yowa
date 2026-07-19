# R-821: original chronology versus release chronology in the ten-bucket compiler

## 0. Verdict

R-820 leaves the selected path as minus its omitted vertices plus a
response-map transport defect.  On the **actual finite R-767 row**, before
any vertex is re-read in a favorable order, that transport defect is
identically zero.

Indeed, for one frozen polynomial monomial and marked occurrence catalogue,
R-767A telescopes one product in the commutative source algebra.  The
equality partition, response arm, conjugation flags, atom weight and
polarization coefficient are unchanged across its one-insertion summands.
Consequently all four local sorting vertices are evaluated by one common
finite-row response functional `Phi_d`.  With

```text
Delta_0=n_0-t_0,               Delta_1=n_1-t_1,
v_1=Delta_0t_1,                v_2=n_0Delta_1,
v_3=t_0Delta_1,                v_4=Delta_0n_1,       (0.1)
```

one has exactly

```text
Phi_d(v_1+v_2-v_3-v_4)=0.                         (0.2)
```

Thus the R-820 transport term for the original physical chronology is

```text
D_transport^original=0                              (0.3)
```

at every finite row, not merely in the limit.  This is compatible with
R-820: its four different maps arise only after the vertices are assigned
different reader/chart/release treatments.

Equation (0.3) gives no decay.  It says

```text
R_path-A^original=R_path-B^original,                (0.4)
```

and their common value may be nonzero.  To make path B useful, one must
evaluate its omitted vertices in a new chronology `Psi_(3,d),Psi_(4,d)`
which reaches a registered release.  The exact no-free-lunch identity is

```text
R_path-A^original
 =R_path-B^release+E_chronology,

E_chronology
 =(Phi_d-Psi_(3,d))(v_3)+(Phi_d-Psi_(4,d))(v_4).    (0.5)
```

Keeping the original chronology makes `E_chronology=0` but leaves the
omitted path nonzero.  Choosing a chronology which kills the omitted path
makes (0.5) useful only if `E_chronology=o(1)` is separately proved.

The local cost can also be seen as a square face.  Comparing the two path
arms gives

```text
v_3-v_2=-Delta_0Delta_1,
v_4-v_1=+Delta_0Delta_1.                            (0.6)
```

For the R-779 midpoint signs `Delta_0=-D`, `Delta_1=+D`, these are

```text
v_3-v_2=+D^2,              v_4-v_1=-D^2.           (0.7)
```

The two square faces cancel under the common `Phi_d`.  Different P/Q
readers, output weights, tails or charts can separate them.  Squaring the
insertion does not delete a remote occurrence edge and is not by itself a
proper-face/collision release.

The audit across the two orientations and five R-796 priority buckets has
a sharp answer.

```text
pre-reader (2 buckets):
  already zero in the original chronology by R-773/R-774;

matching-row (2 buckets):
  no external coordinate can be moved before its own reader;
  release is NOT a post-reader WAP problem;

protected/chart-changing (2 buckets):
  the required change is itself a mark/arm/reader/chart transport;
  release is NOT a post-reader WAP problem;

post-reader (2 buckets):
  if the same marked term and chart are retained, changing from the
  physical post-reader order to the reader-last order has defect exactly
  G_post-reader-raw-WAP; this is an exact reduction;

no-free/locked (2 buckets):
  there is no free coordinate to retime; only the R-772 licensed
  null/root-lock/critical handoff applies, and the protected thin terminal
  branch is NOT a post-reader WAP problem.                     (0.8)
```

Therefore the actual transport does **not** globally reduce to the existing
post-reader WAP gate.  It reduces exactly to that gate on the two
same-chart post-reader buckets only.  An active-axis transpose which changes
the marked term or chart adds a protected transport before WAP can be used.
The matching-row, protected and locked descendants remain separate.

The corrected remaining interface is a bucketed release theorem:

### `G_bucketed-four-vertex-release`

Retain the original common functional through the full four-vertex square.
For each omitted vertex, either keep its original chronology and place its
nonzero value in an exact catalogue-wide cancellation, or move it to a
registered release and pay the corresponding bucket-specific difference:

```text
post-reader order exchange;              G_post-reader-raw-WAP,
matching-row reader/covariance boundary;  R-816/R-820 gate,
protected mark/chart transport;           protected transport gate,
locked address handoff;                   R-772 critical/null/root-lock gate.
                                                               (0.9)
```

This report proves the exact finite identities, the exact post-reader
reduction, and the failure of a global WAP reduction.  It does not prove
any of the open bucket estimates, close the matching-row compiler, prove
universal multiple mixing, or construct a graph-origin counterexample.

---

## 1. Why the physical finite-row functional is common

Fix one R-767A monomial/cycle datum `q`, one finite depth and all graph-row
values.  Order its occurrence colors and write

```text
G=product_j g_j,                 H=product_j h_j,   (1.1)
```

where `g_j` is the natural-transpose color and `h_j` the exactly transported
color, including the active translate.  The exact product telescope is

```text
G-H=sum_a (product_(j<a)g_j)(g_a-h_a)
                 (product_(j>a)h_j).               (1.2)
```

R-767A Section 2 freezes one equality/collision partition, response arm,
conjugation pattern, atom weight and Moebius/polarization coefficient for
the whole finite sum (1.2).  Let `Phi_d` denote integration against those
common outer data, including every factor not displayed in one local
two-slot square.  It is linear and does not depend on which slot supplied
the inserted difference.

Freeze all other slots and compare the two legal orders for slots zero and
one.  Then (1.2) restricts to

```text
n_0n_1-t_0t_1
 =Delta_0t_1+n_0Delta_1
 =t_0Delta_1+Delta_0n_1.                          (1.3)
```

Applying the one `Phi_d` proves (0.2).  The statement survives arbitrary
fixed outer products, complex coefficients and finite summation, since
they are part of `Phi_d` or a common scalar multiple.

As R-783 stresses, path B is a second proof decomposition of the same
endpoint, not a second response term already present with the opposite
coefficient.  Introducing it through (0.4) therefore creates an exact
identity but no cancellation resource; any attempt to dispose of path B
must still satisfy (0.5).

Disintegrating the first arm with respect to its P matching row and the
second with respect to its Q matching row produces different operator
formulas.  Those are two representations of their finite scalar values;
they do not retroactively create four different raw source functionals.
Different maps enter only when one additionally:

* changes the graph-row selection order;
* applies an active-axis transpose with offset transport;
* changes the response arm, reader chart or normalized tail; or
* projects different vertices to different registered endpoints.

These are precisely release operations, not consequences of (1.3).

For multiple side occurrences, any two sorting paths are related by
adjacent transpositions.  Each adjacent transposition has the local square
(0.6), multiplied by one common hybrid prefix and suffix.  Thus the same
audit applies one square at a time.  Summing the bare squares cancels
exactly; transporting their marked coefficients is the permutation/order
gate already isolated by R-783 and R-796.

---

## 2. The exact original-versus-release identity

Define

```text
A_d=Phi_d(v_1)+Phi_d(v_2),
B_d=Phi_d(v_3)+Phi_d(v_4).                          (2.1)
```

Equation (0.2) says `A_d=B_d` exactly.  Let `Psi_(3,d),Psi_(4,d)` be any
two linear scalar maps on the same typed vertex space.  They may encode a
reader-last evaluation, a new conditional chart, a root-lock projection or
another proposed release.  Add and subtract them:

```text
A_d
 =Psi_(3,d)(v_3)+Psi_(4,d)(v_4)
  +(Phi_d-Psi_(3,d))(v_3)
  +(Phi_d-Psi_(4,d))(v_4).                         (2.2)
```

This is (0.5).  No norm convergence or common joining is required for the
identity, but all maps must first be typed on one common source.  If a
proposed release lives in a different chart, the embedding needed to type
it is part of the last two terms.

There are two extreme choices.

1. `Psi_3=Psi_4=Phi`.  The chronology error is zero, but the release value
   is `B_d=A_d`, generally nonzero.
2. The two `Psi_i` vanish on their omitted vertices.  The release value is
   zero, but the chronology error equals `A_d` unless an independent
   theorem controls the two map differences.

The R-802 row makes this numerical.  With

```text
(v_1,v_2,v_3,v_4)=(10,-6,-2,6),                   (2.3)
```

the original paths both equal `4`.  Replacing the two omitted evaluations
by zero gives release value zero and chronology error `4`.  This is not a
dynamical example; it checks that (2.2) contains no favorable inequality.

---

## 3. The square-face form of the transport

The armwise comparison is exact:

```text
v_3-v_2
 =t_0Delta_1-n_0Delta_1
 =-(n_0-t_0)Delta_1
 =-Delta_0Delta_1,                                 (3.1)

v_4-v_1
 =Delta_0n_1-Delta_0t_1
 =Delta_0(n_1-t_1)
 =Delta_0Delta_1.                                  (3.2)
```

Their sum is zero.  Under the midpoint identification,

```text
Delta_0=-D,                 Delta_1=+D,             (3.3)
```

so (0.7) follows.  In the R-779 parametrization

```text
n_0=H_Q,        t_0=H_Q+D,
t_1=H_P,        n_1=H_P+D,                         (3.4)
```

path A and path B are

```text
-DH_P+H_QD,
(H_Q+D)D-D(H_P+D),                                 (3.5)
```

and the two `D^2` terms cancel only because they are evaluated in one
commutative source algebra.

This does not give a new proper face.  The insertion `D` is a source
multiplier, not deletion of an occurrence in the transverse incidence
cycle.  R-767A's singleton-cut audit already proves that recoloring a side
edge leaves every P/Q incidence degree equal to two.  Replacing `D` by
`D^2` therefore supplies none of the hypotheses of the R-507 singleton
release.  Moreover, `D^2` can have a constant and a centered part; neither
part identifies its two surrounding P/Q remote tails.

R-814 supplies the literal limiting case: in its Bernoulli matching-row
firewall `D^2=1` exactly, both actual reader anchors commute, and the two
inverse-shifted full-top tails still give selected response `2`.  Thus even
a constant square face is not a release once the two arm evaluations have
already been separated.  As in R-814, this is a shortcut firewall, not a
realization of the complete cofinal R-767 compiler.

For a vertex-dependent evaluation, the square cancellation reads

```text
Psi_3(v_3)-Psi_2(v_2)
 =Psi_3(-Delta_0Delta_1)
  +(Psi_3-Psi_2)(v_2),                              (3.6)
```

and similarly for the other arm.  The first square faces cancel only under
a common map; the second terms are exactly map/chronology transport.  Thus
the notation `+D^2-D^2` does not bypass R-820.

---

## 4. The ten-bucket audit

R-796 assigns each orientation `00/P` and `11/Q` to the first applicable
class in the priority

```text
pre-reader > matching-row > protected > post-reader > locked. (4.1)
```

The classification concerns the actual matching row `rho_q`, the declared
nested order `O_q` and whether changing a coordinate preserves the marked
reader chart.  A different hybrid tail does not inherit a favorable class
by name; it must pass the defining typing conditions again.

### 4.1 The two pre-reader buckets

If a raw term has an external, chart-stable free coordinate before
`rho_q`, with all later window conditions eventual, R-774 Proposition 2.1
applies R-773 and gives zero ordered value.  These two buckets were removed
before the R-800 six-sector residual.

If changing to an omitted vertex changes the insertion color, root orbit,
atom, arm, phase or chart, the new evaluation is not licensed as
pre-reader.  It belongs to the protected transport below.  Hence
pre-reader release is exact where typed, but cannot be assigned merely
because one vertex of the bare square was pre-reader.

### 4.2 The two matching-row buckets

Here the only usable free coordinate is `rho_q` itself.  There is no
external coordinate which can be moved from after to before the reader:
one cannot choose the matching row after a branch test supplied by the
same matching row.  R-771's Gram floor also forbids treating many graph
approximants of one retained history as an orthogonal Bessel packet.

Therefore an omitted matching-row vertex has only the common-reader/
conditional-covariance and physical path boundaries of R-816--R-820.  Its
transport is not `L_post-L_pre` for one two-variable table and does not
reduce to `G_post-reader-raw-WAP`.

### 4.3 The two protected/chart-changing buckets

A protected coordinate changes the other active root row, the side
coboundary, hard mark, atom, arm, phase, reader or chart.  Re-evaluating an
omitted vertex after that change compares different marked functions, not
two orders of the same table.

The active-axis transpose illustrates the distinction.  It maps
`00<->11` only after interchanging adjacent hierarchy levels and applying
the nonzero side offsets.  Finite covariance has the form

```text
F_q(m_1,...,m_d)
 =F_(pi q)(m_(pi 1),...,m_(pi d)),                 (4.2)
```

not equality of `F_q` and `F_(pi q)` in one fixed target order.  A WAP
statement for the same `q` cannot pay for `q->pi q`.  One first needs a
response-preserving protected chart/mark transport.

### 4.4 The two post-reader buckets

For one same-chart marked raw term, suppress the frozen prefix and write
its table as `F_q(m,t)`, where `m` is the matching row and `t` the later
external free suffix.  The physical and reader-last values are

```text
L_post=lim_m lim_t F_q(m,t),
L_pre =lim_t lim_m F_q(m,t).                       (4.3)
```

R-773 kills `L_pre` after the occurrence-window and common-reader clauses
are met.  The chronology term in (0.5) is exactly

```text
L_post-L_pre.                                      (4.4)
```

Equality in (4.4) is the definition of `G_post-reader-raw-WAP` in R-774
and R-775.  Thus, on these two buckets and only when `q`, the insertion,
side offset, root reader and chart are preserved, R-821 reduces the
four-vertex transport **exactly** to the existing post-reader gate.  There
is no new analytic remainder.

The standard cutoff table

```text
F(m,t)=1_(m<t)                                     (4.5)
```

has `L_post=1` and `L_pre=0`.  It proves that existence of both iterated
limits does not make (4.4) zero.  R-775's stronger Hilbert/one-T stresses
show why fixed-test WOT or finite lookahead does not supply the equality.

If the proposed path pairing also applies active transpose or changes the
P/Q chart, decompose its cost into the same-chart order defect (4.4) plus a
protected transport of Section 4.3.  Calling the sum WAP would hide the
second term.

### 4.5 The two no-free/locked buckets

A locked address has no root-neutral remote-active free coordinate at any
level.  Hence there is no future coordinate to move before the matching
reader and no table of the form (4.3) to which reader-last R-773 applies.

The exact handoff remains R-772:

```text
licensed Cartesian/null release;
or licensed root-lock/many-root release;
or protected all-common critical trichotomy
  -> critical atomic matching
  -> heavy elimination
  -> thin-gap/complement terminal branch.          (4.6)
```

Only descendants already proved null may be used as `Psi_i(v_i)=o(1)` in
(0.5).  The protected critical thin branch remains a coupled P/Q
mirror-tail problem.  It is disjoint from the late-free support by R-774
(6.2), so it cannot be reclassified as post-reader WAP.

---

## 5. Exact scope of the post-reader reduction

For clarity, let `Lambda_O(q)` denote the ordered value of one fully marked
raw term.  There are three different comparisons.

1. **Same term, same chart, swapped reader/future order:**

   ```text
   Lambda_post(q)-Lambda_pre(q).                   (5.1)
   ```

   This is exactly `G_post-reader-raw-WAP`.
2. **Transported term and transported order:** finite level permutation
   covariance gives

   ```text
   Lambda_O(q)=Lambda_(pi O)(pi q)                 (5.2)
   ```

   when both sides are formed on the same legal transported witness.  It
   does not compare two orders of the same `q`.
3. **Same target order, changed marked chart:**

   ```text
   Lambda_O(q)-Lambda_O(pi q).                     (5.3)
   ```

   This is a protected response-transport defect.

Any path which both retimes a post-reader coordinate and transposes the
marked chart must pay (5.1) and (5.3), in a fixed telescoping order.  Only
the first term reduces to the existing WAP gate.  This is why the full
ten-bucket transport is not one order-exchange problem.

The R-767C common boundary-null grid ensures that finitely many already
prescribed orders and marks have well-defined approximations on one
subsequence.  It does not identify their ordered values, so it supplies
common typing for (5.1)--(5.3), not their smallness.

---

## 6. Corrected bucketed completion gate

The finite common-functional identity removes the need to invent four
unrelated projections at the start.  A sufficient physical completion can
instead be stated as follows.

### `G_bucketed-four-vertex-release`

For every frozen finite R-796 catalogue, before separate P/Q WOT limits:

1. retain path A and all path-B vertices under the one original finite-row
   functional `Phi_d`, so that (0.2) holds exactly;
2. assign every omitted path-B vertex either to an exact cancellation in
   that same chronology or to a typed release functional `Psi_(i,d)`;
3. prove the release values tend to zero by the endpoint licensed for their
   actual R-796 bucket;
4. telescope `Phi_d-Psi_(i,d)` without changing the marked term silently,
   and prove each resulting term by its correct gate:

   ```text
   same-chart post-reader:       G_post-reader-raw-WAP,
   matching row:                 R-816/R-820 rho/path completion,
   protected mark/chart:         response-preserving chart transport,
   locked descendant:            R-772 licensed handoff;
                                                               (6.1)
   ```

5. retain target-order and later-tail uniformity throughout.

Then (0.5), finite linearity and the registered endpoint estimates kill the
selected four-vertex contribution.  This implication is exact.  The gate
is not proved.

The main gain over R-820 is diagnostic: in the original chronology the
transport defect is already zero.  All nonzero transport is created by the
attempt to move omitted vertices to favorable endpoints, and its analytic
type is determined by the R-796 bucket.  There is no single global WAP
estimate left whose proof would close all buckets.

---

## 7. Final ledger

```text
actual finite R-767 monomial telescope
 -> one common response functional on all local vertices;       PROVED

one common original functional
 -> D_transport^original=0 at every finite row;                  PROVED

D_transport^original=0
 -> either complete path is small;                               FALSE

path-A value versus path-B release value
 -> exact chronology boundary (0.5);                             PROVED

armwise path change
 -> opposite square faces +/-Delta_0Delta_1;                     PROVED

midpoint signs Delta_0=-D, Delta_1=D
 -> opposite local faces +D^2 and -D^2;                          PROVED

local D^2 face
 -> proper occurrence face / singleton release;                 FALSE as a
                                                        formal inference

two pre-reader buckets
 -> zero where all R-774 chart-stability clauses hold;           PROVED

two same-chart post-reader buckets
 -> chronology defect is exactly G_post-reader-raw-WAP;          PROVED

matching-row buckets
 -> same post-reader WAP gate;                                   FALSE

protected/chart-changing buckets
 -> same post-reader WAP gate;                                   FALSE

locked/critical buckets
 -> same post-reader WAP gate;                                   FALSE

all ten buckets
 -> one global post-reader WAP reduction;                        FALSE

G_bucketed-four-vertex-release
 -> selected four-vertex response tends to zero;                 PROVED
                                                         conditionally

bucket-specific open estimates;                                  OPEN
matching-row compiler closed;                                     NO
universal multiple-mixing theorem;                                OPEN
graph-origin counterexample;                                      NONE CLAIMED.
```

R-821 therefore answers the R-820 transport question exactly: physical
transport costs nothing until one asks for a favorable release.  On the
post-reader buckets the resulting cost is precisely the old WAP gate; on
the other surviving buckets it is not.

---

## 8. Frozen provenance

```text
5ab13fcef3365c01d2d923508ad40f169bc0fc8fd5d84a38e32772f93ac30e2d  r820_four_vertex_chronology_transport_attack.md
4ccc00d7133d7994df738f0481ca51f775f879f98eb5ad9c8bc2f7c5c9971afc  verify_r820_four_vertex_chronology_transport_attack.py
11dbc2726c84e08da8d1d3891a1342d07affd7dc864c6236a4fb82db1bc9a175  four_vertex_chronology_transport_r820.sha256
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2  r796_fixed_reader_compiler_exhaustiveness_audit.md
a04b0eddb050dc1505ed9b971228676113b204f4463579e7a863e065b8be8c9c  verify_r796_fixed_reader_compiler_exhaustiveness_audit.py
d3d5ac46481f332bcd1f58e1acc6334d054b3f2f4d565871e5b84b5552749027  audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md
04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28  r774_reader_last_exhaustion_attack.md
c27e9892d0746dfffe78f8b1f5126a1e8c7bf1df6daaf70c56143f728d4e4240  r775_post_reader_finite_lookahead_attack.md
843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553  r767_corner_defect_root_cycle_attack.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447  r772_root_fiber_locked_address_count_attack.md
aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9  r773_critical_matching_collective_mark_attack.md
b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc  r816_decorated_common_reader_covariance_attack.md
50e2fbb148988e3b7703c525c93b9d39a723c18b33c65d53820038d552cc30e8  r783_literal_coboundary_global_mirror_sum_attack.md
3f5aaf992487327eb9452a2501a4b3e6c1984d3126412aa44f066eb9e08533eb  audit_r783_literal_coboundary_global_mirror.md
af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969  r814_matching_row_frame_spatialization_attack.md
```
