# R-796: fixed-reader compiler exhaustiveness after R-788/R-789

## 0. Verdict

The frozen side-corner compiler has only one genuine unordered
mirror-reader orbit,

```text
{00/P, 11/Q}.                                      (0.1)
```

This statement is narrower than saying that the whole compiler has one
remaining sector.  It means the following.

* A `00` side insertion is read first in its `P` matching row and carries a
  normalized full `Q`-arm tail.
* Its fully marked active transpose is an `11` insertion read first in its
  `Q` matching row and carrying the normalized full `P`-arm tail.
* The `10` and `01` corners have zero active-transpose offset defect.  They
  remain among the surrounding colors/tails, but they do not create a
  second side-insertion reader orbit.
* The formal labels `00/Q` and `11/P` are not additional frozen sectors.
  They contradict the matching-row typing of the one-insertion reduction.
  Exchanging the names `P,Q` merely reverses the orientation of (0.1).

Relative to its matching row, every root-neutral remote-active coordinate
of either oriented insertion has one of the five exhaustive R-774 types

```text
pre-reader, matching-row, protected/chart-changing,
post-reader, no-free/locked.                        (0.2)
```

One term can contain coordinates of more than one type.  For a disjoint
term ledger, use the canonical priority shown in Section 2: pre-reader if
one exists, otherwise matching-row, otherwise protected, otherwise
post-reader, and locked if none exists.  This gives exactly `2*5=10`
oriented sectors.  The two pre-reader sectors are killed by R-773.  The
matching-row, protected and post-reader sectors have not reached the R-788
normal form.  The two locked sectors first enter the broader R-772
locked-address analysis.  Only its protected critical atomic-matching
subbranch reaches the R-773 heavy/thin split, and only a terminal thin
complement subpacket is even eligible for R-788.

R-788's symbol `Q` is a generic fixed conditional reader.  Therefore its
minimal gate, if proved, may be applied separately to a completed `P`-chart
packet and to a completed `Q`-chart packet.  A fixed finite linear
combination of such packets is also killed, without assuming `P=Q` and
without identifying their conditional operators.  This is the exact
positive exhaustiveness statement.

The qualification is decisive: the frozen compiler has not proved that the
weighted mirror residual is such a finite sum of completed packets.  After
midpoint gauging it still has the form

```text
omega_(11,e) T^Q_(11,e)-omega_(00,e) T^P_(00,e),   (0.3)
```

with different rows, clusters, inverse-shifted tails, offsets,
conjugations and response weights.  A common inserted coboundary `D_e` does
not turn (0.3) into one complete conditional square.  R-789 exhausts proper
Hoeffding faces **after** a term has entered the fixed-reader square normal
form; it does not compile (0.3) into that form.

There are consequently two distinct compiler gates.

1. On the inherited literal complement packet, obtain an exact finite
   decomposition, modulo already released `o(1)` terms, into completed
   fixed-reader R-788 packets; or transport the coupled part through the
   fully typed same-row `P/Q` mirror telescope until it has such a
   decomposition or a licensed release.
2. If the inherited packet is replaced by an adaptively chosen
   superincreasing packet, additionally prove the R-793
   persistence-preserving packet bridge.  The preservation of complement
   arithmetic does not preserve the marked witness.

One sufficient typed combined statement is recorded below as
`G_fixed-reader-compiler-exhaustion`.  It is open.  The analytic R-788/R-789
full-top square gate is also open.  This audit proves neither gate, the
universal multiple-mixing theorem, nor a counterexample.

---

## 1. Exact corner and reader universe

At one active adjacent square the R-766 corner involution and offset ledger
are

```text
hatsigma: 00 <-> 11,       10 -> 10,       01 -> 01,

Delta_00=L_i-R_i,          Delta_11=R_k-L_k,
Delta_10=Delta_01=0.                                (1.1)
```

The active incidences are

```text
corner     a-axis       b-axis       transpose defect
10         active       active       none
01         root         root         none
00         active       root         side insertion
11         root         active       side insertion.           (1.2)
```

For transverse surjective all-two incidence, if
`t=|P_0 intersect Q_0|`, then

```text
n_01=t,
n_00=n_11=2-t,
n_10=2r-4+t,                  t<=1.                 (1.3)
```

Hence every genuine transverse all-two top term contains at least one
`00` and one `11`.  The canonical connected cycle has

```text
(n_00,n_01,n_10,n_11)=(1,1,2r-3,1).               (1.4)
```

The product telescope inserts a fixed centered side color only where the
natural and fully transported occurrence marks differ.  By (1.1), this
happens only at `00` and `11`.  The signs in the
natural-minus-transported orientation are

```text
00: -D,                       11: +D.               (1.5)
```

The matching-row formulas then force the reader table

```text
oriented insertion   matching row/reader   normalized remote tail
00/P                 P                     Q arm
11/Q                 Q                     P arm.              (1.6)
```

For an adjacent pair, the exact scalar telescope is

```text
n_0-t_0=-D,                n_1-t_1=+D,
n_0n_1-t_0t_1=D(n_0-t_1).                          (1.7)
```

For a nonadjacent pair, the surrounding factors remain:

```text
A D C(n_0B_N-t_1B_T).                              (1.8)
```

Equations (1.7)--(1.8) explain both parts of the ledger.  There is only one
side mirror orbit, but its two members cannot be identified after deleting
their intervening reader/tail data.

### 1.1 Why `10/01` are not hidden mirror-reader sectors

The completed-replica complement and the active-axis transpose are
different operations:

```text
completed complement J:  00<->11, 10<->01;
active transpose:        00<->11, 10->10, 01->01.  (1.9)
```

Using `J` to manufacture a `10/01` mirror pair changes which rows are
active and frozen.  Using the actual active transpose leaves their
occurrence marks unchanged because `Delta_10=Delta_01=0`.  Thus `10/01`
may occur inside the full-top tail of (1.8), but neither supplies a new
one-`D` insertion or a new conditional-reader orbit.  The all-`10`
subcatalogue is proper-image/lower order; the `01` root occurrence in a
genuine cycle is retained as a tail factor, not declared a proper face.

This distinction is why the finite sector count is two oriented side
insertions, not four corner names times two arbitrary readers.

---

## 2. The ten oriented raw sectors

Let `rho_q` be the actual matching graph row of one frozen insertion term:
the `P` row for `00/P` and the `Q` row for `11/Q`.  R-774 gives the following
exhaustive position/type partition for every root-neutral remote-active
hierarchy coordinate.  Coordinate types may coexist in one term.  To turn
them into a disjoint term ledger, read the rows from top to bottom and place
the term in the first row for which such a coordinate exists; the last row
means that none exists.  This priority loses no closure: one chart-stable
pre-reader coordinate already kills the whole raw term, while every later
row remains outside that automatic argument.

| sector per orientation | exact meaning | frozen status | R-788? |
|---|---|---|---|
| pre-reader | external, chart-stable free coordinate before `rho_q` | killed termwise by R-773 | not needed |
| matching-row | the free coordinate is `rho_q` itself | weak-limit Gram floor; no Bessel release | no |
| protected | changes root reader, side color, atom, arm, phase or chart | requires typed origin/root-lock release | no |
| post-reader | external free coordinate after `rho_q` | same-order/same-row WAP or path transfer open | no |
| no-free/locked | no root-neutral remote-active level | R-772 locked analysis: Cartesian/null, root-lock/many-root, or protected critical trichotomy | only after the critical atomic/thin/complement subbranch |

Applying this priority table to both `00/P` and `11/Q` gives exactly ten
disjoint oriented raw sectors.  Their status counts are

```text
2 pre-reader sectors:                           CLOSED R-773;
2 matching-row sectors:                         OPEN/outside R-788;
2 protected/chart-changing sectors:             OPEN/outside R-788;
2 post-reader sectors:                          OPEN same-row transfer;
2 no-free sectors:                              broader locked analysis. (2.1)
```

The transposed late-free ledger preserves the strict hierarchy inequality
`k<ell`: `a_k<a_ell` becomes `b_k<b_ell`.  Therefore neither block exchange
nor the formal existence of the mirror changes a post-reader term into a
reader-last term.  This is a genuine compiler sector, not another name for
the locked trace.

The no-free label is an address condition, not yet the weighted critical
matching normalization.  Its correct frozen handoff is

```text
R-772 locked-address analysis
   -> licensed Cartesian-flat/null release;
   OR licensed root-lock / many-root-fibres release;
   OR protected all-common critical trichotomy
        -> critical atomic matching subbranch
             -> R-773 heavy exact-gap elimination
             -> remaining thin-gap gate
                  -> terminal complement subpacket.            (2.2)
```

Raw locked-address rarity kills a term only after a licensed transfer to the
linear Cartesian flat.  It does not itself place the protected response in
the critical atomic matching.  Heavy/thin is therefore licensed only on the
displayed atomic child, not on both locked buckets wholesale.  The critical
matching is a weighted terminal subbranch, not an eleventh raw coordinate
bucket.  The complement-midpoint construction is a terminal subpacket of
that branch, not a representation of the preceding raw sectors.

---

## 3. Exact reach of one fixed-reader R-788 packet

For a fixed conditional graph operator `Q_sharp`, fixed bounded
finite-projective tensor `xi_sharp`, fixed centered mark `m_sharp`, and the
inherited literal packet, write

```text
A_(d,x)^sharp
 =Delta^*(U_R^x tensor U_R^(C_d-x))xi_sharp,

Y_(d,x)^sharp
 =|Q_sharp A_(d,x)^sharp|^2
  -int|Q_sharp A_(d,x)^sharp|^2dmu,

b_(sharp,d)=N_d^(-1)sum_xY_(d,x)^sharp.            (3.1)
```

Call (3.1) a **completed fixed-reader block** only when its equality with
the inherited compiler scalar is exact, including every polarization cross
term, occurrence color, arm, tail, conjugation, atom/phase coefficient and
target-order value.  Merely recognizing one conditional operator inside a
raw insertion term is not such a completion.

The minimal R-788 gate says

```text
||b_(sharp,d)||_2 ->0.                              (3.2)
```

It has the following exact scope.

| frozen terminal object | absorbed by R-788, assuming (3.2)? | reason |
|---|---:|---|
| one completed inherited `P`-chart block | yes | instantiate `Q_sharp=Q_P` |
| one completed inherited `Q`-chart block | yes | instantiate `Q_sharp=Q_Q` |
| fixed finite sum of separately completed `P` and `Q` blocks | yes | apply (3.2) to each block and use finite linearity |
| all cross terms inside one fixed `xi_sharp` | yes | already retained by the complete square |
| raw one-insertion coefficient with no proved completion | no | R-788 does not construct (3.1) |
| coupled weighted residual (0.3) | no in the frozen ledger | different readers/tails remain jointly selected |
| `P=Q` as an untyped scalar statement | no | weights, offsets, tails and chronology may still differ |
| fully marked alignment into one chart and one completed block | yes | this is exactly the missing representation, not merely `P=Q` |

The third row is useful: exhaustiveness does **not** require a global
identity `Q_P=Q_Q`.  It is enough to compile finitely many blocks and apply
the universal fixed-reader gate separately.  Conversely, writing the two
terms of (0.3) on separate lines does not prove that either is a completed
block.  The reader, normalized tail and response selector were selected as
one physical retelescope; splitting them after graph WOT limits may change
the target ordered value.

### 3.1 What R-789 adds

Once a completed block (3.1) exists, R-789 proves

```text
Q_sharp F=int Fdnu+Q_sharp P_topF                  (3.3)
```

and removes every proper remote Hoeffding component.  Its surviving leaf
is exactly the full-top polynomial

```text
2 Re(conjugate(c)r)+|r|^2-||r||_2^2.               (3.4)
```

This is an exact internal exhaustion of one block.  It does not prove that
every R-774/R-779 term entered (3.1), does not transport `Q_P` to `Q_Q`, and
does not commute a post-reader coordinate past its matching row.

---

## 4. Same-row mirror transfer versus packet replacement

The two outstanding operations solve different quantifier problems.

### 4.1 Same-row mirror transfer

On the literal inherited packet, midpoint arithmetic may identify the two
inserted colors as one `D_e`.  The fully typed residual is nevertheless

```text
D_e[omega_(11,e)T^Q_(11,e)
    -omega_(00,e)T^P_(00,e)].                      (4.1)
```

A same-row mirror lemma must keep the two terms in the common finite-row
chronology before taking separate limits.  It must either

1. retain the whole finite sorting zero-loop until all intermediate
   vertices cancel in the target order;
2. transport (4.1), with all marks, into finitely many completed
   fixed-reader blocks; or
3. route it to a registered proper-face, collision, common-root/root-lock,
   reader-last/Bessel, compact-secret or typed WAP endpoint.

Midpoint symmetry, invariance of two separate rerootings, equality of the
complete sorting endpoints, natural address closure, and `P=Q` without the
other marks are all weaker.  This is the role of the R-779/R-782/R-783
same-row mirror gates.

### 4.2 Packet replacement

R-793 proves that arbitrary superincreasing binary weights retain the exact
complement recursion and midpoint gauge.  It does not prove

```text
Persist(S_inherited,D,Q)
   => Persist(S_adaptive,D',Q).                     (4.2)
```

The adaptive packet is chosen after its endpoint channel is known.  The
upstream persistent witness was selected on the inherited hierarchy, with
its actual matching weights, readers, tails and response table.  Equal
cardinality and identical formal complement arithmetic do not intersect
these two existential choices.

The packet ledger is therefore

| packet | compiler status | terminal consequence |
|---|---|---|
| inherited literal packet | no replacement needed | eligible for R-788 only after fixed-reader completion |
| already inherited arbitrary superincreasing packet with persistence proved on it | arithmetic is adequate | requires the corresponding generalized fixed-reader analytic gate |
| newly chosen adaptive packet | witness not transported | requires R-793 packet replacement first |
| adaptive packet after a valid transport | compiler bridge complete | still needs its chosen analytic physical-diagonal/invariant release |

Same-row mirror transfer does not replace (4.2), and packet arithmetic does
not identify the two mirror charts.  A route using both must preserve the
same response while performing both operations.

---

## 5. One sufficient typed compiler gate

The audit does not need a universal termwise equality of the two charts.
The following finite scalar decomposition in the target order is a useful
sufficient compiler-exhaustiveness interface.  It is weaker than the
specific termwise identities rejected below, but it is not proved to be an
absolutely weakest sufficient premise.

### `G_fixed-reader-compiler-exhaustion`

Fix one actual previsible R-767 side-corner response after the hard mark,
finite surrogate, grid, polynomial, atom, arm, phase, equality partition,
occurrence colors, conjugations, matching and target nested order have been
frozen.  Retain the `00/P` and `11/Q` summands on their common physical rows.
For every retained cofinal scalar `R_d` on the inherited complement packet
and every approximation index `J`, there are a finite integer `A_J`, fixed
coefficients `c_(J,a)`, and fixed data

```text
(Q_(J,a),xi_(J,a),m_(J,a)),       1<=a<=A_J,        (5.1)
```

chosen before the packet depth, such that

```text
R_d=sum_(a=1)^A_J c_(J,a)<m_(J,a),b_(J,a,d)>
      +e_(J,d),                                     (5.2)
```

where:

1. every `b_(J,a,d)` is a completed fixed-reader block of the R-788 form,
   with all of its graph rows coming from the licensed fixed cofinal
   same-`T` sequence and with all polarization cross terms retained;
2. `Q_(J,a)` may be a `P`-chart or a `Q`-chart reader; no equality between
   distinct readers is assumed;
3. the remainder is uniformly negligible after increasing the finite
   catalogue,

   ```text
   lim_(J->infinity) limsup_(d->infinity)|e_(J,d)|=0,           (5.3)
   ```

   and this estimate is proved in the original target order by already
   registered releases, or by a fully typed same-row mirror
   zero-loop/transfer carrying every response weight, offset, reader, tail
   and inverse shift;
4. the ten-sector ledger of Section 2 is exhaustive: a raw term not entering
   (5.2) is explicitly assigned to such a vanishing release rather than
   silently discarded;
5. if the packet in (5.2) is not the inherited packet, the same statement
   additionally includes an exact persistence-preserving R-793 transport
   from the inherited scalar to that packet.

This formulation is weaker than termwise `P=Q`, weaker than marked
self-transpose of every raw term, and weaker than a positive disintegration.
It asks only for finite approximability by the blocks needed by linearity.
The exact fixed-finite case is obtained by taking one `J` and
`e_(J,d)->0`.  Assuming the minimal R-788 gate for every fixed block, first
let `d` tend to infinity in (5.2) at fixed `J` and then let `J` grow.  This
gives

```text
R_d->0.                                             (5.4)
```

Thus `G_fixed-reader-compiler-exhaustion` plus R-788 closes the inherited
literal side-mirror branch.  Neither premise is proved here.

Condition 4 deliberately asks for a typed assignment of every raw bucket.
That is stronger than bare aggregate scalar approximability: two unassigned
raw terms could in principle cancel before either receives an individual
release tag.  Such a cancellation is not presently licensed by the physical
compiler, but it shows why the proposed gate is a sufficient typed
exhaustiveness certificate rather than an absolute logical minimality
theorem.

---

## 6. What remains outside this audit

Even a proof of (5.2) and of the R-788 analytic gate would not, by the
frozen reports alone, certify the whole universal theorem.  The following
items are logically separate unless the proof of (5.2) explicitly absorbs
them:

```text
matching-row/protected-coordinate releases from R-774;
post-reader same-order origin transfer from R-774/R-775;
surjective non-all-two reverse-HA / synchronized-root sector;
hard-surrogate previsibility and global row-release compatibility;
adaptive packet persistence and its physical reader/invariant release.
                                                               (6.1)
```

For the exact P/Q side-corner universe, however, there is no fourth hidden
reader label and no hidden `01/10` insertion orbit.  Once the locked analysis
has actually reached its terminal thin-complement P/Q subbranch, the
remaining choice there is precisely:

```text
completed fixed-reader block        -> R-788/R-789 analytic gate;
coupled P/Q mirror residual          -> same-row transfer/decomposition;
new adaptive packet                  -> packet replacement, then analysis.
                                                               (6.2)
```

---

## 7. Final ledger

```text
active corner transpose
 -> one side orbit {00,11}, with 10/01 fixed;                 PROVED

matching-row typing
 -> one mirror-reader orbit {00/P,11/Q};                     PROVED

formal 00/Q or 11/P labels
 -> additional frozen sectors;                               FALSE

two orientations x five R-774 position classes
 -> ten raw oriented side sectors;                           PROVED

pre-reader classes
 -> zero raw-term value;                                     PROVED R-773

matching/protected/post-reader classes
 -> one fixed-Q complete-square packet;                      NO ARROW

locked class
 -> heavy/thin matching reduction directly;                  FALSE

locked class
 -> Cartesian/null or root-lock release, or protected
    critical trichotomy;                                     CORRECT HANDOFF

critical atomic matching subbranch
 -> heavy elimination and thin-gap gate;                     PROVED REDUCTION

one already completed inherited P-chart block
 -> killed by minimal R-788 gate for Q_P;                    CONDITIONAL

one already completed inherited Q-chart block
 -> killed by minimal R-788 gate for Q_Q;                    CONDITIONAL

fixed finite family of separately completed P/Q blocks
 -> killed without P=Q;                                      CONDITIONAL

R-789 proper-face exhaustion
 -> construction of the completed block from a raw mirror term; FALSE

common midpoint D_e
 -> equality of weighted P/Q tails;                          FALSE

coupled P/Q residual
 -> one fixed-Q packet merely by writing its two summands;    FALSE TYPING

fully typed same-row mirror transfer/decomposition;           OPEN

arbitrary superincreasing complement arithmetic;              PROVED R-793

adaptive packet arithmetic
 -> persistence of the inherited witness;                    FALSE

persistence-preserving packet replacement;                    OPEN

G_fixed-reader-compiler-exhaustion;                            OPEN

same gate
 -> absolutely weakest possible compiler premise;             NOT PROVED

G_same-sequence-Cantor-top-square-factorization (R-788/R-789); OPEN.
```

No universal multiple-mixing theorem and no graph-origin counterexample is
obtained.

## Frozen inputs

```text
r766_exact_response_cycle_transpose_attack.md
r767_corner_defect_root_cycle_attack.md
r772_root_fiber_locked_address_count_attack.md
r773_critical_matching_collective_mark_attack.md
r774_reader_last_exhaustion_attack.md
r774_thin_gap_joint_energy_attack.md
r775_same_order_origin_self_transpose_attack.md
r779_midpoint_mirror_tail_transfer_attack.md
r781_antidiagonal_midpoint_graph_release_attack.md
r782_invariant_reroot_mirror_tail_attack.md
r783_literal_coboundary_global_mirror_sum_attack.md
r788_strict_cofinal_two_leaf_product_gate.md
audit_r788_strict_cofinal_two_leaf_product_gate_hostile.md
r789_same_sequence_full_top_equivalence_audit.md
r793_packet_replacement_bridge_audit.md
audit_r793_packet_replacement_bridge_hostile.md
```
