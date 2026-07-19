# Hostile audit of R-796: fixed-reader compiler exhaustiveness

## 0. Verdict

**PASS AFTER REPAIR.**  Exact corner/sector typing, the R-772 locked-parent
handoff, conditional R-788 scope, and the sufficient-but-not-minimal status
of the compiler gate are now stated correctly in the refrozen primary.

The frozen R-766/R-779 ledgers do support exactly one **type-level**
unordered side-insertion reader orbit,

```text
{00/P,11/Q}.                                       (0.1)
```

The zero-defect `10` and `01` corners remain tail colors but produce no
one-`D` side insertion.  The frozen R-774 positional classification has
four kinds of one-sided coordinate plus the absence of every such
coordinate.  Applying the stated priority independently in the two
orientations is a valid disjoint bookkeeping partition into `2*5=10` raw
term buckets.

R-796 also states the reach of R-788 correctly.  Its generic reader `Q`
may be instantiated separately by a completed `P`-chart block and a
completed `Q`-chart block.  A fixed finite linear combination then decays
by the triangle inequality.  This requires no identity `Q_P=Q_Q`.  It does
require the exact completed-block representation; R-788 and R-789 do not
compile the coupled weighted mirror residual into such blocks.

The first frozen R-796 version assigned too strong a status to the two
`no-free/locked` buckets.  Frozen R-772/R-774 distinguish:

```text
no free level / address lock
```

from the protected

```text
critical all-common atomic matching trace.          (0.2)
```

The latter is a normalization-sensitive subbranch inside the locked
analysis.  Only after this critical atomic subbranch has been isolated does
R-773 split exact-gap fibers into heavy and thin parts.  Therefore the old
statements that both locked sectors “first pass through the heavy/thin
matching split” and that

```text
locked class -> heavy/thin matching reduction; PROVED
```

were too strong.  The refrozen primary now gives the correct handoff

```text
locked address
 -> licensed Cartesian-flat/null or root-lock release,
    OR protected critical trichotomy;

critical atomic matching subcase
 -> heavy exact-gap elimination + thin-gap gate;

terminal thin complement packet
 -> eligible for fixed-reader completion and R-788.           (0.3)
```

and explicitly says that critical matching is a weighted child, not an
eleventh raw coordinate bucket.  This repair does not change the count
`10`; it corrects the terminal status inside two of those buckets.

Finally, `G_fixed-reader-compiler-exhaustion` is a valid sufficient typed
gate and is weaker than the specific stronger demands listed in the
primary (`P=Q`, termwise marked self-transpose, positive disintegration).
The refrozen primary no longer calls it absolutely weakest: it explicitly
notes that condition 4's termwise assignment is stronger than aggregate
finite-span approximation and labels the gate a sufficient typed
certificate.  This resolves the second hostile qualification.

The refrozen hashes are

```text
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2
  r796_fixed_reader_compiler_exhaustiveness_audit.md

a04b0eddb050dc1505ed9b971228676113b204f4463579e7a863e065b8be8c9c
  verify_r796_fixed_reader_compiler_exhaustiveness_audit.py

ec0ba85a66071573da1a8c38d7fc628d7babc92a04d660ff63345f81fd78ba6e
  fixed_reader_compiler_exhaustiveness_r796.sha256
```

No analytic R-788 gate, compiler exhaustion, packet replacement, multiple-
mixing theorem or counterexample is proved.

---

## 1. Corner involution, counts and reader orbit

R-766 gives

```text
10(i,k) ->10(k,i),       01(i,k)->01(i,k),
00(i,k) ->11(k,i),       11(i,k)->00(k,i),          (1.1)

Delta_10=Delta_01=0,
Delta_00(i,k)=L_i-R_i,
Delta_11(i,k)=R_k-L_k.                              (1.2)
```

Applying (1.1) twice returns the original marked corner and (1.2) changes
sign.  Direct substitution in the frozen polynomial time formula proves

```text
t_c(b,a)=t_(hatsigma c)(a,b)+Delta_c.               (1.3)
```

Thus only `00/11` can carry the natural-versus-transported offset insertion.

Let `P_0,Q_0` be distinct two-element root blocks and put
`t=|P_0 intersect Q_0|`.  Classifying every occurrence by membership in
these two sets gives

```text
n_01=t,
n_00=|Q_0\P_0|=2-t,
n_11=|P_0\Q_0|=2-t,
n_10=2r-|P_0 union Q_0|=2r-4+t.                    (1.4)
```

Because the matchings are transverse, `P_0!=Q_0`, so `t<=1` and both side
types occur.  For the canonical connected cycle `t=1`, giving

```text
(n_00,n_01,n_10,n_11)=(1,1,2r-3,1).                (1.5)
```

The reader is not a freely attachable label.  In the `00` orientation the
inserted occurrence and its `10` mate share a `P` block, so the matching row
is `P`; after normalizing it, the remote tail reads the distinct `Q` labels.
The active transpose gives the `11/Q` orientation with the normalized `P`
tail.  Hence

```text
00/P : P matching reader, Q tail;
11/Q : Q matching reader, P tail.                  (1.6)
```

Formal `00/Q` and `11/P` labels are not additional sectors of this frozen
one-insertion reduction.  Multiple physical occurrences, colors or atoms
may inhabit (1.6), but they do not create a second reader-orbit **type**.

The completed-replica complement `J`, which exchanges `10` and `01`, is not
the active transpose (1.1).  Since `Delta_10=Delta_01=0`, neither of those
corners supplies another one-insertion orbit.

---

## 2. What `10=2*5` does and does not mean

For a fixed oriented raw term, R-774 classifies every root-neutral
remote-active one-sided coordinate as exactly one of:

```text
external chart-stable pre-reader,
the matching row itself,
protected/chart-changing,
external post-reader.                               (2.1)
```

If no such coordinate exists at any level, the address is locked.  Several
types in (2.1) may coexist in one term.  R-796's priority

```text
pre, else matching, else protected, else post, else locked             (2.2)
```

therefore creates five disjoint **term buckets** per orientation.  It is a
new bookkeeping convention built from the frozen coordinate classification,
not a claim that each term has only one coordinate type.  Applying (2.2) to
`00/P` and `11/Q` gives ten buckets.

The reliable status table is:

| oriented buckets | count | exact frozen status |
|---|---:|---|
| pre-reader | 2 | termwise zero by R-773/R-774 |
| matching-row | 2 | Gram-floor obstruction; outside completed R-788 form |
| protected/chart-changing | 2 | typed root/chart release open |
| post-reader | 2 | same-order/WAP or arm-paired transfer open |
| no-free/locked | 2 | enter R-772 locked/root-release analysis; critical atomic subbranch may then enter heavy/thin |

The last row cannot be shortened to “heavy/thin” without proving the
normalization-sensitive transfer from the actual protected trace to the
critical matching atom.  Frozen R-772 explicitly gives a matching stress
showing why raw locked-address rarity does not make that transfer.

This distinction also explains why the critical matching trace is not an
eleventh raw coordinate bucket.  It is a weighted terminal alternative
inside locked analysis, not a fifth kind of one-sided free coordinate.

---

## 3. Exact and conditional reach of R-788/R-789

R-788 fixes one graph-origin conditional operator `Q_sharp`, one bounded
finite-projective tensor `xi_sharp`, and the literal complement packet, and
forms

```text
b_(sharp,d)=N_d^(-1)sum_x
 [|Q_sharp A_(d,x)^sharp|^2
  -int|Q_sharp A_(d,x)^sharp|^2dmu].                (3.1)
```

Its open minimal gate is `||b_(sharp,d)||_2->0` for every licensed fixed
choice of these data.  Consequently:

* a completed inherited `P` block is covered by setting
  `Q_sharp=Q_P`;
* a completed inherited `Q` block is covered independently with `Q_Q`;
* finitely many completed blocks are covered separately and summed;
* every polarization cross term already inside one fixed `xi_sharp` is
  retained.

No comparison of `Q_P` and `Q_Q` enters this implication.

Conversely, the raw residual

```text
omega_(11,e)T^Q_(11,e)-omega_(00,e)T^P_(00,e)     (3.2)
```

still carries coupled reader rows, response selectors, inverse shifts,
tails, offsets and conjugations.  Splitting (3.2) on paper does not prove
that either summand is a completed block (3.1), and a common midpoint
insertion `D_e` does not remove this typing.

R-789 begins only after (3.1) exists.  It projects one block onto its full
remote Hoeffding top and keeps all constant/top interference and square
terms.  It neither constructs (3.1) from (3.2) nor moves a post-reader
coordinate before its selected matching row.

If an adaptive packet replaces the inherited one, the separate R-793
persistence bridge is still required.  Exact complement arithmetic and
equal cardinality do not transport the marked scalar.

---

## 4. Sufficiency and nonminimality of the proposed compiler gate

At fixed approximation index `J`, suppose the primary decomposition holds:

```text
R_d=sum_(a<=A_J)c_(J,a)<m_(J,a),b_(J,a,d)>+e_(J,d), (4.1)

lim_(J->infinity)limsup_(d->infinity)|e_(J,d)|=0.   (4.2)
```

All `A_J`, coefficients, marks and completed block data are fixed before
`d`.  Assuming the R-788 gate, every finite scalar in (4.1) tends to zero at
fixed `J`.  Hence

```text
limsup_d |R_d| <= limsup_d |e_(J,d)|,
```

and then (4.2) gives `R_d->0`.  The proposed gate is therefore sufficient.

Its same-sequence, completed-block and inherited-packet clauses are needed
to license R-788.  Its packet-transport clause is needed only if the packet
is changed.  But the termwise sector assignment in condition 4 is a
compiler-audit strengthening, not a logical consequence of the scalar
closure argument above.

For example, two raw unassigned terms `u_d=1` and `v_d=-1` have aggregate
`R_d=0`.  The aggregate admits (4.1) with no blocks and zero remainder even
though neither term has been assigned to a completed block or a separately
vanishing release.  Such a cancellation may be physically unavailable in
the real compiler, but it proves that condition 4 is stronger than the
abstract weakest scalar condition.

A genuinely minimal **aggregate** sufficient formulation would ask only
that the final scalar lie, in the iterated-limit sense (4.2), in the closed
finite span of completed fixed-reader block scalars plus already proved
null terms.  R-796 deliberately asks for more: a typed certificate that the
ten raw buckets have not been silently discarded.  That is a useful
compiler-exhaustiveness gate, but not an absolute minimality theorem.

---

## 5. Corrected final ledger

```text
active transpose + offset ledger
 -> side insertion types only at 00/11;                       VERIFIED

matching-row typing
 -> one type orbit {00/P,11/Q};                               VERIFIED

two orientations x priority over four coordinate types/none
 -> ten disjoint raw term buckets;                            VERIFIED

two pre-reader buckets
 -> termwise zero;                                            VERIFIED

matching/protected/post-reader buckets
 -> completed fixed-reader blocks;                            NO ARROW

no-free/locked buckets
 -> directly heavy/thin critical matching;                    FALSE

locked buckets
 -> R772 null/root-lock release or protected critical
    trichotomy;                                                CORRECT HANDOFF

critical atomic matching subbranch
 -> heavy elimination + thin-gap gate;                        VERIFIED REDUCTION

terminal thin complement block
 -> R788 only after exact fixed-reader completion;             CONDITIONAL

separately completed inherited P/Q blocks
 -> finite linear decay without P=Q;                          CONDITIONAL R788

R789 proper-face exhaustion
 -> compilation of a raw mirror residual;                     FALSE

G_fixed-reader-compiler-exhaustion
 -> side-mirror scalar decay assuming R788;                    SUFFICIENT, OPEN

G_fixed-reader-compiler-exhaustion
 -> absolutely weakest possible compiler premise;             NOT PROVED

adaptive replacement
 -> persistence of inherited witness;                         FALSE

compiler gate / R788 analytic gate / packet bridge;           OPEN

universal multiple mixing or graph counterexample;            NOT OBTAINED
```

No primary file was modified by this audit.
