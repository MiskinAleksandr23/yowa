# R-922: hostile audit of the R-919 distinct-reader cycle collapse

## 0. Verdict

**PASS / THE TWO-READER RECTANGLE AND ITS SIGNED REINDEXING ARE EXACT /
THE ENLARGED-ROOT CONDITIONAL-IID THEOREM REALLY COLLAPSES THE ROW LAW /
THE WEAK-MIXING STEP IS USED ONLY FOR A RATIO READER ON THE ORIGINAL
SYSTEM / ROOT ENLARGEMENT IS CORRECTLY FIREWALLED / THE FIBREWISE TV
ESTIMATE IS VALID / FAIR CENTERED SIGNS DENSELY SPAN THE CENTERED
HILBERT SPACE, SO THE NONZERO TOP CHANNEL CAN LEGALLY BE RE-EXPOSED ON A
SIGN TENSOR BEFORE ROW SELECTION / THE AUDITED NORM-ONE EXCLUSION THEN
PUTS THAT NEW WITNESS IN THE STRICT BRANCH / THE MOVING-CYCLE REPLICA
CLOSURE, `G_2`, AND TRIPLE MIXING REMAIN OPEN.**

No repair of the frozen R-919 primary is required.  Its theorem is a
conditional no-go result: it proves that a very strong, moving-cycle-
compatible realization of conditional replicas would force `theta=1`.
It does not derive that realization from R-883 or from the actual strict
packet tail.

Two scope points are worth making explicit, but both are already respected
by the primary.

1. The assertion that all complete rows coincide uses the countability of
   the listed row family and of `Z`; the one-coordinate conclusions may
   therefore be intersected on one full-measure set.
2. The norm-one exclusion used after sign re-exposure is imported from the
   audited R-865 route.  R-922 pins that audited bundle independently.  It
   is not a consequence of the rectangle calculation alone.

The primary files were not edited.

---

## 1. Integrity and executable checks

The authoritative primary manifest
`distinct_reader_cycle_collapse_r919.sha256` has SHA-256

```text
59c575d690d2ecb638ff6b9d5c74f86c7820301f92a0bcb52cdb451f90478c2a.
```

It freezes

```text
11c6880a83af7717bcaa00937ae18f74a1cc0a249c2793bded7b2c0f51be53fc
    r919_distinct_reader_cycle_collapse.md
a1595848be9c7aaf8aac26abc03c1b8d654ce3b3a819283c6a5a9280a9beade0
    verify_r919_distinct_reader_cycle_collapse.py
```

and pins the audited R-915 and repaired/audited R-883 bundles.  Both the
manifest and primary checker pass.  The independent R-922 checker also
pins the combined audited R-865 bundle, whose digest is

```text
ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a.
```

That additional pin freezes the theorem used to exclude the new sign
witness's `theta=1` branch.

The R-922 checker independently exhausts the two-reader rectangle, tests
the exact row reindexing with signed anchors and gaps, checks conditional
product collapse on a new rational grid, verifies the collider after root
enlargement, computes the sharp total-variation shadow for every two-sign
relation law on a rational grid, tests signed-period/gcd propagation, and
checks that balanced signs and their pure tensors have the full expected
finite-dimensional ranks.  These are finite algebraic shadows; the proof
audit below supplies the functional-analytic and ergodic steps.

---

## 2. The distinct-reader rectangle and reindexing

For signs `F,G`, set

```text
E_d(s)=F_s G_(s+d),                 J_t=F_tG_t.
```

Expansion of the four edges gives

```text
E_p(s)E_p(s+q)E_q(s)E_q(s+p)
 =F_s^2 G_(s+p) F_(s+q)G_(s+p+q)
   G_(s+q)F_(s+p)G_(s+p+q)
 =J_(s+p)J_(s+q).                                      (2.1)
```

The apparent asymmetry is genuine: the surviving vertices are `s+p` and
`s+q`, not `s` and `s+p+q`.  Put

```text
p=d_i=b_i-a_i,       q=d_j=b_j-a_j,       s=a_i+u,
v=u+a_i-a_j.
```

Then the four left factors in (2.1) are exactly

```text
H_i(u), H_i(u+d_j), H_j(v), H_j(v+d_i),                 (2.2)
```

and its right side is

```text
J_(b_i+u)J_(a_i+u+d_j).                                 (2.3)
```

In particular, the second site is generally not `b_j+u`.  The calculation
uses no order or positivity, so negative anchors and negative gaps are
fully covered.

---

## 3. Enlarged-root conditional iid really forces collapse

Write `H_j(t)=S_tB_j(t)` and let `mathcal R` contain every `S_t` and
`J_t`.  For distinct rows `i != j`, the rectangle becomes

```text
A_i C_j=D_(i,j,u),                                      (3.1)
```

where `A_i` is an increment of complete row `B_i`, `C_j` is an increment
of complete row `B_j`, and `D` is an `mathcal R`-measurable sign.  Given
`mathcal R`, complete-row independence applies even though the two
increments use different internal time coordinates.  Hence

```text
1=|E[D A_iC_j|mathcal R]|
 =|E[A_i|mathcal R]| |E[C_j|mathcal R]|.                (3.2)
```

Both factors have modulus at most one.  Each increment therefore has a
point-mass conditional law.  Equality of the complete-process kernels,
not independence within a row, transfers the first increment law to every
row.  Thus, simultaneously for all countably many labels, gaps and times,

```text
B_q(u)B_q(u+d_j)=kappa_(j,u)(mathcal R).                 (3.3)
```

For two replicas `q,r`, their ratio process

```text
R_u=B_q(u)B_r(u)
```

satisfies `R_(u+d_j)=R_u` for every listed nonzero gap.  A single gap is
already enough for the ergodic conclusion; alternatively, finitely many
of the gaps realize their eventual gcd by Bezout.  There is no illicit
infinite Bezout operation.

The decisive typing is also correct.  At this point `B_q` and `B_r` are
assumed to be complete readers on the original system, so

```text
R_u=R_0 o T^u.
```

Consequently `R_0` is invariant under a nonzero power of the original
weakly mixing `T`.  Every nonzero power of a weakly mixing transformation
is ergodic, and hence `R_0=c` for a deterministic sign `c`.  This step is
not applied to an abstract relative-product extension.

Conditional iid at time zero gives

```text
P[B_q(0)!=B_r(0)|mathcal R]=2p(1-p)<=1/2.
```

Thus `c=-1` is impossible.  If `c=1`, the displayed probability is zero,
so `p` is zero or one.  Repeating at every integer time and taking a
countable intersection makes the full conditional process kernel a Dirac
mass and makes all rows agree.  Since `H_j=SB_j`, every off-diagonal packet
Gram is then exactly one.  The conclusion `theta=1` follows with no entropy
hypothesis; weak mixing is used only at the ratio-collapse step.

---

## 4. Root enlargement and the fibrewise TV estimate

The collider example is exact.  Independent fair signs `U,V` are iid over
the trivial root, but after adjoining `J=UV`, their conditional joint law
is diagonal on `J=1` and anti-diagonal on `J=-1`.  Each conditional
marginal remains fair, while its total-variation distance from the product
law is `1/2`.  Conditional independence therefore cannot be promoted from
an old root to the enlarged root containing `J`.

The quantitative statement is likewise correct with its stated fibrewise
quantifier.  On one root fibre let `Q` be supported on `AC=D`, and let `P`
be the product of the `Q` marginals.  From `TV(Q,P)<=delta`,

```text
P[AC!=D]<=delta,
D E_P[A]E_P[C]=E_P[DAC]>=1-2delta.                      (4.1)
```

Since both means have modulus at most one, each has modulus at least
`1-2delta`.  Two iid copies of the first marginal consequently obey

```text
P[A!=A']=(1-E_P[A]^2)/2
 <=2delta-2delta^2<=2delta.                              (4.2)
```

For the two-point relation laws the first inequality is sharp.  An
averaged conditional-TV assumption would only give integrated versions of
(4.1)--(4.2), as R-919 correctly warns.  These estimates still provide no
uniform approximation on offsets moving with the packet rows.

---

## 5. Fair signs densely span `L2_0`

Let

```text
mathcal F={2 1_A-1: mu(A)=1/2}.
```

The orthogonal-complement proof in R-919 is sound, including for complex
`L2`.  If `h in L2_0` is orthogonal to `mathcal F`, then
`int_A h=0` for every half-measure set `A`.  For equal-measure sets `B,C`
of measure at most `1/2`, put

```text
r=mu(B\C)=mu(C\B).
```

The complement of `(B\C) union (C\B)` has measure `1-2r`, which is at
least `1/2-r`.  Nonatomicity therefore supplies a disjoint filler `D` of
measure `1/2-r`.  Comparing the two half-sets

```text
(B\C) union D,             (C\B) union D
```

shows `int_B h=int_C h`.  If either the real or imaginary part of `h` were
not essentially constant, equal positive-measure subsets of two separated
level sets would contradict that equality.  Hence `h` is constant, and
its zero mean makes it zero.  Thus the complex linear span of `mathcal F`
is dense in `L2_0`.

The base available in R-865 is nonatomic.  Weak mixing implies ergodicity;
if an atom existed, ergodicity would force its finite equal-mass orbit to
have full measure.  A finite cyclic system is weakly mixing only in the
one-point case, and that case has no nonzero centered top channel.  Thus no
unstated nonatomic extension is being introduced.

The independent finite shadows are also exact: on an even uniform
`n`-point space, balanced signs span the `(n-1)`-dimensional zero-sum
subspace.  Indeed a difference of two balanced signs which differ by one
swap is `2(e_i-e_j)`.  Their pure tensors consequently span the full
`(n-1)^2` centered tensor square.  The R-922 checker verifies these ranks
for catalogues different from the primary checker's smallest case.

---

## 6. Top-channel re-exposure and strictness are legal

After the Pinsker-first localization and choice of the nonproduct graph
cluster, the audited R-865 route has one fixed nonzero contraction

```text
K_0:L2_0(mu) tensor L2_0(mu) -> L2_0(mu).               (6.1)
```

If `K_0(F tensor G)=0` for every `F,G in mathcal F`, bilinearity makes it
zero on the algebraic tensor product of the two dense spans, and continuity
makes `K_0=0`, a contradiction.  Therefore some fixed fair centered signs
obey

```text
K_0(F tensor G)!=0.                                     (6.2)
```

This choice is made for the already fixed channel and before selecting or
thinning graph rows.  The literal pullbacks remain

```text
H_j(t)=F_(a_j+t)G_(b_j+t),                              (6.3)
```

on the same signed graph sequence.  Since `F` and `G` are signs,
`||F tensor G||_2=1` and every pullback has norm exactly one.  Graph
convergence gives weak limit `K_0(F tensor G)`, so

```text
theta=||K_0(F tensor G)||_2^2>0.                         (6.4)
```

Contractivity gives `theta<=1`.  If equality held, conditional variance
would give the same fixed bounded centered rank-one decoder as in R-865.
The audited zero-entropy norm-one theorem applies to every such nonzero
rank-one tensor, not just to a previously selected witness, and excludes
equality.  Hence the newly exposed sign witness legally lies in
`0<theta<1`.  The tail-uniform Gram selector can then be rerun for this
fixed pair.  No post-selection sign approximation is being made.

If `F=G`, the R-915 single-reader identity applies.  Otherwise R-919's
two-reader identity applies (and in fact also remains valid when they
coincide).  This syntactic reduction does not manufacture the enlarged-
root full-process conditional iid hypothesis.

---

## 7. Relation to R-883 and final ledger

R-883 gives, for each fixed number of late rows and fixed cylinder tests,
an abstract graph-cluster limit which is relatively iid over the full root
coordinate.  That root indeed contains each fixed `S_t` and `J_t` reader.
The remaining mismatch is not ordinary root measurability:

```text
R-883 replicas: abstract relative-product coordinates after a limit;
R-919 replicas: fixed complete readers on the original T which retain
                rectangles at offsets moving with their row labels.
```

Finite literal rows retain the rectangles but are not conditionally iid;
the limiting replicas are conditionally iid but fixed-cylinder convergence
does not retain `u+d_j`, `u+a_i-a_j`, and
`u+a_i-a_j+d_i` as the row labels move.  Their ratio is also not thereby
an observable of the original weakly mixing system.  R-919 does not cross
either boundary.

```text
primary manifest and checker                                      PASS
distinct-reader rectangle and exact signed reindexing             PASS
enlarged-root conditional iid -> deterministic increments          PASS
ratio is an original-T reader under the theorem's hypothesis        PASS
weak mixing -> deterministic ratio -> point-mass row kernel         PASS
root-enlargement collider                                           PASS
fibrewise TV inequalities and constants                            PASS
fair centered signs densely span complex L2_0                      PASS
top channel re-exposed before row selection                        PASS
audited norm-one exclusion -> strict sign witness                  PASS

iid over a smaller root survives adjoining J                       FALSE
R-883 retains moving rectangles on original-T replicas             NOT PROVED
G_R919-distinct-reader-moving-cycle-replica-closure                 OPEN
strict graph gate G_2                                               OPEN
triple and higher-order mixing                                      OPEN
same-one-T graph counterexample                                     NONE
```

The final R-922 verdict is **PASS**.  R-919 removes the algebraic
distinct-reader objection, but it does not shorten the theorem-strength
quantifier bottleneck: one still has to put conditional replica structure
and moving literal cycles on the same fixed original-system objects.
