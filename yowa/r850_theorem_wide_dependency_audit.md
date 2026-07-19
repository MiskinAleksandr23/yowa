# R-850: theorem-wide dependency audit of the compiler--attainment route

## 0. Verdict

Closing the prospective R-847 version of
`G_graph-origin-Schmidt-cycle-release` would **not** prove the universal
multiple-mixing theorem.  It would close only the following terminal leaf:

```text
three-coordinate literal graph cluster
+ one fixed bounded admissible finite-rank attained decoder
+ zero entropy
+ Schmidt rank at least two
+ fully lacunary row differences
 -> contradiction.                                           (0.1)
```

R-823 already closes Schmidt rank one and recurrent/fixed nonzero row
differences.  R-838 reduces the remaining leaf to an all-separated trace
whose graph limit is one and whose product value would be zero.  R-844 adds
weighted spherical and purity identities but does not prove that release.
Thus R-847 sits at the last arrow of (0.1), not at the entrance to the
threefold problem and not at the end of an all-orders induction.

Along the nominated

```text
least bad row -> fixed-payload compiler -> response-minimal saturation
 -> R-817 attainment -> R-823/R-838 decoder exclusion
```

route, granting R-847 still leaves five theorem-wide macro bridges:

1. compiler/exhaustiveness;
2. one legal response-minimal fixed payload for the infinite endpoint
   catalogue;
3. response-minimal relative-square saturation, or an equivalent exclusion
   of every strict response sector;
4. conversion of R-817's abstract attained equality into one fixed bounded
   admissible finite-rank literal graph decoder;
5. an arbitrary-arity terminal and induction closure.

The word "independent" here means that no frozen implication supplies one
bridge from the others and the cited reports give separate exact firewalls.
It is not a model-theoretic independence claim.  The local R-838 trace
release is a sixth open box before R-847 is granted, but it is not itself a
theorem-wide bridge.

---

## 1. The part of the least-order reduction which is frozen

Assume a counterexample and choose the least failed finite order `r>=3`.
After a common translation and a finite-permutation subsequence, one has a
single signed row

```text
n_j=(0,n_(1,j),...,n_(r-1,j)),
min_(p!=q)|n_(p,j)-n_(q,j)| -> infinity,
```

and a nonproduct graph cluster `kappa`.  Minimality makes every strict
coordinate marginal of `kappa` product.  With the first role as source and
the other `s=r-1` roles as the remote product space, disintegration gives a
Markov intertwiner

```text
Q:L2(X^s)->L2(X),              Q U^(tensor s)=UQ,            (1.1)
```

whose nonconstant response is confined to the pure top Hoeffding sector.
The registered relative-Pinsker localization permits the bad branch to be
studied over a mixing zero-entropy factor.  These reductions preserve
arbitrary signs and ordinary pairwise separation.

What they do **not** do is set `r=3`, choose one terminal compiler reader,
produce saturation, or produce a finite-rank decoder.

---

## 2. Exact dependency map

The frozen implications and missing arrows are:

```text
least failed arbitrary signed order r
  -> nonproduct literal graph cluster with all strict faces product   PROVED

  -> one completed single-reader, fixed-payload, phase-persistent
     R-791/R-804 leaf family                              OPEN: C1

  + one legal response-minimal payload for all endpoint differences OPEN: C2

  + average Gamma / relative-square saturation                       OPEN: C3

  -> one nonzero attained pure-top equality                 PROVED: R-817

  -> one fixed bounded admissible finite-rank literal decoder         OPEN: C4

  if r=3:
       rank one or recurrent row differences               CLOSED: R-823
       rank >=2, fully lacunary
         -> identity/Theta Schmidt cycle                    PROVED: R-838
         -> all-separated trace has product value zero       OPEN: R-847
         -> contradiction

  if r>3, or for induction back to every finite order:
       suitable arbitrary-arity decoder exclusion/generalization      OPEN: C5
```

There is also a direct alternative after the first compiler arrow.  The
minimal R-788 assertion

```text
|| average_x S(QA_(d,x)^xi) ||_2 ->0                         (2.1)
```

would kill a branch already represented by one completed fixed reader and
one fixed payload.  This bypasses C2--C4 for that branch.  R-788 neither
proves (2.1) nor proves that every compiler sector has this form, so it is
not an alternative completed theorem route.

---

## 3. What is actually proved at each named stage

| Stage | Exact proved implication | Limitation relevant to the theorem |
|---|---|---|
| R-788 | Its two-leaf square-product gate, if supplied, kills an already represented single-`Q` marked scalar. | The gate is open and the representation is not exhaustive over the mirror-reader compiler. |
| R-824 | Average leaf defect is exactly `Tr[(I-Q^*Q)K_d]`, the difference between a same-row diagonal and a triangular two-row relative-square limit. | Same-row multiplicativity, positivity, the mark and ordinary mixing do not make this trace tend to zero. |
| R-826 | The countable endpoint-output kernel is a legal response quotient; every fixed finite endpoint catalogue admits one simultaneous bounded finite-projective approximation. | One payload for the growing infinite catalogue is open; even perfect kernel removal does not eliminate a strict singular-value sector. |
| R-832 | Finite restriction is an exact projective/nuclear completion problem; a normalized `ell^1` Laurent lift is sufficient. | Bounded approximate Wiener filters have no automatic exact/projective limit; periodic and Hadamard models show projective costs can diverge. |
| R-840 | A scalar von Neumann multiplier exists exactly under a fiberwise range/kernel criterion, and a Wiener representative is an additional requirement. | Its mixing firewall has endpoint graphs but not separated source-power graph origin; `G_source-graph-forces-Wiener-payload-tightness` remains open. |
| R-817 | Persistent fixed marked response on the same uniformly bounded leaves plus average Gamma tending to zero gives a nonzero exact pure-top equality vector. | The vector is obtained as a weak limit in the closed top Hilbert space; finite Schmidt rank and a legal fixed graph pullback are not conclusions. |
| R-819 | For a triple cluster, `K_0:H tensor H->H` contains exactly all nonproductness; same-row Gram is `I`, crossed Gram is `K_0^*K_0`. | It proves neither `K_0=0`, universal cluster weak mixing, nor norm attainment.  The strict-channel branch remains. |
| R-823 | A **given fixed bounded admissible finite tensor** attaining equality yields a literal perfect-secret decoder; rank one at zero entropy and recurrent row differences are impossible. | The fully lacunary finite-rank `R>=2` branch remains; the hypothesis is stronger than abstract attainment. |
| R-838 | In that remaining triple branch, same-row compressed Gram tends to `I_R` and an all-six-separated crossed Gram tends to `Theta`, with `Tr Theta=1` and `||Theta||<1`. | The scalar trace release from graph carrier to product carrier is open. |
| R-844 | Section privacy gives exact weighted spherical frames, purity core `s^2 Tr(Theta^2)` and positive wandering defect. | A conditional-replica grid, including the balanced constant-modulus rank-two case, realizes the whole ledger without scalar-power row origin; no release follows. |

---

## 4. The five remaining theorem-wide macro bridges

### C1. Compiler/exhaustiveness

The passage from an arbitrary least-order witness to the R-788/R-791 leaf
normal form is not frozen as a theorem.  R-796 finds one unordered reader
orbit `{00/P,11/Q}` but ten oriented raw buckets:

```text
2 pre-reader buckets                                      closed;
2 matching-row + 2 protected/chart-changing
  + 2 post-reader buckets                                 open/outside R-788;
2 no-free/locked buckets                                  enter R-772;
  only a protected critical atomic/thin/complement child  eligible for R-788.
```

R-788 can be applied separately to completed `P` and `Q` blocks and to a
fixed finite sum of them.  It does not turn the coupled weighted mirror
residual into such blocks.  Matching-row covariance, chart transport,
post-reader chronology, the locked-parent handoff and, for adaptive packets,
response-preserving packet replacement remain compiler sectors rather than
analytic consequences of R-788.

### C2. One fixed response-minimal payload

Leafwise Hilbert minimization is the abstract projection
`P_((ker Q)^perp)`, but unequal endpoint multiplication need not commute
with it.  The legal statement must realize all endpoint constraints by one
bounded symmetric finite-projective payload, fixed before depth, leaf,
reader and later graph choices.  Finite-catalogue approximation is proved;
uniform projective/Wiener tightness is not.  R-832 and R-840 sharpen, rather
than close, this gate.

### C3. Response-minimal saturation / strict-channel elimination

Even after C2, one must prove

```text
Tr[(I-Q^*Q)K_d] ->0.                                      (4.1)
```

Equivalently, the separated relative square must inherit a moving
same-index equality for the actual response-minimal family.  R-826 proves
that kernel removal alone cannot do this when the response-cyclic channel
is strict, and independent powers cannot amplify its maximal correlation.
Thus C3 is separate from C2.  Once C3 holds on the phase-persistent family,
R-817 supplies exact abstract attainment; there is no further compactness
gap at that particular step.

### C4. Abstract attainment to a fixed finite graph decoder

R-817's output is an equality vector in a closed Hilbert top sector, obtained
as a weak subsequential limit of moving leaves.  It need not be algebraic,
finite Schmidt rank, or canonically evaluable on the singular finite graph
measures.  R-819 and R-823 explicitly restrict their strong graph-decoder
argument to a fixed bounded admissible finite tensor.  Approximating the
abstract equality vector by a sequence of finite tensors changes the tensor
with the accuracy and does not give R-823's one fixed decoder with error
tending to zero.  No frozen report proves this exposure step.

### C5. Arbitrary arity and induction closure

R-823/R-838 use two remote roles and the three reroots of a triple.  For
`r>3`, R-817 would produce an `(r-1)`-input pure-top secret.  Grouping the
remote roles into two blocks does not give the scalar-power triple syntax of
R-823: a block contains several different graph times, its system is a
Cartesian power, and the literal three-reroot packet identities are lost.

There is no frozen theorem saying that threefold mixing implies mixing of
all finite orders.  The audited R-510/R-714 alternative says something
different: every failure can be amplified, in the same transformation and
with signed separation, to a marked proper-independent row at one fixed even
arity `R>=6`; an exclusion theorem for **every** such even `R` would imply all
orders.  No R-823/R-838 analogue for those arities has been proved.

Consequently the least-order induction closes only after the contradiction
is available for an arbitrary least `r`, or after an independently proved
arity-amplification terminal valid for every marked even arity.  A solved
triple attained branch cannot be inserted as the missing induction step.

---

## 5. Cross-check against the canonical triple route

R-819 gives a useful independent audit of the same conclusion.  For a
triple, productness is exactly `K_0=0`.  Its frozen case split is

```text
non-weakly-mixing literal cluster: universal cluster gate open;
weakly mixing but strict K_0 channel: same-sequence release open;
attained bounded finite-tensor channel: hard decoder frontier;
  rank one/recurrent differences: closed by R-823;
  rank >=2 fully lacunary: R-838/R-847 trace-release leaf.
```

Therefore R-847 would remove only the last line.  It would not show that a
general nonzero `K_0` attains its norm, still less that it attains it on a
bounded finite tensor.  This is why even the full threefold theorem would
remain open after the local release unless C1--C4 or a different direct
R-819 release were also proved.

---

## 6. Final status

The exact strongest conditional statement supported by the frozen chain is:

```text
C1 + C2 + C3 + C4
+ the R-823 rank-one/recurrent exclusions
+ R-847 for the rank>=2 lacunary branch
 -> contradiction to a least failed r=3 witness along this
    compiler route, hence closure of the threefold step.       (6.1)
```

Adding C5, with all quantifiers uniform only in the logically required
fixed-arity sense, would then connect an arbitrary least failed signed order
back to all finite orders.  None of C1--C5 is currently proved.  R-844 does
not reduce their number.  No universal theorem and no graph-origin
counterexample is claimed in this audit.
