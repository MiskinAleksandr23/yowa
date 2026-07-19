# R-884/R-893/R-896: Kalikow spraying needs a nested coloured-microreturn package

## 0. Verdict

**NO GENERAL SCHUR RELEASE PROVED / THE RANK-ONE INPUT IS ISOLATED /
ZERO-ENTROPY NAME COMPLEXITY DOES NOT REPLACE IT / THE LOCAL ONE-SCALE GATE
IS SEPARATED FROM THE FULL NESTED BIDIRECTIONAL TRANSFER.**

The direct scalar route leaves, already for `s=2`, a mixing zero-entropy
transformation `T` and a nonproduct pairwise-independent threefold graph-limit
joining.  Kalikow's theorem rules this out when `T` has rank one.  This report
tests whether the rank-one proof can be transplanted by replacing its one
generating tower by the subexponentially many typical names supplied by zero
entropy.

The transplant stops at a precise place.  Rank one supplies one uncoloured
tower whose rungs approximate every fixed reader and whose spacer/return
variable has uniformly small atoms.  The number of spacer values capable of
making two adjacent generations bad is bounded independently of the tower
height.  Hence

```text
(number of double-bad spacer values)
    * (largest spacer atom) ->0.                         (0.1)
```

For a general zero-entropy system, Shannon complexity gives a global catalogue
of typical finite-partition names with

```text
log(number of typical colours)=o(height).                (0.2)
```

An arbitrary shrinking Rokhlin base need not sample that global typical set:
it may concentrate inside the exceptional set.  Even granting a compatible
coloured castle whose tower mass does inherit the catalogue, (0.2) gives
neither a colour-uniform bound on the number of double-bad spacer values nor
diffuseness of the spacer law after conditioning on colours.  Mixing controls
correlations of each *fixed* positive-measure set; it is not uniform over the
shrinking, height-dependent colour cells.  Thus (0.2) does not imply (0.1).

The exact **local one-scale** replacement isolated below has an outer tower
limit and an inner late-row limit:

```text
lim_(h->infinity) limsup_(j->infinity)
 [B_h Delta_(h,j)+one_scale_error_(h,j)]=0.               (0.3)
```

Equivalently, given an accuracy, first choose `h` sufficiently large and only
then choose the graph row/time parameter `j` beyond a threshold depending on
`h` and the accuracy.  At fixed `h`, the late-row expression may plateau at a
positive height-dependent value; it is not asserted to tend to zero.  Here
`B_h` bounds the number of double-bad spacer values after all relevant
colour/rung data are fixed, and `Delta_(h,j)` is the largest conditional
spacer atom under the same data.  This closes the one-scale double-bad estimate
only.  Kalikow's full conclusion additionally uses a
finite compatible nested scale chain, forward and reverse-time versions,
generation containment, height and boundary control, and one common late
graph row chosen after all scales.  Rank one supplies that whole package.
Zero entropy alone supplies none of it.

A finite additive-parity firewall makes the logical gap exact: for arbitrarily
long nominal blocks it has constant (hence subexponential) name complexity,
all pair marginals product, and maximal triple dependence, while the hidden
spacer/type variable is deterministic after two colours are known.  This is a
finite information firewall, not a stationary mixing graph counterexample.

Consequently the fresh Kalikow/Ryzhikov route gives a useful new normal form
for the missing step but does not prove `G_2`, any `G_s`, threefold mixing in
general, or Rokhlin's multiple-mixing implication.

---

## 1. Input from the audited direct route

R-865 and R-881 reduce a hypothetical failure of threefold mixing to a
pairwise-independent graph-limit joining

```text
lambda_j=(id,T^(a_j),T^(b_j))_*mu ->lambda,                (1.1)
```

on a mixing zero-entropy factor, with the three pair marginals of `lambda`
equal to `mu tensor mu` but `lambda!=mu^3`.  Equivalently, for some fixed
bounded centred `phi,psi`, the literal packets

```text
xi_j=U^(a_j)phi U^(b_j)psi /(||phi||_2||psi||_2)           (1.2)
```

have a nonzero weak common component.  The only surviving branch has

```text
<xi_i,xi_k> ->theta,                  0<theta<1.            (1.3)
```

Kalikow's 1984 theorem says that (1.1) cannot be nonproduct if `T` is rank
one.  The 2026 exposition by Ryzhikov packages the proof as light-block
spraying followed by a Blum--Hanson average.  Neither source states the
unrestricted zero-entropy replacement attempted here.

For triples, the usual positive-gap convention and the present arbitrary
signed pairwise-separation convention are equivalent after translating all
three times by one coordinate and ordering the resulting integers.  Thus the
quantifier is not the point at which the rank-one proof fails.

---

## 2. What the rank-one proof actually uses

Fix a finite algebra of test sets.  A sufficiently high rank-one tower has
height `h`, error mass `e_h->0`, and the following properties.

### 2.1 One repeated name

Every test set is approximated by a union of *uncoloured rungs*.  Successive
copies of the height-`h` tower therefore carry the same membership pattern.
There is no moving catalogue of tower names over which a later union bound is
needed.

### 2.2 Generations and one spacer variable

Along almost every orbit, tower blocks of length `h` are separated by error
gaps.  If `K_h` is the gap following the current block, then

```text
E(K_h)/h ->0.                                             (2.1)
```

The rung coordinate inside a copy and its following `K_h` have the uniformity
needed in Kalikow's conditioning argument.

### 2.3 Microreturn diffuseness

The high tower refines a fixed lower tower.  Choose a lower rung `S` of very
small positive mass.  If `K_h=k`, returning to the corresponding high-tower
rung forces a return of `S` at time `h+k`.  Mixing of the *fixed* set `S` then
gives

```text
sup_k P(K_h=k) ->0.                                       (2.2)
```

The fixed lower rung is essential: mixing is being applied to one set selected
before `h` tends to infinity, not uniformly to arbitrary shrinking bases.

### 2.4 A height-independent exceptional-shift count

A soft consequence of twofold mixing is that, for fixed test sets and fixed
accuracy, only at most `Q` shifts can have a large correlation defect; `Q`
does not depend on the remote gap.  Kalikow's two adjacent-generation argument
uses this twice.  Once the relevant rung data are fixed, fewer than `4Q^2`
spacer values can make both generations bad.  Hence their total conditional
mass is at most

```text
4Q^2 sup_k P(K_h=k | relevant rung data),                 (2.3)
```

and the rank-one conditional-independence bookkeeping reduces the conditional
atoms in (2.3) to the diffuse law in (2.2).

### 2.5 Nested-scale covering

Finally, the repeated tower names nest.  A multiscale decomposition covers a
long orbit interval by generations for which one of each two consecutive
blocks is good.  Averaging those blocks yields the product triple moment.  In
the joining presentation, the same mechanism says that heavy blocks create a
positive amount of diffuse dust; Blum--Hanson turns the diffuse off-diagonal
average into the product joining.

The proof therefore uses more than small entropy.  Its decisive resource is
the conjunction

```text
one repeated generating name
 + a colour-free exceptional-shift bound
 + conditional microreturn diffuseness.                  (2.4)
```

---

## 3. What zero entropy supplies, and what it does not

Let `P` be a fixed finite partition.  Zero entropy says that for every
`delta>0` and all sufficiently large `h`, a set of `P_[0,h)`-names of
cardinality at most

```text
exp(delta h)                                               (3.1)
```

carries **global ambient mass** at least `1-delta`.  This is the only castle
input licensed by entropy at this point.  If `B_h` is an arbitrary shrinking
Rokhlin base, the conditional fraction of typical names on `B_h` need not be
large: `B_h` may lie mostly or entirely in the global exceptional set.

Accordingly, the remainder of this section grants, rather than derives, a
compatible coloured tower/castle on whose tower mass the test sets have a
subexponential typical-name catalogue.  Even under that extra grant, the
following uniformities from (2.4) are absent.

1. Different colours carry different rung-membership patterns.
2. A typical colour may have mass tending to zero.
3. The mixing threshold for a colour cell may grow arbitrarily with `h`.
4. The next return/spacer can be almost deterministic after the present colour
   is known, even though its unconditional law is diffuse.
5. The mixing exceptional-shift lemma has a bound depending on the mass and
   identity of the conditioned set.  Summing it over a moving catalogue of
   colours is not controlled by the logarithmic estimate (3.1).

There are two distinct illegitimate inferences:

```text
global zero-entropy typical names
  =>the same relative catalogue on an arbitrary shrinking tower base;

even a compatible subexponential number of tower colours
  =>uniform mixing on all colour cells
  =>diffuse conditioned spacer laws.                      (3.2)  FALSE
```

The order of quantifiers matters.  For a fixed finite partition, ordinary
mixing can be made uniform over its finitely many atoms by waiting long enough.
Here the partition itself changes with `h`, its atoms shrink, and the return
times whose atoms must be bounded are part of the same height-dependent tower.
The required estimate is therefore a triangular-array estimate, not the
definition of mixing.

---

## 4. The local gate and the full transfer package

The gap can be stated without committing to one particular castle notation.
For a finite test algebra and accuracy `epsilon`, take a coloured tower/castle
at scale `h`.  After discarding its error and unacceptable fibres, fix all
colour and rung data used in the two adjacent-generation argument.

Let `h` denote a tower scale and, after it has been selected, let `j` denote
the subsequently late graph-row/time parameter.  Define

```text
B_h = maximum number of spacer values that can make both
      adjacent generations epsilon-bad, over admissible fixed data;

Delta_(h,j) = maximum conditional atom
              P(K_(h,j)=k | the same fixed data),
              over admissible fixed data and k.            (4.1)
```

Then the union-bound step is exactly

```text
P(double bad | fixed data) <=B_h Delta_(h,j).              (4.2)
```

This isolates the exact local union-bound gate.

### `G_Kalikow-one-scale-coloured-double-bad`

> For every finite test algebra and `epsilon>0`, one can first choose a
> sufficiently high coloured tower scale `h` and then a threshold
> `J(h,epsilon)` such that for every `j>=J(h,epsilon)`, the discarded
> one-scale mass plus `B_h Delta_(h,j)` is below `epsilon`, in both the
> successor and predecessor versions of the two-adjacent-generation argument.

In limit notation this is (0.3).  It is **not** a fixed-`h` assertion.  At a
fixed tower scale, late graph rows only make their conditional distributions
approach the height-`h` spacer/rung laws; the tower error and largest spacer
atom can remain positive.  Their smallness comes from the outer choice
`h->infinity`.

Rank one proves this locally with `B_h<=4Q^2`: its largest unconditional
spacer atom and tower error become small as `h->infinity`, while late graph
rows make the required fixed-height conditional laws close to those spacer
laws.  More precisely, the original proof also uses exact independence of the
current rung coordinate and its spacer, late approximate independence of a
remote rung from the current rung/spacer data, and a nested lower-rung return
estimate.  An unconditional statement `sup_k P(K_h=k)->0` is not a substitute
for those conditioned identities or for the order of limits.

The local gate alone does **not** imply productness.  Kalikow's Section 6
uses additional data which must survive any transfer:

1. for the fixed test algebra and accuracy, a finite chain of mutually
   compatible, sufficiently high nested scales, selected before the remote
   graph times;
2. generation containment, strong height separation, and control of tower
   errors, boundaries, short generations and unreasonable fibres at every
   selected scale;
3. the local double-bad release at every scale in both forward and reverse
   time;
4. colour/rung/spacer conditioning estimates uniform over the finitely many
   selected scales;
5. only after the whole finite scale chain is frozen, one common graph row or
   pair of remote times chosen beyond the maximum of the finitely many
   scale-dependent thresholds, so all estimates hold simultaneously;
6. the nesting/covering recurrence which turns the scale-by-scale statement
   into a good-generation density estimate.

Call this conjunction

### `G_Kalikow-compatible-nested-bidirectional-transfer`.

This full gate, not (4.2) alone, lets the unchanged final Kalikow argument
force the pairwise-independent graph-limit joining to be product and hence
close `G_2`.  Rank one supplies the full gate.  Bare zero entropy supplies
only the global statement (3.1); it proves neither the existence of the
compatible coloured castles nor the local or nested transfer estimates.

Neither gate is advertised as smaller than the open theorem.  They separate
the exact local probability estimate from the global multiscale chronology
which was conflated in the original R-884 freeze.

---

## 5. Finite zero-rate parity firewall

Fix an integer `q>=2`.  Let `A,B` be independent uniform variables on
`Z/qZ`, and put

```text
C=A+B mod q.                                               (5.1)
```

Then every pair among `(A,B,C)` is independent and uniform, while `C` is
determined by `(A,B)`.  For the character `chi(x)=exp(2 pi i x/q)`,

```text
E chi(A) chi(B) conjugate(chi(C))=1.                       (5.2)
```

Regard `(A,B,C)` as the colour information attached to a nominal block of
length `h`.  The number of possible triples is `q^2`, so

```text
log(q^2)/h ->0.                                           (5.3)
```

Thus the colour information has zero rate and all controlled pair marginals
are product, yet the top relation is maximal.  If the next spacer/type is
chosen as any deterministic function of `(A,B)` that records `C`, its largest
conditional atom is exactly one.  No amount of subexponential colour counting
turns that atom into a diffuse law.

This finite model is deliberately weaker than the target hypotheses.  It is
not a stationary mixing process, not an off-diagonal graph limit of one `T`,
and not a counterexample to Rokhlin.  It proves only the exact logical point:
zero entropy rate, pairwise product faces and finite counting do not imply the
conditioned microreturn estimate (4.1).

---

## 6. Why graph origin has not yet repaired the gap

The approximating measures in (1.1) are genuine off-diagonal graphs.  This
does give more than the firewall in Section 5:

* diagonal invariance of the limiting joining;
* pairwise product marginals from twofold mixing;
* arbitrary thinning of the remote graph times;
* literal packet readers and the strict Gram law (1.3).

But none of these statements currently constructs a compatible nested coloured
castle, nor bounds returns of its height-dependent atoms uniformly after the
other colours/rungs have been fixed.  Pairwise independence removes any
condition involving only one other role; the conditioning in `Delta_(h,j)`
contains the full top interaction.  Replacing it by unconditional mixing is
exactly the invalid step exposed by the parity firewall.

The scalar common component `eta` also does not itself create dust.  Row
averaging recovers `eta`, as in R-879/R-883, but coloured spraying needs the
whole conditional distribution of fibres, not only the conditional mean of
one selected reader.

For `s>=3`, even the full compatible nested bidirectional transfer for triples
would not finish the induction.  One would need the corresponding
`(s+1)`-fold transfer statement, or another argument proving every strict
packet gate `G_s`.  Thus this attack neither creates an arity descent nor
changes the R-881 dependency map.

---

## 7. Exact status

```text
rank-one repeated tower
  ->bounded double-bad spacer catalogue
  ->diffuse conditional spacer law
  ->Kalikow dust / Blum--Hanson
  ->threefold mixing;                                      PROVED (rank one)

zero entropy
  ->global subexponential typical-name catalogue;          PROVED

global typical-name catalogue
  ->compatible coloured castle carrying that catalogue;    NOT DERIVED

even granting a compatible coloured castle
  ->lim_h limsup_j [B_h Delta_(h,j)+error_(h,j)]=0;        FALSE AS A
                                                             FORMAL INFERENCE

G_Kalikow-one-scale-coloured-double-bad
  ->one-scale successor/predecessor release;               VALID CONDITIONAL

one-scale release alone
  ->product joining;                                       FALSE

same-one-T graph origin + zero entropy
  ->G_Kalikow-compatible-nested-bidirectional-transfer
  ->G_2;                                                   OPEN

G_2 alone
  ->all G_s, s>=3;                                         NOT DERIVED
```

Repaired R-884/R-893/R-896 therefore isolates the correctly ordered local and
global rank-one transfer gates separately and records the precise zero-entropy
firewall.  It supplies no complete affirmative proof and no counterexample.
