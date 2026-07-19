# R-930: hostile audit of the R-926 relative replica phase firewall

## 0. Verdict

**PASS AFTER REPAIR AND STRENGTHENING / THE TYPED `Z/3Z` CHANNEL HAS
ALL THREE PROPER PROCESS FACES PRODUCT, `theta=1/9`, AND
`K^*K v=(1/9)v` EVEN WHEN `K^*` CONDITIONS ON THE COMPLETE REMOTE
PROCESSES / THE ONE-COPY JOINING IS MIXING, ERGODIC, AND EXTREME / ITS
RELATIVE SQUARE HAS A MEASURABLE HAAR, NONCONSTANT, INVARIANT PHASE
DIFFERENCE / THE RARE-RESET APPROXIMANTS CAN BE COMPLETED BY REVERSIBLE
CONTROLLED FLIPS AND ESCAPING TRACK PERMUTATIONS TO GENUINE
SHIFT-COMMUTING AUTOMORPHISMS / EVERY FIXED PROCESS CYLINDER CONVERGES
WITH ERROR `O(L epsilon_m)`, WHILE INVERSE-DENSITY WINDOWS RETAIN A
RESET / THE AUTOMORPHISMS ARE PROVABLY NOT POWERS / THE EXPLICIT
CARRIER HAS INFINITE ENTROPY / ZERO-ENTROPY REALIZATION, LITERAL POWER
ORIGIN, RELATIVE-PHASE EXCLUSION FOR POWER CLUSTERS, MOVING
SPATIALIZATION, `G_2`, AND TRIPLE MIXING REMAIN OPEN.**

Three issues in the working R-926 bundle were repaired before this audit
manifest was frozen.

1. The first graph completion used noninvertible factor maps and made the
   two complete remote outputs exactly independent at every finite stage.
   That does refute the stated factor-graph shortcut, but it leaves an
   avoidable gap from genuine power graphs.  Section 4 now uses
   track-permutation automorphisms and a reversible controlled flip.  The
   complete finite-stage outputs are necessarily not independent; their
   every fixed joint cylinder converges to the product instead.
2. The explicit countable-track Bernoulli carrier has infinite
   Kolmogorov--Sinai entropy.  R-926 now says this at the verdict, carrier,
   checker, and ledger levels.  It does not claim a firewall on the
   zero-entropy carrier of the active least-failed-order reduction.
3. The `K^*S_0=rho v` proof now explicitly conditions on the complete
   remote processes.  The reduction to one-site Bayes is valid because
   the pairs `(S_t,C_t)` are iid, not merely because `v` has the right
   one-site law.

With these changes, no hidden carrier, conditioning, invertibility, or
ergodic-component claim remains.  The construction is a rigorous firewall
against arguments using only mixing/extremality, proper-face products,
strict `K^*K` contraction, fixed-cylinder limits, and generic commuting
automorphism-graph origin.  It is not a counterexample to a statement
retaining zero entropy or the additive geometry of powers of one
transformation.

---

## 1. Frozen provenance and independent checks

The repaired authoritative primary manifest
`relative_replica_phase_attack_r926.sha256` has SHA-256

```text
0f198aaee4b394b33f7e6889fe0359307abc0793f30e09210c44b500970e9b23.
```

It freezes

```text
8f161325262d0fb62e6bd59b16792d609f52ed89d61b214a1ec1355fed66f0c9
    r926_relative_replica_phase_attack.md
9ed9897a34f6d8bc21d50979dc5c3ffa8931ecf8432cb3fd4b2e97e611befbf0
    verify_r926_relative_replica_phase_attack.py
```

and pins the R-920 and R-919 manifests.  Every primary-manifest entry and
the repaired primary checker pass.

The independent R-930 checker uses a longer finite process block than the
primary.  It exhausts all three proper faces, verifies the full-block
conditional Bayes law at every coordinate, checks phase translation and
decoding, constructs finite shadows of the two escaping track
permutations, tests the controlled flip as a measure-preserving
involution, confirms that finite-stage complete automorphism outputs
cannot be product, and checks the fixed/inverse-density reset split.  The
functional-analytic and infinite-process steps are audited below.

---

## 2. Typed core and same-carrier completion

Let `S` be an iid fair-sign process, let `R` be an iid Haar process in
`G=Z/3Z`, and let `C_0` be Haar and independent.  The recursion

```text
C_(t+1)=C_t+R_t
```

defines a two-sided path.  On every finite interval the map

```text
(C_a,R_a,...,R_(b-1)) <-> (C_a,C_(a+1),...,C_b)
```

is a Haar-measure-preserving bijection.  Hence `C` is itself iid Haar and
`R_t=C_(t+1)-C_t`.  In particular, conditional on the complete increment
path `R`, the remaining global phase `C_0` is Haar.

With `f(0)=f(1)=1`, `f(2)=-1`, and an independent iid fair pad `A`, put

```text
Y_(1,t)=A_t,
Y_(2,t)=S_t f(C_t)A_t.
```

The three process-level face assertions are exact.

* `Y_1` is independent of `(S,R)`.
* Conditional on `(S,R,C)`, coordinatewise multiplication of the iid pad
  `A` by the fixed sign path `S f(C)` leaves the complete law of `Y_2`
  iid fair.  Thus `Y_2` is independent of the complete root, not only at
  time zero.
* `B=S f(C)` is iid fair and independent of `A`: conditional on `C`, the
  iid fair process `S` is multiplied by a fixed path.  The invertible
  change `(A,B)->(A,AB)=(Y_1,Y_2)` therefore makes the two complete remote
  processes independent.

For the same-carrier typing, take `X` to have countably many independent
sign tracks and countably many independent `G`-tracks.  Put `(S,R)` in
fixed root slots and fill every unused slot in each role with mutually
independent tracks of the appropriate type.  All three roles then have
the same law `mu`, and the preceding process-product statements survive
completion.  There is no alphabet or carrier mismatch.

This completion has infinite entropy: the entropy of its first `N`
independent fair-sign tracks alone is `N log 2`.  The supremum over `N` is
infinite.  This is a scope fact, not a defect in the asserted soft-data
countermodel, and it is now explicit in R-926.

---

## 3. The strict packet and complete-process `K^*K`

For

```text
v=Y_(1,0)Y_(2,0)=S_0 f(C_0),
rho=E f(C_0)=1/3,
```

conditioning on the root gives

```text
Kv=E[v|X]=rho S_0,
theta=||Kv||_2^2=rho^2=1/9.
```

The adjoint computation needs the complete remote sigma-field.  The pair
`(Y_1,Y_2)` is equivalent to `(A,v)` because
`v_t=Y_(1,t)Y_(2,t)`.  Independent fillers add no information.  Since
`(S_t,C_t)` is iid across `t`, `(S_0,v_0)` is independent of every
`v_t`, `t!=0`; `A` is independent of `(S,v)`.  Consequently

```text
E[S_0 | complete Y_1,Y_2]=E[S_0|v_0].
```

Given `v_0=b`, the event `S_0=b` has probability `2/3` and
`S_0=-b` has probability `1/3`.  Therefore

```text
K^*S_0=(1/3)v,
K^*K v=(1/9)v.
```

Thus the strict contraction is genuinely on the active packet direction.
It does not control invariant nonlinear readers in the two-fibre relative
square, so the conclusion drawn from it in R-926 is correctly negative.

---

## 4. Mixing, ergodicity, extremality, and components

The complete one-copy joining is a shift-equivariant factor of the
product Bernoulli process consisting of independent `S,C,A` and filler
tracks; the root increment track is read as `R_t=C_(t+1)-C_t`.  A factor
of a mixing system is mixing.  Hence this joining is ergodic and is an
extreme invariant probability, in particular an extreme self-joining.
There is no nonergodic one-copy component to discard.

The general component remark also has the correct scope.  If a joining
with proper faces `mu^I` is decomposed into diagonal ergodic components,
the projection of each component to face `I` is invariant and has
barycenter `mu^I`.  Since the relevant product action is mixing and hence
ergodic, `mu^I` is extreme among invariant probabilities.  Thus every
proper face remains product on almost every component.  A fixed nonzero
scalar top witness survives on some component because its component
integrals average to a nonzero number.

This last observation does not say that the same strict value of `theta`
survives component selection, nor does it imply relative weak mixing.
R-926 makes neither inference.  Its explicit joining is already mixing,
so its phase obstruction bypasses the issue entirely.

---

## 5. Measurability and invariance of the relative phase

Disintegrating over the complete root leaves one independent Haar choice
of `C_0` and one independent pad process `A` in each fibre.  From a remote
pair and the root one obtains the complete word

```text
f(C_t)=S_tY_(1,t)Y_(2,t).
```

The root increments turn each of the three candidates for `C_0` into a
candidate path.  Two candidates differ by a fixed nonzero
`delta in Z/3Z`.  The iid increment path visits every state infinitely
often, while `f` has no nonzero translation symmetry.  Hence the two
candidate `f`-words differ almost surely.  Exactly one initial phase is
compatible with the observed complete word, proving measurable recovery
of `C_0`.

In two conditionally independent fibres over the same root, define

```text
Delta=C_0^(1)-C_0^(2).
```

Each phase is measurable by the preceding decoder.  They are conditionally
independent Haar variables, so `Delta` is Haar and nonconstant.  After one
diagonal time shift both phases add the same root increment `R_0`, and
their difference is unchanged.  Therefore the relative square is not
ergodic and the extension is not relatively weakly mixing, even though
the one-copy joining is mixing.

---

## 6. Reversible graph approximants and rare-reset convergence

At stage `m`, fresh source tracks generate an iid marker process of
density `epsilon_m=2^(-m)`, an iid Haar reset track `Q_m`, and the fair pad
track `A_m`.  The last-marker construction

```text
C_(m,t)=Q_(m,tau_m(t))
        +sum_(u=tau_m(t))^(t-1) R_u
```

is measurable, stationary, and shift equivariant.  The last marker is
finite almost surely.  Except when a marker occurs at `t+1`, it obeys

```text
C_(m,t+1)=C_(m,t)+R_t.
```

The repaired automorphism completion is sound.  Let `D_m` leave all
source tracks except `A_m` fixed and set

```text
(D_m A_m)_t=S_t f(C_(m,t))A_(m,t).
```

The multiplier is measurable from tracks left unchanged by `D_m`, so
`D_m` is an involution.  Conditional on those controls it is translation
of the Haar sign path `A_m`; it therefore preserves measure.  Its defining
reader is shift equivariant, so it commutes with `T`.

For each stage, type-preserving permutations can send `A_m` to the
distinguished sign slot in both outputs, send every other first-`m`
visible output slot to mutually disjoint fresh source tracks, and then be
completed to bijections of the remaining countable track sets.  With

```text
F_(1,m)=P_(1,m),
F_(2,m)=P_(2,m) o D_m,
```

both graph maps are measure-preserving automorphisms in the centralizer of
`T`.  The distinguished outputs are exactly `A_m` and
`S f(C_m)A_m`.  Controls and all unused source information are not
discarded; the permutations send them to output indices tending to
infinity.

This last point also resolves the finite-stage independence issue.  Two
nontrivial complete outputs of invertible maps of one source cannot be
independent: the first output already generates the whole source
sigma-field.  R-926 now claims only what is true and sufficient.  For
every fixed finite output catalogue, all noncore preimages are eventually
fresh and disjoint, so its joint law has the independent filler law.

On a time interval with `L` transitions, the probability of a reset
defect is at most `L epsilon_m`.  On its complement, the phase at the left
endpoint is Haar and independent of the fixed root cylinder, and the
target cocycle recursion is exact.  Coupling gives fixed-cylinder
convergence.  In contrast,

```text
P[a reset in 2^m transitions]
 =1-(1-2^(-m))^(2^m) ->1-e^(-1)>0.
```

Thus the construction proves precisely a fixed-window/moving-window
quantifier separation; it does not furnish uniformity at the moving
cycle scale.

Finally, the maps are not powers.  If `F_(1,m)=T^n`, the distinguished
output sign would be `S_(t+n)`, but it is the independent track `A_(m,t)`.
Equality has probability one half at a single coordinate, not one.
The controlled `A_m` output of `F_(2,m)` is likewise a fair pad relative
to every fixed time translate of the distinguished `S` track.  Hence
neither automorphism equals any `T^n`.  The missing structure is literal
power/additive endpoint geometry, not merely invertibility.

---

## 7. Exact scope left open

R-926 now rules out the implication

```text
commuting automorphism-graph limit
+ mixing/extreme limit
+ all proper faces product
+ strict active K^*K response
    => relative weak mixing.
```

It does not rule out either stronger implication obtained by adding

```text
the zero-entropy carrier of the active reduction,
literal pairwise-separated powers of one fixed T.
```

Even proving relative weak mixing for the literal power cluster would
only remove the invariant `Delta` firewall.  R-920's separate
moving-spatialization problem would remain: fixed-cylinder convergence or
qualitative relative weak mixing supplies no uniform control for readers
whose time offsets are chosen after the graph rows and move with them.

Accordingly, no strict gate `G_2`, triple-mixing theorem, general
multiple-mixing theorem, or same-one-`T` power-graph counterexample is
proved by R-926.

---

## 8. Audit ledger

```text
typed same-carrier completion                                  PASS
all three proper process faces product                         PASS
theta=1/9                                                      PASS
complete-process K^*K v=(1/9)v                                PASS
one-copy joining mixing / ergodic / extreme                    PASS
Delta measurable, Haar, nonconstant, invariant                 PASS
relative square nonergodic                                     PASS
ergodic-component scope                                        PASS
rare-reset fixed-cylinder convergence                          PASS
inverse-density moving reset survives                          PASS
commuting graph maps upgraded to automorphisms                  PASS
finite-stage full-output product after upgrade                 NOT CLAIMED
automorphism maps are powers of T                              FALSE
explicit carrier has h_mu(T)=infinity                          PASS
zero-entropy realization                                      OPEN
literal-power relative-phase exclusion                        OPEN
moving-cycle spatialization                                   OPEN
G_2 / triple mixing                                            OPEN
```
