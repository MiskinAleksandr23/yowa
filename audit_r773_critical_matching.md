# Independent hostile audit of R-773

## 0. Verdict

**PASS WITH BINDING TYPING QUALIFICATIONS AND TWO NOTATIONAL REPAIRS.**

The main new estimate in
`r773_critical_matching_collective_mark_attack.md` is correct.  On one
oriented exact-gap slice of a critical matching, the combination

```text
R-730 signed-gap multiplicity
+ one original fixed centered JOINT mark
+ exact source/arm Koopman intertwining
+ a uniform L4 bound for the fixed protected payload
```

makes the normalized **marked** contribution tend to zero uniformly over
all gap fibers containing at least `delta N` edges.  The proof correctly
moves the collective word average onto the fixed mark before estimating the
moving gap feature.  It therefore permits both the gap and the conditional
feature to vary with depth.

The subsequent thin-fiber Cauchy estimate is also exact.  A depth-uniform
square-sum bound for the normalized adaptive gap responses would finish the
matching after first taking depth to infinity and then `delta` to zero.
R-730 and R-742 do not provide that square-sum bound, and the primary does
not claim that they do.

The result must not be enlarged beyond this scope.  In particular it does
**not** eliminate

```text
an unmarked positive diagonal trace;
a cross response which has not been polarized on the same source into
  the displayed square;
a depth-dependent R-749 quantizer/atom indicator used as the mark;
a branch-dependent edge feature which is not a common translate of one
  gap feature;
or an arbitrary source action merely because the physical marginal mixes.
```

Two repairs were identified during the audit and have now been applied to
the primary.

1. In Proposition 3.2 the exact-gap set must mean the current matching
   slice

   ```text
   E_(d,g)=S_d intersect {(u,v):s_u<s_v, s_v-s_u=g},
   ```

   with one fixed orientation.  The pre-audit draft omitted `S_d` from the
   displayed definition even though the later argument used this intended
   meaning; the frozen candidate now contains the intersection explicitly.
2. The completed directing source need not be projectively identical as
   depth changes.  The safe triangular notation is
   `(C_d,V_d,m_d,K_d)`, together with the uniform inherited-mark identity

   ```text
   <V_d^k m_d,m_d>=<U^k m,m>                       (0.1)
   ```

   (up to the harmless convention for the sign of `k`).  One common
   physical `m` gives one Rajchman envelope even if the source spaces vary.
   No common ambient source is needed by the proof.

These were scope/notation repairs, not failures of the inequality.  Subject
to their binding interpretation, the correct frontier is exactly the primary's
`G_critical-thin-gap-JOINT`.  No proof of universal multiple mixing and no
counterexample is obtained.

---

## 1. Frozen bundle checked

At the time of this audit the primary bundle is

```text
aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9
  r773_critical_matching_collective_mark_attack.md

9d2398e1ad239c26a45fcec7306eb2a3546420c80b219a1d9a86c69f0207e552
  verify_r773_critical_matching_collective_mark_attack.py
```

The primary checker and manifest both pass.  The independent checker
accompanying this audit rechecks the address count, orientation, exact
adjunction identity, heavy-fiber count, and thin-fiber Cauchy estimate.  A
finite checker naturally cannot certify the graph-origin premise or the
mixing limit; those are audited below at the level of exact hypotheses.

---

## 2. Critical matching and normalization

For the radix model

```text
s_u=sum_(j<d)u_j B^j,             B>2r,
```

balanced digit differences are unique.  Consequently every signed gap has
multiplicity at most `r^d=N`.  Pairing the newest digits as

```text
(0,1),(2,3),...,(2 floor(r/2)-2,2 floor(r/2)-1)
```

for each lower word gives a disjoint matching of size

```text
J=floor(r/2)r^(d-1)=c_r N.                         (2.1)
```

Orient every edge from the even newest digit to the adjacent odd digit.
All oriented gaps are then exactly `+B^(d-1)`.  Reversing every edge would
instead give `-B^(d-1)` and the same proof with the reverse template.  One
may not mix the two conventions inside the definition of `h_g`.

With `M=binom(N,2)`,

```text
J/sqrt(M) -> sqrt(2)c_r>0.                          (2.2)
```

Thus R-730 is saturated at precisely the protected trace scale.  The same
gap contributes only

```text
J^2/N^3=O(1/N)                                     (2.3)
```

to normalized additive energy.  Equations (2.2)--(2.3) verify the
primary's normalization firewall: an `ell2` gap-energy estimate does not
by itself control a positive diagonal trace normalized by `sqrt(M)`.

This example supplies no marked nonproduct entrance.  It may be used to
disprove a counting-only implication, but never as a counterexample to
multiple mixing.

---

## 3. Exact JOINT typing of the co-orbit identity

Let `K_d` be the conditional-source operator on one completed protected
row.  Write `U` for the physical one-arm diagonal Koopman action and `V_d`
for the source action.  R-759's source covariance gives

```text
K_d U^n=V_d^n K_d.                                  (3.1)
```

For a fixed oriented edge payload, exact physical translation gives

```text
F_(d,u,v)=U^(s_u)F_(d,g),       g=s_v-s_u.          (3.2)
```

Only after (3.2) has been checked on the same physical row may (3.1) be
used to conclude

```text
h_(d,u,v):=K_dF_(d,u,v)
 =V_d^(s_u)h_(d,g),
h_(d,g):=K_dF_(d,g).                                (3.3)
```

This verifies the orientation and the exponent in the primary: the common
translation is the starting time `s_u`; the relative query contains the
signed gap `g`.

Equation (3.3) is stable under a fixed finite polarization catalogue: each
orientation/payload term is treated as a separate bounded template and the
final estimates are summed.  It is not stable under inserting an arbitrary
edge-dependent projection, completed-flat label, or decoder into
`F_(d,u,v)`.  Such an insertion can make the relative feature depend on
`u` as well as `g`, destroying (3.2).  This is why R-749's moving atom marks
cannot silently be substituted for the JOINT mark in Proposition 3.2.

The scalar must also be the literal same-source square

```text
Re <m_d,|h_(d,u,v)|^2>.                             (3.4)
```

An unmarked trace `||h_(d,u,v)||_2^2` is not (3.4), and two marginal atom
charts do not establish (3.4) for a physical cross kernel.  The R-762
residual-cancellation firewall remains in force.

### 3.1 The fixed inherited mark

The safe hypothesis is that one bounded centered physical witness `m` is
carried unchanged through the JOINT chronology and becomes the
source-measurable `m_d` on every selected completed row.  Diagonal
stationarity then gives (0.1).  Since the original transformation is
twofold mixing and `int m=0`,

```text
omega_m(H):=sup_(|k|>H)|<U^k m,m>| ->0.            (3.5)
```

Hence every triangular source copy has the same Rajchman envelope.  This
does not assert that the full directing-source action is mixing; only the
orbit of this inherited mark is being used.

A mark rebuilt from the current matching, a majority reader, or a
completed-depth atom indicator need not satisfy (0.1).  The heavy-gap
conclusion is not licensed for such marks without a separate uniform
correlation theorem.

### 3.2 Uniform `L4`

The primary correctly states the uniform condition

```text
sup_(d,g)||h_(d,g)||_4^2<=C_4.                     (3.6)
```

For the declared fixed bounded finite-projective payload it is available:
conditional expectation is an `L4` contraction, physical translation is
an `L4` isometry, and a fixed finite product/polarization catalogue has a
depth-independent bound.  It is not automatic for a normalized moving
surrogate or for a payload catalogue whose coefficients/degree grow with
depth.  The proof uses (3.6) exactly once, through

```text
|||h_(d,g)|^2||_2=||h_(d,g)||_4^2.                 (3.7)
```

---

## 4. Arbitrary-subset estimate

Let `D_d` be any set of starting addresses with `J_d>=delta N_d`.  Put

```text
B_D=J_d^(-1)sum_(u in D_d)V_d^(s_u).               (4.1)
```

The exact expansion is

```text
||B_D^*m_d||_2^2
 =J_d^(-2)sum_(u,v in D_d)
   <V_d^(s_u-s_v)m_d,m_d>.                          (4.2)
```

The subset is not itself required to have gap multiplicity at most `J_d`.
The R-730 bound for the full word row gives the correct bound `N_d` for
every signed gap in (4.2).  Therefore, for fixed `H`,

```text
||B_D^*m_d||_2^2
 <=(2H+1)N_d J_d^(-2)||m||_2^2+omega_m(H)
 <=(2H+1)(delta^2 N_d)^(-1)||m||_2^2+omega_m(H).    (4.3)
```

The quantifier order is

```text
fix delta>0;
fix H;
let d->infinity;
then let H->infinity.                               (4.4)
```

It follows that the norm tends to zero uniformly over **all** subsets of
density at least `delta`, including moving starting sets selected after the
gap is known.  No replacement of the subset average by the full word
average is made.

---

## 5. Heavy exact-gap fibers

Let `S_d` be the oriented matching under audit and use the repaired
definition

```text
E_(d,g)=S_d intersect {(u,v):s_v-s_u=g},
D_(d,g)={u:(u,v) in E_(d,g)},
j_(d,g)=|E_(d,g)|.                                  (5.1)
```

Because `S_d` is a matching, each starting address appears once.  (For one
fixed nonzero gap, uniqueness of the endpoint would already be enough for
the averaging formula.)  From (3.3), multiplicativity of a Koopman action,
and adjunction,

```text
M_d^(-1/2)sum_((u,v) in E_(d,g))
 Re<m_d,|h_(d,u,v)|^2>

 =[j_(d,g)/sqrt(M_d)]
  Re<B_(D_(d,g))^*m_d,|h_(d,g)|^2>.                (5.2)
```

There is no lost factor of `j`: `B_D` is an average and the prefactor in
(5.2) restores the sum.  Since R-730 gives `j_(d,g)<=N_d` and
`sqrt(M_d) asymp N_d`, (3.7), (4.3), and Cauchy--Schwarz prove uniform
decay over all `j_(d,g)>=delta N_d`.

The total matching has `J_d<=N_d/2`, so it contains at most
`1/(2delta)` heavy fibers.  For fixed `delta` this is a depth-independent
finite number.  Uniform single-fiber decay therefore implies decay of the
sum of all heavy fibers.  It would be invalid to let `delta=delta_d` tend
to zero during this step.

This proves exactly the heavy **marked** statement.  If the scalar lacks
the fixed mark or the exact square identity (3.4), (5.2) is unavailable.

---

## 6. Thin fibers and the remaining estimate

For the remaining fibers put

```text
a_g=<B_(D_g)^*m_d,|h_(d,g)|^2>.
```

The matching partition gives

```text
sum_g j_g=J_d<=N_d/2,
sum_(j_g<delta N_d)j_g^2
 <=(max_(g thin)j_g)sum_g j_g
 <=delta N_dJ_d.                                   (6.1)
```

Consequently, if

```text
sum_(g thin)|a_g|^2<=C_joint                       (6.2)
```

uniformly in depth and `delta`, then

```text
|Q_d^thin|
 <=M_d^(-1/2)(sum_gj_g^2)^(1/2)(sum_g|a_g|^2)^(1/2)
 <=sqrt(delta C_joint)+o(1).                       (6.3)
```

The complete order of limits is

```text
fix delta>0;
let d->infinity, so the heavy part vanishes;
take limsup in (6.3);
then let delta->0.                                  (6.4)
```

Thus (6.2) is a valid sufficient endpoint.  It is not asserted to be
necessary, and R-773 does not prove it.

R-730 bounds how often one gap occurs; it does not couple the tests
`|h_(d,g)|^2` across different gaps.  R-742 controls the forward average of
the specifically matched vector `sqrt(N)A_d^*f` in a bounded-Haar-density
channel.  More precisely, it kills

```text
A_d(sqrt(N)A_d^*f),
```

not the reverse polynomial in isolation and not the diagonal family in
(6.2).  Replacing the adaptive `h_(d,g)` by that one matched spectral
channel is an additional provenance theorem, currently absent.

---

## 7. Moving-resonance lemma

Lemma 2.1 in the primary is correct.  Expanding the collective norm and
using `M_d(g)<=N_d` on at most `K(2H_d+1)` exceptional integers gives

```text
||A_dF_d||_2^2
 <=C^2K(2H_d+1)/N_d+epsilon_d.                     (7.1)
```

The resonance centers may move.  Only their number and the sublinear total
window width matter.

The finite-physical-degree corollary is also correctly conditional.  It
requires fixed bounded orbit functions, uniformly bounded degree and
coefficient `ell1` mass, and mixing of the action on which those functions
live through order `2q`.  Cross-copy near-collisions give only finitely many
moving resonance centers after template thinning.  At a least failed order
it is usable only while `2q` stays below that failed order.

This corollary cannot be applied to a generic directing-source response
square.  The source action need not itself be mixing, and
`|K_dF_(d,g)|^2` need not be a bounded-degree physical orbit monomial.  A
fixed scalar-degree polynomial in a completed flat can still have growing
degree in the individual word coordinates.  The primary records this
firewall correctly.

---

## 8. Stress tests and no-arrow ledger

The Bernoulli edge-character stress is exact: distinct unordered edges are
orthogonal, so a matching of size `J` has critical unmarked trace
`J/sqrt(M)` while its coherent average has squared norm `1/J`.  This proves
that address multiplicity, fixed payload and literal powers of one mixing
transformation do not alone release a positive trace.  Because the
Bernoulli system mixes of all orders, the stress has no positive marked
nonproduct entrance.

The conditional-source stress

```text
h_j=rho_m B_j,
E[m|h_j|^2]=a>0,
<h_j,h_k>=c 1_(j=k)
```

is also exact and has a uniform `L4` bound.  It shows that a fixed
degree-one mark plus a positive conditional square does not imply coherent
release.  Relabelling its vectors by R-730-legal edges does not create the
co-orbit identity (3.3); hence it is not a graph counterexample.

The stationary-majority variant retains response by rebuilding its mark
from the current matching.  It is a direct warning against replacing the
fixed inherited mark by a branch/depth-dependent mark, not an exception to
the heavy-fiber lemma.

The final no-arrow is therefore sound:

```text
R-730 multiplicity + R-742 additive energy
 -/-> the adaptive thin-gap square sum;

R-767 finite-at-each-depth surrogate catalogue
 -/-> one depth-uniform physical degree/source-square representation;

heavy marked gap elimination
 -/-> elimination of an unmarked or moving-mark critical trace.
```

The remaining `G_critical-thin-gap-JOINT` lemma must use the actual
same-compiler graph origin to give either (6.2) or a response-retaining
release.  R-773 localizes this gate but does not close it.

---

## 9. Final audit ledger

```text
radix exact-gap critical matching:                         PASS
orientation and J/sqrt(M) normalization:                  PASS
R-742 versus trace normalization firewall:                PASS
source/arm co-orbit identity:                              PASS
                                      only under (3.1)--(3.3)
fixed inherited centered-mark Rajchman estimate:          PASS
                                      triangularly typed by (0.1)
uniform L4 use:                                            PASS
                                      fixed bounded payload required
arbitrary positive-density starting subset:               PASS
sum of all fixed-delta heavy matching fibers:              PASS
thin-fiber square-sum sufficient estimate:                 PASS
raw R-730/R-742 supplies that square sum:                  NO ARROW
transfer to unmarked trace or branch-dependent mark:       FORBIDDEN
universal multiple-mixing conclusion:                      NOT OBTAINED
```

**Final verdict:** accept R-773 as a conditional heavy-gap elimination and
as a sharp reduction to the many-thin-gap JOINT Bessel/release gate, with
the repaired matching-slice definition and triangular source typing above
treated as binding whenever the result is registered or reused.
