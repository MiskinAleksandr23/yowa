# Independent hostile audit of R-765 previsible cylinder/WAP factorization

## 0. Verdict

**ACCEPT, WITH THE PRODUCT-TAIL AND GRAPH-PROVENANCE FIREWALLS ESSENTIAL.**

The central conditional lemma is correct.  At one frozen depth, uniform
approximation of the whole active two-parameter table by WAP tables implies
that the target table is WAP.  The approximation may use a different
reflexive space, factor bound and cylinder rank at every approximation level,
and all of these may depend arbitrarily on the frozen depth.  No estimate
uniform across depths is needed.

The quantifier firewall is also correct.  Convergence of cylinder
conditional expectations on every fixed vector, or approximation under the
completed grouped law, does not imply uniform approximation on the moving
same-source graph table.  The Bernoulli coordinate calculation gives norm
error one on every fixed window.  The parity joining gives finite-rank
compressions which converge strongly but remain at operator-norm distance at
least one.  These examples invalidate the soft approximation principles to
which they are addressed.

Neither example refutes a graph-origin theorem.  The parity joining is a
positive invariant pure joining, but it is not a separated off-diagonal graph
cluster of its Bernoulli marginal.  The Bernoulli marginal mixes of all
orders, so every such graph cluster is product.  Literal graph origin may
still force a restricted tail identity; that remains open.

The corrected primary now makes two indispensable distinctions.

1. Equation (0.2) now uses a **rectangular product tail**
   `a>=A_L, b>=B_L`, not an arbitrary cofinal subset.  Corrected Proposition
   1.1 patches the finitely many omitted rows and columns by the target table.
   That patch is finite rank, and the resulting WAP table approximates
   globally.  This proves the advertised handoff.

2. Corrected Section 3 separates aligned all-two `P=Q` from transverse
   all-two.  Under the registered terminology, all-two means only that every
   `theta`-fiber has size two: `Q=ker theta` is an arbitrary perfect matching.
   Only the aligned subcase combines to `r` whole-coordinate observables for
   R-046.  A transverse rematching can have `P meet Q=hat 0`, a union of
   alternating cycles, `2r` distinct `(A,theta)` lines and no singleton
   fiber.  The report now records both R-467's complete-class result and the
   still-open marked-response handoff.

This corrected taxonomy preserves the primary's main negative conclusion:
finite pure-tensor syntax still does not prove WAP.  The fixed catalogue has
a non-all-two reverse-HA gate and, unless the response is compiled into
R-467's licensed class sums, a marked all-two-cycle gate.

The independently audited ledger is

```text
WAP tables + uniform error on one rectangular cofinal product tail
 -> WAP of the target table;                                  PROVED

pointwise/strong cylinder approximation
 -> uniform whole-table approximation;                       FALSE

completed-law L2 approximation
 -> uniform approximation on singular physical graph laws;  NO ARROW

positive abstract parity joining + finite-rank martingale
 -> compact full-top operator;                               FALSE

that parity joining
 -> separated graph-origin counterexample;                   FALSE

all-two theta
 -> theta is constant on every A-pair;                        FALSE

aligned all-two P=Q
 -> r whole-coordinate R-046 form;                            PROVED

transverse all-two alternating cycle
 -> R-046 or singleton-leaf reduction;                        NO ARROW

complete unmarked common-payload R-467 conjugacy-class cycle aggregate
 -> symmetric table and same-sequence ordered limits agree;   PROVED

arbitrarily marked/colored transverse all-two response term
 -> licensed complete R-467 class aggregate;                  NO ARROW

literal graph origin
 -> G_PG-cylinder-tail / full fixed-stage WAP;                OPEN.
```

No proof of multiple mixing and no graph counterexample is obtained.

---

## 1. Norm-closed WAP handoff and the exact tail quantifier

Let `H,H_L` be bounded scalar tables on `N times N`, and suppose that each
`H_L` is WAP.  The global norm-closure ingredient underlying corrected
Proposition 1.1 is standard:

```text
sup_(a,b)|H(a,b)-H_L(a,b)| ->0
    implies H is WAP.                                      (1.1)
```

Indeed, take any two sequences for which both iterated limits of `H` exist.
For a fixed `L`, scalar compactness permits passage to subsequences on which
the corresponding iterated limits of `H_L` exist.  Passage to subsequences
does not change the already existing `H` limits.  The two `H_L` limits agree
by WAP and each is within the error in (1.1) of its corresponding `H` limit.
The two target limits therefore differ by at most twice that error.  Letting
`L` tend to infinity proves the double-limit property.

The product-tail version actually proved in corrected Proposition 1.1 is as
follows.  There are finite thresholds `A_L,B_L` and errors
`epsilon_L->0` such that

```text
sup_(a>=A_L,b>=B_L)|H(a,b)-H_L(a,b)|<=epsilon_L.    (1.2)
```

Define a patched table

```text
K_L(a,b)=H_L(a,b),   a>=A_L and b>=B_L,
         H(a,b),     otherwise.                    (1.3)
```

The difference `K_L-H_L` is supported on the union of finitely many rows
and finitely many columns.  A table supported on `A_L` rows has rank at most
`A_L`; after deleting those rows, the remaining finite-column table has rank
at most `B_L`.  Thus `K_L-H_L` is finite rank and WAP.  Hence `K_L` is WAP,
while

```text
sup_(a,b)|H(a,b)-K_L(a,b)|<=epsilon_L.              (1.4)
```

The global norm-closure argument applies.  This also shows why the phrase
"cofinal tail" cannot be left as an arbitrary cofinal subset: the complement
of such a subset need not be a finite union of row and column strips, and
could retain a full two-dimensional order pattern.  Explicitly, for the
half-graph

```text
H(a,b)=1_(a<=b),       S={(a,b):a>b},               (1.5)
```

the set `S` is cofinal in `N times N` and `H=0` on `S`, so the WAP zero table
approximates `H` exactly there.  Yet the two ordered limits of `H` are one
and zero.  A merely cofinal non-product set therefore carries no WAP
handoff.

No common factorization space is needed.  Norm closure gives WAP first; the
usual reflexive-representation theorem then supplies some reflexive
factorization of `H`.  This is qualitative and stagewise, exactly as the
primary claims.

The truncated half-graph in (1.4) of the primary is the correct opposing
stress.  Every finite rectangle is eventually exact and every approximant
has finite rank, but the sup error is one and the limiting table has ordered
limits one and zero.  Pointwise convergence is therefore insufficient.

---

## 2. Completed-law approximation versus graph-table approximation

The primary correctly distinguishes

```text
||m_d-m_(d,L)||_(L2(lambda_d^grp))->0               (2.1)
```

from the estimate needed on the moving physical family
`lambda_(d,a,b)`.  For a uniformly bounded payload,

```text
|int (m_d-m_(d,L))Phi_(d,a,b)d lambda_(d,a,b)|
 <=||Phi_(d,a,b)||_infinity
   ||m_d-m_(d,L)||_(L1(lambda_(d,a,b))).            (2.2)
```

There is no implication from (2.1) to a uniform version of (2.2).  On a
nonatomic source, a finite off-diagonal graph law is singular with respect
to the corresponding product law.  Weak convergence of graph laws controls
each fixed continuity test, not a jointly moving test selected after the
active histories.

Freezing depth does not fix this quantifier.  It makes the word and payload
catalogues finite, but `a,b` still range through an infinite table after the
cylinder space has been chosen.

The Bernoulli calculation is exact.  With

```text
P_L=E(.|sigma(x_k:|k|<=L)),       f=x_0,
```

one has `P_L U^n f=0` for `|n|>L`, and hence

```text
sup_n||(I-P_L)U^n f||_2=1                         (2.3)
```

for every `L`.  For a Walsh character on two distinct coordinates,
conditional expectation is zero as soon as either coordinate is invisible.
A window translated to follow one coordinate still misses the other when
their relative gap escapes.  This is an actual same-source Bernoulli orbit
stress, although Bernoulli itself is not a bad mixing hierarchy.

Granting an exact finite pure-tensor surrogate eliminates moving selection
of the reader.  It does not reduce the number of independently moving
occurrences and does not establish WAP of the resulting fully split forms.
Thus the two missing statements remain logically separate:

```text
uniform transfer of the hard reader to a previsible surrogate;
WAP/reverse-HA control of every term in that surrogate.        (2.4)
```

---

## 3. Parity compression and its mandatory provenance firewall

Let `z_1,...,z_(r-1)` be independent Bernoulli sign sequences and set

```text
z_r(k)=product_(i<r)z_i(k).                         (3.1)
```

Every proper marginal is product: if any coordinate is omitted, one
independent input sign is an exact one-time pad.  On Walsh characters the
conditional full-top operator satisfies

```text
V_par(tensor_(i<r)chi_(A_i))
 =chi_A,       A_1=...=A_(r-1)=A,
 =0,           otherwise.                          (3.2)
```

For singleton sets `A={k}`, both the input tensors `v_k` and their images
form orthonormal families.  Hence the top operator has an isometric infinite
corner and is not compact.

Let `P_L` be coordinate-window expectation in every marginal and
`Pi_L=tensor_(i<r)P_L`.  The compression

```text
C_L=P_L V_par Pi_L                                 (3.3)
```

has finite rank.  If `|k|>L`, then `Pi_L v_k=0`, while
`||V_par v_k||_2=1`, so

```text
||V_par-C_L||>=1.                                  (3.4)
```

Nevertheless `C_L->V_par` strongly: `P_L` and `Pi_L` converge strongly to
the identity and all operators are contractions.  This is precisely the
distinction the primary needs.

The scope is also stated correctly.  The parity joining is invariant under
one Bernoulli shift and is a positive probability joining, but it is not a
cluster of separated graph joinings of that shift.  Because Bernoulli is
mixing of all orders, every such separated graph row converges to product.
Moreover its moving matrix is `delta_(mn)`, which is WAP.  Equations
(3.2)--(3.4) disprove abstract compactness, not graph-origin reverse-HA.

---

## 4. The transverse all-two correction

Let

```text
O=[r] times {0,1},
P={{(i,0),(i,1)}:i<r}.                              (4.1)
```

The aligned all-two map is `theta(i,epsilon)=i`.  Then `Q=ker theta=P`,
the two factors in each `P`-pair share the crossed translation, and they
combine into one fixed observable.  This is the licensed R-046 case.

Now define the cyclic all-two rematching modulo `r` by

```text
theta(i,1)=i,
theta(i,0)=i-1.                                     (4.2)
```

Every `theta`-fiber is

```text
{(i,1),(i+1,0)},                                    (4.3)
```

so all fibers have size two.  Nevertheless the two occurrences in every
`P`-pair have different `theta` values.  All `2r` coefficient pairs
`(A(x),theta(x))` are distinct, `P meet Q=hat 0`, and the incidence graph is
an alternating cycle.  There is no singleton `Q`-fiber.

Consequently this term is neither an `r`-observable whole-coordinate form
nor a surjective non-all-two singleton-leaf form.  The corrected primary's broad
`G_PG-cylinder-tail` target includes it because that target says "every
fully split form."  Any narrower closure argument must add one of:

```text
a graph-origin reverse-HA lemma for transverse all-two cycles;
a genuine whole-table WAP/HS factorization for those cycles; or
a cited physical identity showing they do not occur in this catalogue.  (4.4)
```

This must not be read as denying R-467.  R-467 sums a **complete unmarked
conjugacy class** of all-two cycle patterns carrying one common payload.  Its
finite-stage class kernel is symmetric under exchange of the two scale variables.  For the same
selected ultrafilter, or the same two cofinal copies of the marked sequence,
the two Fubini-ordered limits of that class aggregate agree.  That is an
exact origin-specific cycle interchange for the licensed aggregate.  It is
not being promoted here to the full arbitrary-subsequence WAP property.

The missing handoff is from the actual frozen response to that aggregate.
An individual labeled cycle is transposed to another labeled cycle, and a
retained atom, color, payload coefficient or response weight need not be
constant on the whole conjugacy class.  The primary does not prove that its
marked/weighted all-two terms assemble into R-467's complete class sums.
Thus the corrected alternatives are:

```text
prove class-invariance of the actual response weights and use R-467;
extend R-467 to the required marked/colored class module;
or prove a direct whole-table WAP/graph-tail statement for the residual. (4.5)
```

R-499's aggregate all-two Hilbert--Schmidt budget is also exact in its own
scope: it controls the physical signed aggregate over all all-two histories
as depth tends to infinity.  It is not a termwise statement and is not the
fixed-depth two-scale WAP assertion for an arbitrary marked term.  Therefore
it is not automatically a separated factorization of the active table.

---

## 5. A viable continuous-soft-feature route, and what it would not solve

There is one precise route by which continuous features could produce the
uniform **transfer** required by Proposition 1.1.  It needs new graph-origin
input, not just ordinary martingale convergence.

Suppose a hard retained mark has the form

```text
m_d=1_(S_d in B_d),                                 (5.1)
```

where `S_d` takes values in a fixed compact finite-coordinate range and
`partial B_d` is the finite quantizer boundary.  Prove the graph-uniform
boundary-layer estimate

```text
omega_d(delta)
 =sup_(a>=A_delta,b>=B_delta)
   lambda_(d,a,b){dist(S_d,partial B_d)<delta}
 ->0                                                (5.2)
```

as `delta->0`.  Choose a continuous cutoff `psi_delta` which equals the
hard mark off that boundary layer and lies in `[0,1]`.  For payloads bounded
by `M_d`, (5.2) gives

```text
sup_tail |int (m_d-psi_delta(S_d))Phi_(d,a,b)
                 d lambda_(d,a,b)|
 <=M_d omega_d(delta).                              (5.3)
```

Because `psi_delta(S_d)` is continuous on a fixed compact
finite-coordinate range, Stone--Weierstrass can approximate it uniformly by
a finite sum of pure tensors, chosen before `a,b` move.  A uniform error
`eta` adds at most `M_d eta` to (5.3), independently of singular graph
pullback.  This would produce a genuinely previsible whole-tail surrogate.

There are two remaining requirements.

1. The anti-concentration in (5.2) must be uniform over the rectangular
   physical graph tail.  Completed-law continuity of the quantizer atoms
   does not imply it.
2. Every pure-tensor table in the soft expansion must itself be WAP, either
   by an aligned/proper-face theorem, by a direct separated reflexive
   factorization, or by a reverse-HA theorem covering both non-all-two and
   transverse all-two fully split forms.  Continuity does not provide this.

If the finite feature range is discrete and the atoms are clopen, the first
step may even be exact.  The second occurrence-arity/WAP gate still remains.
Conversely, a discontinuous hard indicator cannot be uniformly approximated
by continuous functions on a compact range whose boundary is actually
attained; graph-uniform boundary avoidance such as (5.2), or a weaker
response-weighted analogue, is indispensable.

Thus continuous soft features offer a legitimate route to the
singular-pullback transfer half of `G_previsible-WAP(d)`.  They do not, by
themselves, prove the whole-table WAP half.

---

## 6. Final scope

The corrected primary and its checker pass their declared computations.  The
Bernoulli and parity stresses are exact, the qualitative per-depth WAP
closure is sound, and the graph-origin firewall is respected.  The two
corrections are now explicit invariants:

```text
"cofinal tail" = rectangular product tail (or a proved equivalent);
"all-two" does not mean P=Q.                         (6.1)
```

With those corrections and the R-467 scope frozen, the report correctly
isolates an open origin-sensitive problem rather than completing it.  This
audit issues an ACCEPT verdict for the corrected report.  The full universal
multiple-mixing implication remains unresolved.
