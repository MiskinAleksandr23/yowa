# Independent R-757 hostile audit: collision retention

## 0. Verdict

**ACCEPT after one algebraic correction and one material origin firewall.**
The corrected conditional theorem is valid.  On the orthonormal protected
address flat, projection away from internally colliding arm labels has
squared norm exactly the bad-label fraction `delta_(N,t)=O_t(N^(-1))`.
A contraction and a bounded same-compiler reader therefore lose only
`O_t(N^(-1/2))` response.  Once the response is nonzero, its positive square
can be compared with the R-519 complete-injective endpoint without another
square-root loss.

The original draft squared `rho-sqrt(B delta)` even when that number could
be negative and wrote a quotient when its trace denominator could vanish.
The corrected report uses

```text
rho_A=[rho-sqrt(B delta)]_+
```

and asserts the quotient only for `A_A>0`; its denominator-free square is
valid unconditionally.  In the only asymptotic regime used later,
`delta<=rho^2/(4B)`, the retained response is at least `rho/2`, so
`A_A>0` automatically.

The physical handoff is also now explicitly conditional.  R-478 and
R-506/R-516 apply only when

```text
G(bold e,bold f)=<K v_(bold e),K v_(bold f)>
```

is the actual R-519 protected coefficient field of the same literal
hierarchy and the role pair payloads are fixed bounded payloads or belong
to one uniformly bounded finite cell-projective R-733 class.  They do not
apply to an arbitrary abstract PSD Gram, to arbitrary moving `L2` payloads,
or to `K` and the reader merely because those objects exist.  The reader is
used before collision deletion and then disappears; no commutation of the
mark with the collision mask is assumed.

Audited corrected snapshots:

```text
7536ee25f24e0ebde5070414ca497577c151ac9b266e6961cce7c9ce073cd8db  r757_collision_retention.md
e6deba603e9b5a0123ee6d00b005c2981066ac0dc02608918c055324451f1681  verify_r757_collision_retention.py
```

This audit certifies only the stated conditional collision-retention
handoff.  It does not produce the inherited reader or physical Gram from
DER and proves no theorem or counterexample for Rokhlin multiple mixing.

---

## 1. Arity, catalogues, and exact counts

The physical marked row has even arity

```text
R=2t>=6.
```

At depth `d`, put `N=R^d`, `E=binom(W,2)`, `M=binom(N,2)`.  One complete
arm has `t` labelled unordered role edges.  Thus its full catalogue is
`F=E^t`, while

```text
A={bold e: the t edges have 2t distinct source endpoints}.
```

Choosing an ordered list of `2t` distinct endpoints and forgetting the
orientation within each labelled edge gives exactly

```text
|A|=(N)_(2t)/2^t.
```

For a fixed pair of edge roles, after the first edge is chosen there are

```text
M-binom(N-2,2)=2N-3
```

choices for the second edge which meet it, including equality of the two
edges.  The role-pair union bound therefore gives

```text
|F|-|A| <=binom(t,2)(2N-3)M^(t-1),

delta=(|F|-|A|)/M^t
     =1-(N)_(2t)/[N(N-1)]^t
     <=binom(t,2)(2N-3)/M.
```

All factors and orientations are exact.  Since `t` is fixed,
`delta=O_t(N^(-1))`.

There are two masks, and the report does not conflate them.  The internal
mask projects each arm from `F` to `A`.  A Gram entry contains a left and a
right arm, hence `R=2t` role edges and `2R=4t` endpoint occurrences.  The
CI mask keeps exactly the entries whose two internally injective endpoint
sets are disjoint.  For `N>=4t`, its exact entry count is

```text
|CI|=(N)_(4t)/2^(2t),
```

but this count supplies no operator estimate: the cross-arm mask has zero
diagonal and is not positive.  Cross-arm removal correctly uses the
physical R-478 theorem rather than a second orthogonal projection.

---

## 2. Flat projection, contraction, and reader loss

Let `v_(bold e)`, `bold e in F`, be orthonormal and

```text
u=M^(-t/2)sum_F v_(bold e),
u_A=M^(-t/2)sum_A v_(bold e).
```

The exact unit-address normalization gives

```text
||u-u_A||^2=(|F|-|A|)/M^t=delta.
```

For a contraction `K`, `||y||^2<=B`, and
`|<y,Ku>|>=rho`, Cauchy--Schwarz and the reverse triangle inequality give

```text
|<y,Ku_A>|>=rho-sqrt(B delta),

||Ku_A||^2>=rho_A^2/B,
rho_A=[rho-sqrt(B delta)]_+.
```

The positive part is essential.  For example, let a four-label flat have
one bad label, let `K` project to that label, and take its unit vector as
reader.  The actual full response is `1/2`; the premise is also true with
the weaker declared constant `rho=1/4`, while the retained response is
zero.  Squaring `rho-1/2=-1/4` would give a false positive lower bound.

Writing `h_(bold e)=K v_(bold e)` gives the exact denominator-free identity

```text
M^(-t)||sum_A h_(bold e)||^2=||Ku_A||^2.
```

Also `A_A=sum_A||h_(bold e)||^2<=A_0`.  If `A_A>0` and
`A_0<=C M^(t/2)`, then

```text
 ||sum_A h_(bold e)||^2
------------------------- >=rho_A^2/(BC).
     M^(t/2) A_A
```

The numerator has the factor `M^t`, while the denominator is at most
`C M^t`; no power of `M` is missing.  When
`delta<=rho^2/(4B)`, `rho_A>=rho/2`, so both the denominator-free square
and the displayed quotient have the claimed positive constants.

---

## 3. Physical normalization and arity scope

R-519 writes, for one fixed payload of variance `sigma^2`,

```text
x_A=(2sigma^2/N)^t sum_A v_(bold e)=c_N^t u_A,
c_N=(2sigma^2/N)sqrt(M)
   =sqrt(2)sigma^2 sqrt(1-1/N).
```

Consequently

```text
<x_A,P_d^arm x_A>=c_N^(2t)||Ku_A||^2
```

when `K^*K=P_d^arm`.  For a fixed nonzero payload (unit normalized if
desired), `c_N` stays above and below positive constants.  The stripped
critical normalization is exactly

```text
M^(-t)=M^(-R/2),
```

because R-478 sees all `R=2t` physical role edges.  Its CI endpoint has
`2R=4t` distinct source addresses.  This is consistent with R-519 and
R-516; no asymptotic substitution `M=N^2/2` is used as an identity.

The fixed-payload conversion and the moving-payload theorem are separate
scope statements.  If payloads move with completed depth, R-733 licenses
only uniformly bounded finite cell-projective expansions.  It explicitly
excludes growing rank, unbounded projective mass, arbitrary entangled `L2`
vectors, and dependence on the row parameter whose limit is active.

---

## 4. Why R-478 and R-516 apply conditionally

After the reader lower bound has produced `U_A=||Ku_A||^2`, the origin
premise identifies

```text
G(bold e,bold f)=<v_(bold e),P_d^arm v_(bold f)>
```

with an entry of the actual physical order-`R` coefficient tensor.  The
difference `U_A-D_CI` consists of entries whose arms are internally
injective but share at least one source address.  Internal injectivity and
cross-arm collision depend only on the labelled source-incidence pattern.
Thus the difference is a finite union, depending only on fixed `R`, of
complete incidence-pattern catalogues with `v<2R`.  R-478 proves decay for
each such pattern at normalization `M^(-R/2)`, so their finite sum is
`o(1)`.

This is not a termwise estimate and is not valid for an arbitrary subset
of one incidence pattern.  It is also not an entrywise collision mask
applied to an abstract square root `K`.  Only `G`, already identified as
the physical coefficient field, enters R-478.

The surviving `D_CI` is precisely the complete-injective `2R`-occurrence
aggregate treated by R-506/R-516 at physical arity `R>=6`.  R-733 makes
both this endpoint decay and the R-478 collision decay uniform in its
registered moving finite-projective class.  Therefore

```text
U_A-D_CI=o(1),        D_CI=o(1)
```

is certified under the origin premise.  The reader `y` and inherited mark
do not occur in either formula.  Cauchy--Schwarz used the reader first to
lower-bound `U_A`; it does not prove or require that collision deletion
commutes with the mark.

Without the physical identification, neither result applies.  A PSD matrix
with the same trace is not a chronological R-519 coefficient, and the
existence of some factorization `G=K^*K` does not manufacture bounded
cell-projective provenance.

---

## 5. Source-address collisions versus equal gaps

R-730 makes the word times distinct, so equality of source words implies
equality of their physical times.  It also bounds each exact signed-gap
fibre.  R-742 supplies the stronger additive-energy estimate.  These facts
show that deleting arm tuples with two equal positive gaps has vanishing
flat cost.

That optional deletion is not part of the CI theorem.  Two disjoint source
edges can have the same exact gap (for example `{0,1}` and `{10,11}`), and
such an entry is legal for R-478/R-516.  Conversely the R-742 energy cannot
control an arbitrary post-`K` matrix mask.  The corrected report preserves
both distinctions.

---

## 6. Sharp stresses

The `sqrt(delta)` reader loss is optimal under only orthonormality,
contraction, and an `L2` reader budget.  With `K=I` and the unit flat on the
bad labels as reader,

```text
<y_bad,u>=sqrt(delta),       <y_bad,u_A>=0.
```

Its response tends to zero, so it does not violate the fixed-`rho` premise
and is not an inherited graph mark.

The trace hypothesis cannot replace contraction.  Put

```text
b=|F|-|A|,
h_(bold e)=M^(t/2)/b  on F\A,
h_(bold e)=0          on A.
```

Then the full normalized response is one and

```text
A_0=M^t/b=1/delta=O_t(N)<<M^(t/2)
```

for physical `t>=3`, but internal deletion removes everything.  The
synthesis map has squared norm `A_0>1`; hence it is not a contraction or an
R-519 Markov compiler.  This is a sharp implication stress, not a one-`T`
joining and not a counterexample.

---

## 7. Audited implication ledger

```text
protected address isometry + contraction + bounded reader response
 -> internal arm collision retention;                       PROVED

trace upper scale
 -> retained R-756-form quotient, when nonzero;              PROVED

actual same-hierarchy R-519 Gram
+ fixed/R-733 finite-projective payload provenance
 -> R-478 cross-arm collision removal;                       PROVED

same physical CI aggregate and payload scope
 -> R-506/R-516/R-733 decay;                                 PROVED

original DER mark
 -> all protected reader and physical provenance premises;   OPEN
```

The accompanying independent checker rederives the finite counts,
internal and cross-arm catalogue typing, Hilbert inequalities, exact
physical conversion, source-versus-gap distinction, positive-part
counterexample, and noncontractive trace stress.  It also freezes the
dependency snapshots and enforces the origin firewalls textually.
