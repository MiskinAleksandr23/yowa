# Independent R-756 audit: Markov pair coherence

## 0. Verdict

**ACCEPT after two typing corrections and two scope guards.**  The corrected
snapshot proves the exact collision-permitting R-754 endpoint telescope

```text
Q_disc/Q_pair=||H||^2/[M^(t/2) A_0],
```

and the stated cumulative reader lower bound.  A nonzero inherited response
automatically keeps every intermediate raw sum positive, so in that regime
the endpoint ratio is exactly the product of the `kappa_j/sqrt(M)` factors.
The original draft had omitted the zero-denominator qualification: when an
intermediate raw sum vanishes, all later raw sums vanish but subsequent
individual `kappa` quotients can be `0/0`.  The denominator-free endpoint
identity remains valid.

The multiplicative-domain obstruction is valid after explicitly requiring
the sign labels within each role to be pairwise orthogonal.  This condition
is necessary for the product left after role cancellations to be centered,
which licenses proper-face deletion.  The original phrase “bounded sign
systems” alone did not imply that fact.

The invariant relative-factor construction is an exact Markov implication
stress.  Its operators are positive, unital, state preserving, stationary,
and satisfy both the conditional-square and factor-module identities.  At
the scale `a=M^(-t/2)` it has normalized pair trace one, every `kappa_j=1`,
and endpoint loss `M^(-t/2)`.  Its fixed factor mark has exactly zero response
to the normalized protected flat.

The two decisive firewalls are present.  First, the finite telescope is the
full Cartesian, collision-permitting ledger; physical internally-disjoint
mask retention remains separate.  Second, vanishing scalar proper-face
expectations are weaker than a full proper-product joining.  The relative
factor joining has a diagonal component and fails the latter condition.  It
is not a completed off-diagonal one-`T` graph compiler and cannot be a
counterexample to multiple mixing.

`G_inherited-reader` is correctly stated only as a convenient sufficient
origin-sensitive handoff.  It is not claimed necessary for arbitrary Gram
coherence: without provenance restrictions, choosing `y=H` makes the reader
bound tautologically equivalent to the endpoint ratio.  R-756 does not close
or reopen `G_PSD-identification` or `G_diagonal-spread`.

Audited snapshots:

```text
4ee9de0fc3bc371ee13c6b9b4012ec8102c9e37027eb566e68457995be68d1db  r756_markov_pair_coherence.md
92f3ac87a7b3589be7dd71f5f75328533eff4f5872b70749528c62255e5c6e38  verify_r756_markov_pair_coherence.py
```

No proof or counterexample for the Rokhlin multiple-mixing problem follows.

---

## 1. Global telescope and reader scale

Let

```text
R_j=sum_tail ||sum_prefix h_(prefix,tail)||^2.
```

Then `R_0=A_0` and `R_t=||H||^2`.  At one release, vector
Cauchy--Schwarz gives

```text
0<=R_(j+1)<=M R_j.
```

The extra unit address block contributes exactly `M^(-1/2)`, hence, whenever
`R_j>0`,

```text
Q_(j+1)/Q_j=[R_(j+1)/R_j]/sqrt(M)
            =kappa_j/sqrt(M).
```

The denominator-free endpoint ratio follows directly even if a zero occurs.
If `H!=0`, backward use of `R_(j+1)<=M R_j` shows that every `R_j>0`, so the
factor product is licensed.  This is exactly the situation under a nonzero
reader response.

For any nonzero reader `y`, Cauchy--Schwarz gives

```text
Q_disc/Q_pair
 >=|<y,H>|^2/[M^(t/2)A_0||y||^2].
```

Writing `h_e=K v_e` and
`u=M^(-t/2)sum_e v_e` gives `H=M^(t/2)Ku`.  Therefore

```text
A_0<=C M^(t/2),  ||y||^2<=B,  |<y,Ku>|>=rho
```

imply the exact constant lower bound `rho^2/(BC)`.  Every exponent of `M`
is correct.  This is cumulative and does not require a separate lower bound
at every intermediate release.

---

## 2. Multiplicative-domain boundary

For a state-preserving positive unital Markov operator and a sign payload
`v`, Kadison gives `|Kv|^2<=K(v^2)=1`.  If `||Kv||_2=1`, equality of the
integrals forces pointwise equality.  Equivalently, the conditional variance
of `v` in every Markov fibre is zero, so

```text
K(vg)=Kv Kg
```

for every bounded `g`.

Take two distinct tuple labels which agree in at least one role.  Agreed
roles cancel in their product.  On every remaining role the two labels are
distinct, and the corrected pairwise-orthogonality hypothesis makes the
corresponding sign product centered.  The remote-role product law makes the
result a centered function of a nonempty proper set of roles.  Proper-face
deletion therefore gives zero, while multiplicativity represents it as a
product of two modulus-one images.  This contradiction proves the unit
identity boundary.

At scaled norm `a<1`, the integrated Kadison defect is `1-a`.  For
`a=M^(-t/2)` it tends to one, not zero, so no approximate multiplicative
domain estimate is available.  The argument is deliberately
nonquantitative and supplies no square-root coherence scale.

---

## 3. Exact selector and relative-factor stress

For the selector model, let `J` be uniform in `E^t` and
`B=v_J(X)`.  Conditional on any proper subset of remote roles, at least one
missing independent sign keeps `(J,B)` uniform and independent of the
retained roles.  Thus the anchor/remote law is proper-product.  Direct Walsh
orthogonality gives

```text
E(v_e|J,B)=1_(J=e)B,
<Kv_e,Kv_f>=M^(-t)1_(e=f).
```

Every `kappa` is one, but `A_0=1`, so the normalized pair entrance is
`M^(-t/2)` and vanishes.  This model tests the multiplicative-domain
boundary but does not simultaneously satisfy the positive normalized P0
entrance.

For the stationary stress, with `E_B` conditional expectation onto the
fixed Bernoulli factor,

```text
K=E_B+sqrt(a)(I-E_B),
P=K^*K=E_B+a(I-E_B).
```

Both formulas are convex combinations of the identity and `E_B`; hence the
operators are Markov, state preserving, and commute with the shift.  Since
`E_B` is an orthogonal projection, the conditional-square identity is
exact.  Its module identity over `L-infinity(B)` follows from the conditional
expectation module law.

For the relative Walsh tuple catalogue,

```text
Kv_e=sqrt(a)v_e,
G(e,f)=a 1_(e=f),
R_j=aM^t,
kappa_j=1.
```

With `a=M^(-t/2)`, `M^(-t/2)R_0=1` while the normalized cumulative ratio is
`M^(-t/2)`.  Any factor-measurable reader, including the fixed mark, is
orthogonal to `Ku`, so its adapted response is exactly zero.

---

## 4. Scope and remaining gate

The relative-factor Markov joining is not proper-product on all protected
roles.  Its diagonal component gives, for a centered relative coordinate
`x`,

```text
<x,Px>=a>0,
```

so even the two-role ket/bra marginal is correlated.  In contrast,
state preservation gives the scalar identity `<1,Pf>=<1,f>=0` for every
centered pure proper-face test.  The latter scalar deletion cannot be
promoted to the former full joining statement.

The construction also changes its relative block and scale with depth and
does not arise from a completed nonproduct off-diagonal graph cluster of
powers of one fixed transformation.  Its underlying Bernoulli shift mixes
of all orders.  It therefore rules out only a soft implication from Markov,
Jensen, module, fixed-mark, and scalar-deletion data.

Conditional on P0 and physical collision retention, one inherited reader
with the normalized-flat response closes P1 by the audited inequality.
What remains open is transporting that reader from the original marked
graph response through the actual R-519 compiler on the same chronology.

