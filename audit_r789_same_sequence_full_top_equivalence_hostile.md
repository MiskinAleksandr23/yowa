# Hostile audit of R-789: same-sequence full-top normal form

## 0. Verdict

**PASS with no primary repair.**

R-789 correctly proves the same-sequence relative-power lemma, the legal
triangular separation statement, the proper-face decomposition
`Q=Theta+QP_top`, the complete complex top polynomial, and the equivalence
of the three displayed forms of the R-788 minimal gate.  The count
`8(r-1)` is the right elementary occurrence count, and the finite `Z/3Z`
stress has all properties claimed for it.

Most importantly, the primary states the logical strength honestly.  Its
new proved content is the automatic origin certificate and exact
Hoeffding-sector exhaustion.  The remaining equivalence is explicitly a
**normal-form restatement**, not an analytic reduction: it gives no decay,
compactness, arity drop, uniform mixing rate or new proper face.  The gate

```text
G_same-sequence-Cantor-top-square-factorization
```

remains open.  No multiple-mixing theorem and no graph-origin
counterexample is claimed.

---

## 1. Same-sequence relative powers

Let the graph joinings of one fixed sequence converge to `kappa`, with
conditional operator `Q`.  For a tensor test

```text
phi(z) product_(v=1)^s F_v(a_v),                   (1.1)
```

hold the first `s-1` row indices fixed and send the last one down the
original sequence.  Graph convergence is applicable because

```text
phi(x) product_(v<s)F_v(Gamma_(j_v)(x))            (1.2)
```

is then one fixed bounded source test.  The last factor becomes `QF_s`.
Repeating in nested order gives exactly

```text
int phi(z) product_(v=1)^s QF_v(z)dmu(z),          (1.3)
```

the tensor moment of the relatively independent power `kappa^[s]`.  The
argument uses only ordinary graph WOT convergence and boundedness of `Q` on
`L_infinity`.  Finite tensor linearity handles a prescribed catalogue; a
countable determining algebra and an ordinary diagonal give a full weak
joining limit if desired.

This certificate is genuinely from the same original row sequence.  When
choosing a new row, all earlier base graph times form a finite set.  Given a
requested threshold `L`, signed escape of each track lets the new track
avoid that set by more than `L`, while escape of every within-row difference
separates the new roles from each other.  Increasing `L` along the diagonal
separates every pair of nonanchor times, including equal-role times from
different selected rows.

Endpoint offsets require the binding quantifier order

```text
fix depth and its finite leaf/polarization catalogue
 -> choose the nested graph rows beyond its offset scale
 -> let the depth grow.                            (1.4)
```

This proves a triangular realization.  It does not produce one finite set
of rows valid for every future depth, uniform WOT convergence on the moving
catalogue, or permission to exchange the Cantor-depth limit with the nested
graph limits.  Nor does conditional iid provenance add any identity beyond
the definition of `kappa^[s]`.

---

## 2. Exact proper-face exhaustion

Let `J` be the `r-1` remote roles and write the product-space Hoeffding
decomposition

```text
F=int Fdnu + sum_(empty!=I subset J)F_I.           (2.1)
```

For every nonempty proper `I`, the marginal consisting of the source and
the roles in `I` is a proper marginal of the original `r`-joining.  Its
product law gives

```text
QF_I=int F_Idnu=0.                                 (2.2)
```

Only the constant and the full component `F_J=P_topF` survive, so the
operator identity is exactly

```text
Q=Theta+QP_top,        Theta F=int Fdnu.           (2.3)
```

No independence of the full source--all-remotes marginal is used or
obtained.  The residual operator `R=QP_top` can therefore carry the whole
bad joining.  Proposition 2.1 is maximal proper-face exhaustion, not a
bound on `R`.

The independent checker verifies (2.3) on a three-remote `Z/5Z`
secret-sharing law.  Every proper marginal is product, and an arbitrary
three-dimensional table satisfies `QF=Theta F+QP_topF` exactly.  This tests
the multi-coordinate statement rather than only the two-remote stress used
in the primary checker.

---

## 3. The complete top polynomial

For a leaf input write

```text
c=int A dnu,
h=P_topA,
r=Rh=QP_topA.                                      (3.1)
```

Since `Q` preserves integrals, `int r dmu=0`, and `QA=c+r`.  For complex
data the centered modulus square expands as

```text
|c+r|^2-int|c+r|^2
 =2 Re(conjugate(c)r)+|r|^2-||r||_2^2.            (3.2)
```

Both terms are necessary.  The linear constant/top interference disappears
only under the additional fact `c=0`; centering alone does not remove it.
The independent checker rederives (3.2) with nonreal Gaussian-rational
constants and responses and a nonuniform source law.

Thus the R-788 leaf `Y_(d,x)` is literally the polynomial `P_(d,x)` in
(3.2).  Averaging gives the same barycenter `b_d`.  Furthermore

```text
N_d^(-2)sum_(x,y)<Y_(d,x),Y_(d,y)>=||b_d||_2^2,   (3.3)
```

and expanding each inner product gives the common-anchor four-replica
defect.  Therefore barycenter decay, top-polynomial decay and averaged
defect decay are equivalent for the fixed data.  Equation (3.3) proves an
identity of target statements; it proves none of them tends to zero.

---

## 4. Occurrence count and chronology

One elementary full-top leaf rectangle has two endpoint groups.  Each group
contains every one of the `r-1` original remote roles.  The four factors

```text
A_x, conjugate(A_x), A_y, conjugate(A_y)           (4.1)
```

therefore contain

```text
4 factors * 2 endpoints * (r-1) roles = 8(r-1)    (4.2)
```

single-coordinate occurrences before any actual coincidences are grouped.
The common anchor is not part of this count.  Rerooting subtracts a common
time and changes no incidence.  Calling the replicas conditional iid or
choosing them from one graph sequence also deletes no role and lowers no
arity.

For fixed depth, the graph rows can be chosen after all endpoint offsets
are known, so base-row gaps dominate those offsets.  The independent
checker realizes all `8(r-1)` occurrences for three remote roles with signed
base times and verifies literal separation.  Within-leaf endpoint gaps are
supplied by the balanced-ternary geometry.

Address collisions must still be typed honestly.  The diagonal `x=y` has
mass `1/N_d`, and for fixed `L` the set `|x-y|<=L` has mass at most
`(2L+1)/N_d`.  Any repeated time inside this vanishing exceptional part is
grouped before mixing is invoked.  Outside it, the expanded table is a
legal separated high-arity full top, not a lower-order proper face.

---

## 5. The `Z/3Z` stress

Let `A,B` be independent uniform elements of `Z/3Z` and `Z=A+B`.  Each of
the three pair marginals of `(Z,A,B)` is uniform product.  Conditional
expectation

```text
(QF)(z)=E[F(A,B)|Z=z]                              (5.1)
```

is positive, unital, integral-preserving and intertwines the identity
actions.  For

```text
h=(2,-1,-1),       F(a,b)=h(a+b),                  (5.2)
```

every row and column mean of `F` is zero, hence `F=P_topF`, while

```text
QF=h,
||QF||_2^2=2,
S(QF)=h,
||S(QF)||_2^2=2.                                  (5.3)
```

The fourth-moment defect is also exact:

```text
int|QF|^4-(int|QF|^2)^2=6-4=2.                    (5.4)
```

With identity actions the symmetric two-endpoint tensor in the primary
produces this same nonzero leaf at every depth.  All finite relative powers
are the usual conditional iid powers and obey the required algebra.

The stress is intentionally nonmixing and has no separated cofinal graph
origin.  It refutes the implication

```text
proper faces + Markov/intertwining algebra + relative powers
 -> top-square barycenter decay,                              (5.5)
```

but it is neither a counterexample to the graph-origin gate nor a dynamical
counterexample to multiple mixing.

---

## 6. Scope ledger

```text
one fixed graph sequence -> every finite relative power;       VERIFIED

depth-first nested choice -> expanded signed separation;       VERIFIED

proper original faces -> Q=Theta+QP_top;                       VERIFIED

centered leaf square -> full complex polynomial (3.2);         VERIFIED

four square factors -> 8(r-1) remote occurrences;              VERIFIED

barycenter/top-polynomial/four-replica formulations
 -> the same minimal gate;                                    VERIFIED

normal-form equivalence -> a new decay estimate;               FALSE

same-sequence provenance -> lower arity or an extra identity;  FALSE

limit-level Z/3Z stress -> graph-origin counterexample;         FALSE

fixed cofinal graph-origin top channel
 -> G_same-sequence-Cantor-top-square-factorization;            OPEN.
```

R-789 is therefore correctly classified as a type-exhaustion/equivalence
audit.  It isolates the unreleased full-top square more cleanly, but does not
make that square analytically smaller or prove it decays.

