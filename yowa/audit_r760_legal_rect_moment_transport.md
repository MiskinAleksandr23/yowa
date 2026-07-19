# Independent hostile audit of R-760H legal moment transport

## 0. Verdict

**ACCEPT unchanged.**  The finite convex-hull/error-box equivalence, its
Farkas separator, the `l^infinity` closed-hull distance formula, the
Caratheodory support bound, and the response-triangular consequence are
correct.  The tail statements have the right strength once the explicitly
mentioned closure error is absorbed into the error schedule.

The exact proved reduction is

```text
one finite R-730-legal catalogue at depth n
  + simultaneous old/current target vector g_n
 -> membership in one convex hull plus an error box;             PROVED

bounded infinite legal catalogue
 -> closed-hull l-infinity defect / l-one separator formula;     PROVED

vanishing defect along recursively admissible tails
 -> finite laws with full old-response triangularity;            PROVED

actual R-749/R-730 origin
 -> vanishing defect along those tails;                           OPEN

levelwise legal laws
 -> uniform natural-prefix tightness / compatible branch.        OPEN
```

The two-bit example is an exact separator for an abstract two-coordinate
moment problem.  It has nonnegative rank-one-PSD responses, an
exchange-invariant current response, an exchange-invariant legal set, and an
exchange-invariant target law, but it has no R-730 signed-gap catalogue, no
R-749 same-`T` marked polynomial hierarchy, and no moving-graph provenance.
It therefore blocks only a proof from the listed soft properties.  It is not
an obstruction for the actual arrays and is not a counterexample to any
Rokhlin statement.

Audited frozen snapshots:

```text
09aa39031ca748c102c0de70c819a86d79e4ae294bf0974a76fd9c2c95280233  r760_legal_rect_moment_transport.md
b6c2ed2ea7707925284e9f71092df31112282ffafd8249d98b96ad91566d05f9  verify_r760_legal_rect_moment_transport.py
```

---

## 1. Finite error-box equivalence

Put

```text
C=conv R(S),       B=product_j[-epsilon_j,epsilon_j].
```

The means of probability laws on the nonempty finite set `S` are exactly
the points of `C`.  If `q` is such a mean, the coordinate inequalities

```text
|q_j-g_j|<=epsilon_j
```

are equivalent to `g-q in B`.  The symmetry of `B` is what makes the sign
in the primary inclusion `g in C+B` correct.

The support function is

```text
h_(C+B)(c)=max_(p in S)c dot R(p)+sum_j epsilon_j|c_j|.
```

Consequently membership is equivalent to

```text
c dot g<=h_(C+B)(c)       for every real c.
```

Testing both `c` and `-c` encodes both sides of every coordinate error.  If
membership fails, strict separation gives the reverse strict inequality for
one nonzero `c`; positive rescaling permits `||c||_1=1`.  There is no missing
minus sign and the error-box correction is added, not subtracted.

If membership holds, choose `q in C` with `g-q in B`.  Caratheodory in
`R^n` writes this particular `q` as a combination of at most `n+1` points of
`R(S)`.  The same weights give the required law.  The error box does not add
another `n` dimensions, because it is not being represented by catalogue
points.  If real and imaginary parts are both targeted, the ambient response
dimension is `2n`, and the corresponding bound is correctly stated as
`2n+1`.

The bound `n+1` is generally sharp: the barycentre of the `n+1` vertices of
an `n`-simplex with every barycentric coordinate positive lies in no proper
face and hence cannot use only `n` of those response vectors.

---

## 2. Infinite catalogues, dual norm, and nonattainment

For bounded `R(L)`,

```text
C=closed_conv R(L)
```

is a nonempty compact convex subset of finite-dimensional space.  Finite
laws have barycentres in `conv R(L)`, which is dense in `C`, so their
`l^infinity` approximation defect is exactly `dist_infinity(g,C)`.

The norm-distance separation formula gives

```text
dist_infinity(g,C)
 =sup_(||c||_1<=1)(c dot g-h_C(c)),
h_C(c)=sup_(p in L)c dot R(p).
```

The dual norm is `l^1`; the zero functional makes the right side
nonnegative.  The primary formula and separator signs are therefore exact.

Closed-hull membership need not be attained by a finite law.  For example,
take `L={1/k:k>=1}` in one dimension and target `g=0`.  The defect is zero,
but every finite barycentre is strictly positive.  Thus

```text
delta_(n,H)<=epsilon
```

guarantees, without an attainment theorem, finite laws with error at most
`epsilon+eta` for every `eta>0`, not necessarily error at most `epsilon`
itself.  R-760H already says “up to an arbitrarily small closure error.”  In
the recursive application choose, for example, `eta_n<=2^(-n)` (or absorb it
into any prescribed summable budget).  Hence this nuance requires no change
to the primary result.

---

## 3. Tail quantifiers

The strong quantity

```text
Delta_n=sup_H delta_(n,H)
```

is sufficient because it controls whichever finite tail was imposed by all
earlier recursive choices.  It is not asserted to be necessary.  A compiler
may choose one cofinal sequence of admissible tails `H_n` and require only

```text
delta_(n,H_n)+eta_n<=epsilon_n,
epsilon_n->0.
```

The order of choices is material: the past first determines the current
tail; the finite law is then chosen in its legal set.  A statement for one
tail fixed in advance would not be enough, whereas a supremum over all tails
is stronger than needed.  The primary explicitly distinguishes these two
versions.

Likewise, “ruling out every asymptotic normalized separator” must be read
with a uniform/sequential quantifier.  By the dual formula, vanishing defect
is equivalent to saying that no sequence of unit-`l^1` functionals
`c^(n)` on the changing spaces has separator gap with positive limsup.  It
is not enough to test a single coordinatewise fixed functional while the
dimension grows.  This is the meaning of the normalized separator language
in Section 6, not an additional theorem about the actual origin.

---

## 4. Full-vector transport and triangularity

Assume one finite law at every depth satisfies, for all `j<=n`,

```text
|a_(n,j)-G_j|<=epsilon_n,
```

with `epsilon_n` nonincreasing to zero.  Then the same target `G_j` is used
at stages `j` and `n`, so

```text
[a_(j,j)-a_(n,j)]_+
 <=|a_(j,j)-G_j|+|a_(n,j)-G_j|
 <=epsilon_j+epsilon_n<=2epsilon_j.
```

This proves `ell_j->0`.  The adjacent-stage bound is the same triangle
inequality and becomes summable when the chosen error schedule is summable.
If the inherited grouped responses obey one lower bound `G_j>=c_*>0`, the
current means are eventually at least `c_*/2`.

This is exactly why a current-coordinate-only construction is insufficient:
different laws can attain different coordinates, while the separator is
allowed to trade a current gain against an old loss.  The two-bit example
realizes this failure with each coordinate separately attainable.

Nothing in this argument couples the depth-`n` laws as marginals of one
measure.  Zero moment defect can coexist with first-prefix mass escaping
every fixed finite set.  Thus the primary correctly leaves natural-prefix
tightness and compatible-branch extraction open.

---

## 5. Audit of the two-bit certificate

For the diagonal legal set

```text
S={(0,0),(1,1)}
```

and responses

```text
R(x_1,x_2)=(x_1,x_1 OR x_2),
```

the legal vectors are `(0,0)` and `(1,1)`.  Their convex hull is the diagonal
segment `{(t,t):0<=t<=1}`.  The uniform target law on `(0,1),(1,0)` has

```text
g=(1/2,1).
```

Therefore

```text
dist_infinity(g,{(t,t)})=1/4,
```

with closest parameter `t=3/4`.  For

```text
c=(-1/2,1/2),       ||c||_1=1,
```

one has `c dot g=1/4` and `sup_S c dot R=0`.  This matches the primal
distance exactly.  Each response is the diagonal of the positive rank-one
kernel `Q_j(u,v)=q_j(u)q_j(v)`, with Boolean `q_j` and `q_j^2=K_j`.

The scope firewall is adequate and repeated in the verdict, Section 5, the
remaining lemma, and the conclusion.  In particular, the example does not
instantiate:

- one transformation and a marked off-diagonal graph row;
- the R-749 same-`T` payload/response construction;
- the R-730 signed-gap dominance recursion;
- an actual family of legal physical prefix sets at every depth.

It only proves that PSD, positivity, exchange symmetry of the completed
current scalar, symmetry of the abstract legal set, and separate coordinate
attainability do not force a joint convex inclusion.  Any negative conclusion
about `LM-R749/R730` would require an origin-valid separator, which R-760H
does not provide.

---

## 6. Final boundary

R-760H turns the legal-rectangle entrance into one exact finite-dimensional
question: either exhibit sparse legal barycentres preserving the entire
old/current response vector, or exhibit a normalized separator.  It does not
answer which alternative holds for the actual R-749/R-730 arrays.

Even a positive answer would supply only the response-triangular part of
R-758.  Uniform natural-prefix tightness, or an equivalent compatible-branch
construction, would still remain.  No theorem or counterexample is inferred
from the abstract certificate.
