# R-760H: legal-rectangle moment transport

## 0. Verdict

The unresolved entrance called `G_legal-rect` has an exact finite-dimensional
form.  At depth `n`, it is not enough to preserve the current R-749 response.
One must preserve the complete old/current vector

```text
g_n=(Re G_1,...,Re G_n).                            (0.1)
```

For every R-730-legal physical prefix `p` of depth `n`, put

```text
R_n(p)=(Re K_1(pi_1 p),...,Re K_n(pi_n p)).         (0.2)
```

Here `pi_j` keeps the first `j` physical levels.  A dependent law supported
on a finite legal catalogue `S` has all the required means, with coordinate
errors `epsilon_j`, if and only if

```text
g_n in conv R_n(S)+product_j[-epsilon_j,epsilon_j]. (0.3)
```

Equivalently, no real vector `c` separates the two sides:

```text
c dot g_n
 <= max_(p in S)c dot R_n(p)+sum_j epsilon_j|c_j|  (0.4)
```

for every `c`.  If (0.3) holds, a law on at most `n+1` legal prefixes
suffices.  Thus arbitrary dependence, sparse sublaws, and finite-family
simultaneous approximation are all already represented by one convex hull.
They cannot cross a genuine separator.

For an infinite cofinal legal set, the same statement holds with the closed
convex hull.  The exact error is

```text
delta_(n,H)
 =dist_infinity(g_n,closed_conv R_n(L_n(H)))
 =sup_(||c||_1<=1)
    [c dot g_n-sup_(p in L_n(H))c dot R_n(p)].       (0.5)
```

`L_n(H)` denotes the actual depth-`n` R-730-legal prefixes whose fresh
indices lie beyond the already imposed tail `H`.  Formula (0.5) is the exact
moment-transport version of the legal-rectangle gate.  It targets the whole
vector (0.1), not only `G_n`.

This is a reduction, not the missing origin theorem.  Nothing presently
proves that the special R-749 response vectors satisfy

```text
delta_(n,H)<=epsilon_n                              (0.6)
```

at the recursively required tails with `epsilon_n->0`.  Positivity, PSD,
commutativity of completed arm sums, and level symmetry do not imply (0.6)
by themselves.  A two-bit exact certificate below has all of those soft
features and still has separation gap `1/4`.  It is deliberately **not**
claimed to be an actual R-730/R-749 graph array; it rules out only a soft
symmetry/PSD proof.

If the origin-specific inclusion (0.6) is proved, the laws automatically
give the response-triangular estimates required in R-758.  One major gate
would nevertheless remain: the laws must be uniformly tight on natural
prefixes (or yield an equivalent compatible branch).  Levelwise convex
inclusion alone does not supply this.

The direct route is therefore now

```text
actual R-749 arrays + actual R-730 legal sets
 -> vanishing full-vector legal moment defect delta_(n,H);       OPEN

vanishing defect
 -> legal full old-response triangular laws;                    PROVED

legal triangular laws
 -> uniform natural-prefix tightness / compatible branch;       OPEN

tight uniformly positive response-triangular laws
 <-> direct DER branch after subsequence.                        PROVED
```

No Rokhlin theorem and no graph counterexample is claimed.

---

## 1. The actual finite response vector

Fix the completed R-749 endpoint arrays.  For each `j`, let `P_j` be the
natural physical prefix space

```text
p=((a_1,b_1),...,(a_j,b_j)),                        (1.1)
```

and let `K_j:P_j->C` be the bounded same-`T` marked scalar frozen at depth
`j`.  Its grouped ordered limit is `G_j`; after taking real parts, the
positive route has `G_j>=c_*>0`.  For `j<=n`, the prefix map

```text
pi_j:P_n->P_j                                      (1.2)
```

keeps the first `j` physical levels, not an unordered subset of levels.
This chronology is essential.

Let `L_n(H) subset P_n` be the prefixes licensed by the complete R-730
signed-gap catalogue after a prescribed finite tail `H`.  We need no
particular enumeration of this set for the reduction.  We use only that the
scalars in (0.2) are uniformly bounded, as supplied by the R-749 truncation.

For a finitely supported probability law `nu` on `L_n(H)`, define

```text
a_(nu,j)=int Re(K_j o pi_j)dnu,       j<=n.          (1.3)
```

The legal moment defect is

```text
delta_(n,H)
 =inf_(nu finite, supp nu subset L_n(H))
     max_(j<=n)|a_(nu,j)-Re G_j|.                   (1.4)
```

Thus `delta_(n,H)` already permits arbitrary correlations between all row
indices.  Product laws are only a special case.  It also permits arbitrary
sparse selection and reweighting.  Any proposed dependent-coupling repair
must therefore prove that (1.4) is small; changing the vocabulary does not
weaken the gate.

For complex moment preservation, replace every coordinate by its real and
imaginary parts.  The dimension becomes `2n` and the support bound below
becomes `2n+1`.  The direct positive route needs the real vector displayed
in (0.1).

---

## 2. Exact finite convex-hull/Farkas lemma

### Lemma 2.1 (legal finite moment transport)

Let `S` be a nonempty finite set, `R:S->R^n`, `g in R^n`, and
`epsilon_j>=0`.  The following are equivalent.

1. There is a probability law `nu` on `S` such that

   ```text
   |sum_(p in S)nu(p)R_j(p)-g_j|<=epsilon_j
                                                        (2.1)
   ```

   for every `j`.

2. With `B_epsilon=product_j[-epsilon_j,epsilon_j]`,

   ```text
   g in conv R(S)+B_epsilon.                           (2.2)
   ```

3. For every `c in R^n`,

   ```text
   c dot g<=max_(p in S)c dot R(p)
                    +sum_j epsilon_j|c_j|.             (2.3)
   ```

When these conditions hold, `nu` can be chosen with support at most `n+1`.
If they fail, there is a separator `c` with `||c||_1=1` for which (2.3) is
strictly reversed.

#### Proof

The barycentres of probability laws on `S` are exactly `conv R(S)`, proving
the equivalence of (1) and (2).  The support function of the error box is

```text
h_(B_epsilon)(c)=sum_j epsilon_j|c_j|.              (2.4)
```

The finite-dimensional strict separation theorem applied to the compact
convex set `conv R(S)+B_epsilon` proves the equivalence with (3).  A nonzero
separator may be normalized in `l^1`.  Finally, if `q in conv R(S)` realizes
(2.2), Caratheodory's theorem writes `q` as a convex combination of at most
`n+1` response vectors.  QED.

The lemma gives both possible outcomes of a finite computation.  A positive
certificate is a list of at most `n+1` legal prefixes and their weights.  A
negative certificate is one linear combination

```text
sum_(j<=n)c_j Re(K_j o pi_j)                        (2.5)
```

whose target value exceeds its value on every legal prefix, allowing the
specified error.  This is why the Farkas target must contain every old
response: a separator is allowed to trade current gain against old loss.

### Lemma 2.2 (cofinal closed-hull form)

Assume `R(L)` is bounded and let `C=closed_conv R(L)`.  Then

```text
inf_(nu finite on L)||g-int R dnu||_infinity
 =dist_infinity(g,C)
 =sup_(||c||_1<=1)[c dot g-sup_(p in L)c dot R(p)]. (2.6)
```

#### Proof

Finite barycentres are `conv R(L)`, whose closure is `C`, giving the first
equality.  The last equality is the standard dual formula for distance to a
closed convex set in a normed finite-dimensional space; the dual norm of
`l^infinity` is `l^1`.  The choice `c=0` makes the supremum nonnegative.
QED.

Applying Lemma 2.2 to (0.2) gives (0.5).  In particular, for a tail-uniform
compiler one may introduce

```text
Delta_n=sup_H delta_(n,H).                           (2.7)
```

The estimate `Delta_n<=epsilon_n` is a clean sufficient condition: whatever
finite tail the preceding recursion has imposed, one can choose a new
finite legal law with the whole vector within `epsilon_n` (up to an
arbitrarily small closure error).  A weaker compiler may only require the
same inequality along its recursively selected tails.  The convex/Farkas
equivalence applies at each such selected tail without change.

---

## 3. What the reduction gives to R-758

Suppose that for every `n` a legal law `nu_n` has been found and, for one
nonincreasing sequence `epsilon_n->0`,

```text
|a_(n,j)-G_j|<=epsilon_n,        j<=n,               (3.1)
a_(n,j)=int Re(K_j o pi_j)dnu_n.                     (3.2)
```

Then for each fixed `j` and every `n>=j`,

```text
[a_(j,j)-a_(n,j)]_+
 <=|a_(j,j)-G_j|+|a_(n,j)-G_j|
 <=epsilon_j+epsilon_n<=2epsilon_j.                 (3.3)
```

Therefore

```text
ell_j=sup_(n>=j)[a_(j,j)-a_(n,j)]_+
 <=2epsilon_j->0.                                   (3.4)
```

Also

```text
|a_(n+1,j)-a_(n,j)|<=epsilon_(n+1)+epsilon_n        (3.5)
```

for every old coordinate `j<=n`.  Summable errors give the incremental
response-only estimate, and `G_n>=c_*>0` gives

```text
a_(n,n)>=c_*-epsilon_n>=c_*/2                       (3.6)
```

eventually.  Hence the full-vector hull inclusion is exactly enough for the
response part of the R-758 fusion input.

Checking only the current coordinate is not enough.  It permits a different
legal point or law for each scalar and says nothing about simultaneous old
responses.  Lemma 2.1 requires one barycentre of the vector (0.2).

Nor does (3.1) imply tightness.  For example, let `P_n` contain a legal point
`p_n` whose first coordinate is `n`, and put every response equal to one.
The point laws `delta_(p_n)` have zero moment defect and perfect response
triangularity, but their first-prefix marginals escape every finite set.
Thus

```text
levelwise full-vector legal inclusion
 != uniform natural-prefix tightness.               (3.7)
```

The tightness/compatible-branch gate remains logically separate.

---

## 4. Why the proposed soft repairs do not yet prove inclusion

### 4.1 Dependent and sparse laws

Every dependent law produces a point of the same convex hull in Lemma 2.1.
Conversely, Caratheodory gives a sparse dependent law whenever the desired
point is in that hull.  Dependence may be the correct construction, but it
cannot replace the required inclusion.

### 4.2 Finite-family simultaneous rectangle approximation

R-755 can place all finitely many arrays `K_j o pi_j` in one ordinary
Cartesian rectangle and make their product-rectangle barycentre close to
`g_n`.  If that rectangle contains illegal points, restricting or
conditioning its law changes the barycentre.  The missing assertion is
precisely that the same target lies in the convex hull of the legal response
vectors.  Ordinary simultaneous approximation on the larger set does not
imply it.

### 4.3 Level symmetry and re-pairing

The completed current scalar `K_n` may be invariant under permutations of
the levels in each completed arm and under re-pairing.  The old cylinder
`K_j o pi_j` is not invariant under a permutation which crosses the prefix
boundary.  A tuple-dependent permutation that selects a legal order hence
acts nontrivially on the vector (0.2).  Averaging over its orbit preserves
the current coordinate but need not preserve the old ones.

Moreover, R-730 legality is a dominance condition on signed-gap classes,
not numerical sorting.  If the old spread is `B`, the next scale must make
every distinct new class differ by more than `B`.  Comparable scales can
fail this in every order.  Commutativity of the completed word sums does not
manufacture a dominance band.

### 4.4 A balanced legalizer would be sufficient, but is missing

One possible origin-specific proof would construct, on each ordinary
rectangle, a Markov kernel `Lambda(p,dq)` supported on legal prefixes and
satisfying

```text
int R_n(q)Lambda(p,dq)dmu(p) approximately g_n.     (4.1)
```

Equation (4.1) is simply a constructive proof of the convex inclusion.  A
fixed value-independent level permutation would work if predetermined
dominance bands made it legal and all permuted old arrays had already been
approximated.  Present R-755/R-730 results do not supply such common bands.
A value-dependent legalizer needs a new balance identity controlling all
old cylinders simultaneously.

---

## 5. Exact minimal separator: PSD and symmetry are insufficient

This finite certificate is intentionally abstract.  It is not represented
as an actual R-730 polynomial hierarchy and is not a counterexample to
`G_legal-rect`.  Its role is to show exactly which soft data cannot prove
the missing origin-specific inclusion.

Let the depth-two configurations be the binary pairs and declare the
diagonal set legal:

```text
S_legal={(0,0),(1,1)}.                              (5.1)
```

Use the prefix and current responses

```text
K_1(x_1)=x_1,
K_2(x_1,x_2)=x_1 OR x_2.                            (5.2)
```

The current response is nonnegative and invariant under level exchange.
Both responses are diagonals of PSD rank-one kernels:

```text
Q_j(u,v)=q_j(u)q_j(v),       q_j^2=K_j.             (5.3)
```

The legal set is also invariant under exchange.  Take as the grouped target
law the exchange-invariant uniform law on the two off-diagonal pairs
`(0,1),(1,0)`.  Then

```text
g_2=(1/2,1).                                        (5.4)
```

The two legal response vectors are

```text
R_2(0,0)=(0,0),       R_2(1,1)=(1,1),              (5.5)
```

so their convex hull is `{(t,t):0<=t<=1}`.  Each target coordinate is
individually attainable on the legal set: the old value `1/2` by a mixture,
and the current value `1` at `(1,1)`.  They are not simultaneously
attainable.  In fact

```text
dist_infinity((1/2,1),{(t,t)})=1/4,                 (5.6)
```

attained at `t=3/4`.  The normalized Farkas separator

```text
c=(-1/2,1/2),       ||c||_1=1                      (5.7)
```

has

```text
c dot g_2=1/4,
sup_(p in S_legal)c dot R_2(p)=0.                   (5.8)
```

Thus nonnegativity, PSD realizability, symmetry of the current response,
symmetry of the legal set, and even individual attainability of every
coordinate do not imply full-vector legal moment transport.  An actual
proof must use more of the R-749/R-730 origin than these properties.

---

## 6. Remaining lemma

The central unresolved lemma can now be stated without product-language.

### Origin-specific legal moment lemma (`LM-R749/R730`, open)

For the actual same-`T` marked arrays `K_j` produced by R-749 and the actual
R-730 dominance-legal physical prefix sets, construct recursively cofinal
tails and finite legal laws `nu_n` such that

```text
max_(j<=n)
 |int Re(K_j o pi_j)dnu_n-Re G_j|<=epsilon_n,
epsilon_n->0.                                       (6.1)
```

Equivalently, prove that the corresponding legal moment defects in (1.4)
vanish along the compiler.  By Lemma 2.2, it is also equivalent to ruling
out every asymptotic normalized separator

```text
sum_(j<=n)c_j(Re G_j-Re(K_j o pi_j)),
||c||_1=1,                                          (6.2)
```

on those legal sets.

Proving `LM-R749/R730` closes `G_legal-rect` and supplies the response-
triangular part of the direct route.  What would then remain is uniform
natural-prefix tightness (or a direct compatible-branch theorem) for the
resulting legal laws.  Neither statement follows from the convex reduction
itself.

