# Independent hostile audit of R-699 — fixed-response spines

## 0. Verdict

**ACCEPT** in the exact no-go/frontier scope stated by the frozen report.

I independently reconstructed the majority compiler, including every
pair entry inside and outside the displayed `K_(L,L)` block, the positive
proper-product joining, its hard sign, the rank-one pair compression in
every original-role target cut, the complete oriented injective count, and
the normalized response.  The lower bound and asymptotic are correct, and
the individual coefficients vanish.  The fair-tree and orthogonal-block
examples also prove exactly the two compactness failures claimed.

The construction is not an off-diagonal hierarchy of powers of one fixed
transformation.  The primary consistently labels it an implication stress
and does not use it as a counterexample to multiple mixing.  Nor does it
claim compatibility with arbitrary occurrence rematricizations or with a
literal `P/Q` common face square.

The frozen inputs are

```text
4b6c3ec495ba74bbbf8f6fc47603f75cbaa1ef53adf9eb6d799b0f03db1c83ce
    fixed_response_spine_r699.md
a391946833f5536559824552127e09509b8e3d45d6488927580c7284caabac58
    verify_r699_fixed_response_spine.py
```

The primary manifest and checker pass.  My independent checker is
`verify_audit_r699_fixed_response.py`.

---

## 1. Majority Fourier coefficient and the honest pair table

Let `L=2n+1` and let

```text
M_U=sign(sum_(u in U)X_u).                            (1.1)
```

Conditioning on the other `2n` signs shows that
`E(M_U X_u)` is the probability that those signs tie.  Therefore

```text
a_L=2^(-2n) binom(2n,n),                              (1.2)
```

exactly as claimed.  Global sign flip makes `M_U` centered.  For two
independent blocks `U,V`,

```text
A=M_U M_V,
E(A X_uX_v)=a_L^2                     (u in U,v in V). (1.3)
```

I also exhaustively checked every other unordered pair type.  A pair
inside `U` leaves the centered `M_V` factor; a pair inside `V` leaves the
centered `M_U` factor; and a pair involving a cell outside `U union V`
contains an independent centered sign.  Hence

```text
E(A X_xX_y)=0
```

outside the literal complete bipartite family.  Thus the primary later
uses the complete injective selector, not a favorable sub-sum which ignores
other nonzero entries.

The `L^2` cross-edge characters are orthonormal.  The projection of `A`
onto their span is

```text
Proj_pair A=a_L^2 sum_(u,v)X_uX_v=b_L v_L,
b_L=L a_L^2.                                         (1.4)
```

Bessel gives `b_L<=1`; strictness for odd `L>=3` also follows from the
standard Wallis bounds (or from the nonzero higher Walsh levels of
majority).  The elementary central-binomial lower bound used in the report
gives

```text
b_L>=L/[2(L-1)]>1/2,
b_L->2/pi.                                           (1.5)
```

All formulas were reproduced with exact rational arithmetic.

---

## 2. Positivity, proper marginals, and the hard line

Under the iid reference law of the `r` role arrays, put

```text
q=1+product_(i<r)A_i.                                 (2.1)
```

Because every `A_i` is a centered sign, `q` takes only the values zero and
two and integrates to one.  If any role is omitted, integration of its
`A_i` kills the second term.  Hence every proper role marginal is exactly
the product of the original iid cell laws, not merely pairwise independent.

On the support of `q`,

```text
product_i A_i=1,
A_0=product_(i>0)A_i.                                 (2.2)
```

Therefore conditional expectation onto the complete remote cell algebra
sends `A_0` to the remote product with norm one.  This is a genuine bounded
hard Markov equality.  It lives in the majority algebra; it is not silently
identified with its strict pair projection.

For cross edges `e_i`, expansion against (2.1) gives

```text
E_lambda product_i X_(i,e_i)
 =product_i E(A_iX_(i,e_i))=a_L^(2r).                (2.3)
```

The reference-density term vanishes because each honest pair character is
centered.  If any role edge is outside `K_(L,L)`, the corresponding factor
in (2.3) is zero by Section 1.

---

## 3. Rank one, Hilbert--Schmidt budget, and cut scope

Let `M=L^2`.  The target-pair by remote-pair-tuple matrix has dimensions

```text
M  by  M^(r-1)                                        (3.1)
```

and is constant `a_L^(2r)` on its displayed rectangular support.  It has
rank one and sole singular value

```text
a_L^(2r)sqrt(M^r)=L^r a_L^(2r)=b_L^r<1.              (3.2)
```

Thus its operator and Hilbert--Schmidt norms coincide and obey the physical
one-matrix contraction budget.  Applying the matrix to the normalized flat
target vector gives exactly

```text
B_L v_L=b_L^r v_L^(tensor(r-1)).                     (3.3)
```

The density is symmetric in the original role labels.  Rerooting any one
of those `r` roles as target therefore gives the same calculation and the
same norm.  This is the precise meaning of the primary's all-cut sentence.
It does not claim contraction compatibility after every arbitrary matching
of the `2r` individual occurrences; the report explicitly reserves that
stronger simultaneous-real-ignment question.

---

## 4. Complete injective selector and asymptotics

For disjoint `U,V` of size `L`, an ordered `r`-tuple of cross edges is
vertex-disjoint exactly when the `U` endpoints and the `V` endpoints are
separately distinct.  Hence the number of unordered-within-edge,
ordered-by-role tuples is

```text
J_d=(L)_r^2.                                          (4.1)
```

Each tuple has exactly two orientations in every role, giving
`2^r(L)_r^2` injective occurrence maps.  I independently brute-forced this
count in a finite instance.

Since all and only these maps have a nonzero coefficient, the full
injective normalized response is

```text
D_d=N^(-r)2^r(L)_r^2a_L^(2r)
   =(2L/N)^r b_L^r [(L)_r/L^r]^2.                    (4.2)
```

The rewrite is exact.  If `L>=r(r-1)`,

```text
(L)_r/L^r
 =product_(k<r)(1-k/L)
 >=1-r(r-1)/(2L)>=1/2.                               (4.3)
```

For the largest odd `L<=N/2`, eventually `2L/N>1/2`, while (1.5) gives
`b_L>1/2`.  Therefore

```text
D_d>2^(-(2r+2)).                                      (4.4)
```

There is no cancellation: every surviving entry is positive.  With fixed
`r` and `d->infinity`,

```text
2L/N->1,
(L)_r/L^r->1,
b_L->2/pi,
D_d->(2/pi)^r.                                       (4.5)
```

Meanwhile

```text
a_L^(2r)~[2/(pi L)]^r->0.                            (4.6)
```

Thus the aggregate and coefficient-escape assertions coexist exactly with
the Hilbert--Schmidt budget.

---

## 5. Diffuse spines, orthogonal escape, and entropy

The fair `q`-ary prefix weights `q^(-d)` are projectively consistent,
sum to one at every depth, and have maximal leaf mass tending to zero.
Their two-sided stationary extension is Bernoulli and nonatomic.  A
one-state automaton with `q` labeled self-loops is therefore recurrent
without selecting a positive-mass labeled cycle.

The martingale equality statement is also exact.  If a convex combination
of points in the closed unit disk has modulus one, every point with positive
weight equals the same boundary point.  This fixes scalar phases but not
the transition probabilities.

For a shift-invariant measure, every point on the orbit of an atom has the
same positive mass, so that orbit must be finite.  Hence every invariant
atom is periodic.  The converse fails: the Sturmian measure obtained from
an irrational rotation is invariant, ergodic, zero entropy, and nonatomic.
The primary correctly adds the missing finite-Markov hypothesis in Lemma
4.4: on a fixed finite state-payload alphabet, zero entropy forces every
positive-stationary-mass transition row to be deterministic, and the
stationary support is a convex combination of cycles.

In the product-over-stages compiler, the majority signs `A_(0,d)` and flat
pair vectors `v_(0,d)` lie in independent centered blocks and are
orthonormal.  Thus every fixed vector coefficient tends to zero, and every
fixed finite-rank payload projection has norm tending to zero on them.
The moving rank-one operators nevertheless retain norm one and converge
WOT to zero.  This proves the claimed localization failure.

A wording qualification is worth preserving: an arbitrary fixed
infinite-rank projection need not kill an orthonormal sequence (the
projection onto its closed span is the immediate counterexample).  The
actual theorems and scope paragraphs use fixed vectors, fixed finite
payload algebras, and finite-rank projections, so the primary's shorthand
"fixed payload projection" is sound only in that intended localized sense.
This does not affect its verdict.

Attaching the external deterministic tags `P,Q,P,Q,...` creates a cycle in
the bookkeeping state while the payload still moves orthogonally.  The
primary explicitly says that these tags are not literal occurrence
matchings and do not construct a common face square.

---

## 6. Extraction lemmas and scope firewalls

The four positive extraction statements in Section 4 have the advertised
hypotheses.

1. Finite-rank localization plus a finite state set puts the relevant
   response in a fixed finite-dimensional compact set.
2. Response-weighted tightness makes one finite transcript set carry at
   least half the response; a finite pigeonhole then selects one transcript.
3. A fixed continuous response survives weak-* compactness and can be
   approximated by a finite cylinder under the uniform variation bound.
4. Zero entropy yields cycles only for a stationary Markov chain on one
   fixed finite state-payload alphabet, not for an arbitrary zero-entropy
   spine.

The compiler supplies none of the origin data which those statements are
meant to isolate.  In particular it does not supply:

```text
one fixed T and one fixed signed separated bad row;
the ordered reuse of that row at every depth;
one nested physical address/payload system;
literal P/Q occurrence matchings in one table;
forward/adjoint common-face identities.              (6.1)
```

The phrase "full-entropy support" in the primary is a counting statement:
the number of contributing injective maps is of order `N^(2r)`.  It is not
an assertion that the product-over-stages compiler has the zero entropy of
a least-failed dynamical system.  Likewise the Sturmian example and the
positive majority compiler are separate stresses; the primary never
combines their incompatible features.

Therefore R-699 rejects only the proposed abstract compactness shortcut.
It neither rejects an origin-sensitive fixed-payload theorem nor supplies
a counterexample to the universal mixing implication.

---

## 7. Verification and final status

The frozen manifest reports

```text
fixed_response_spine_r699.md: OK
verify_r699_fixed_response_spine.py: OK
```

and the primary checker prints

```text
R-699 exact checks passed
```

The independent checker reconstructs the complete pair table, balanced
density fibres, hard support, rank-one norms, injective count, rational
response bounds, sampled asymptotic, fair spine, and finite-rank escape.  It
prints

```text
independent R-699 hostile-audit checks: PASS
```

**Final audit verdict: ACCEPT** as an exact abstract no-go/frontier result.
The first global missing arrow remains origin-sensitive localization of one
fixed response from an actual bad row.

