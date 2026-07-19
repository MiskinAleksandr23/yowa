# Independent hostile audit of R-706

Primary frozen artifacts:

```text
signed_c4_endpoint_r706.md
SHA-256 384b7708ac451f9372d12893f1953cb48daced270bfcbcbb3b342540cc37bd68

verify_r706_signed_c4_endpoint.py
SHA-256 f6d5e9b884d16e524c763482db15b18ecae0f9cf40e81e415e0d3533c431c863
```

## Verdict: ACCEPT in the explicitly stated conditional scope

The signed-`C4` commutator argument is correct.  In the actual physical
oldest-role cut of one literal ordered hierarchy, an exact hard relation

```text
product_(i<r) Q_i(X_i)=sigma
```

with signed frustrated four-cycles is impossible for `r>=7`, provided one
target cycle edge `A_0` is disjoint, as a set of complete words, from every
remote four-word support.  The target iid constant coefficient is exactly
`1/16`; every remote disjoint commutator has constant coefficient zero;
termwise thin transfer is legal; and oldest-role properness gives the
claimed expectation contradiction.

No hidden axis interchange or overlap is present under that support
hypothesis.  The hypothesis is essential: if it is removed, an overlapping
remote commutator can itself have constant coefficient `1/16`.  This audit
therefore does not promote R-706 to overlapping supports, `r=5,6`, a soft
response, an approximate line, or an arbitrarily rematricized vector.

---

## 1. Frozen integrity and independent computation

The frozen manifest passes, and the frozen checker reports

```text
R-706 signed-C4 ledgers: PASS
8 frustrated sign patterns; 4 target edges each have mean 1/16
disjoint 2x4/4x2 remote commutator mean 0; width threshold r>=7
```

The independent checker

```text
verify_audit_r706_signed_c4_endpoint.py
```

does not import the primary checker.  It additionally:

1. directly averages every target commutator over all `2^16` fair
   four-by-four sign matrices, for all eight frustrated sign patterns and
   all four target edges;
2. expands all `4^4` Walsh-term choices, for all cyclic support relabelings;
3. confirms that the target has exactly one raw constant survivor and that
   its coefficient is `1/16`;
4. confirms that every disjoint remote expansion has no constant survivor;
5. checks the literal row/column cell ledger and both squared constants;
6. audits maximum widths four and six; and
7. exhibits a nonconstant weight-eight term of width `(6,6)` at `r=6`.

All these checks use integer or `Fraction` arithmetic.

---

## 2. Signed four-cycle normal form

For cyclic edges `e_j={s_j,s_(j+1)}`, write

```text
Q=(1/2) sum_(j=0)^3 epsilon_j x_(s_j)x_(s_(j+1)).             (2.1)
```

Vertex switching sends `epsilon_(uv)` to
`tau_u epsilon_(uv) tau_v`.  The product of the four edge signs is
therefore invariant.  If that product is `-1`, sequential switching along
three cycle edges makes those three coefficients positive and leaves the
fourth negative.  This gives the canonical form

```text
Q_*=(1/2)(x_0x_1+x_1x_2+x_2x_3-x_3x_0).                     (2.2)
```

The identity

```text
Q_*=(1/2)[x_1(x_0+x_2)+x_3(x_2-x_0)]                        (2.3)
```

shows pointwise that `Q_*` is a sign: exactly one bracket is nonzero and
equals `+-2`.  Switching proves the same for every frustrated sign pattern.
Conversely, the independent truth-table check finds a value outside
`{+-1}` for every unfrustrated pattern.  Every term in (2.1) has positive
Walsh degree, so `Q` is centered under iid fair cells.

Thus the normal form and its exact Boolean and centering assertions are
correct.

---

## 3. The target constant coefficient is exactly `1/16`

Fix a cycle edge `A={a,b}`.  The target commutator contains two row copies
of `Q`, indexed by `a,b`, and two column copies indexed by the same pair.
After choosing one cycle edge from each copy, an iid contribution survives
exactly when every matrix cell has even multiplicity.

The two chosen row edges and two chosen column edges form an even bipartite
grid subgraph.  Since both its row set and column set are already `A`, it
must be the rectangle `A times A`.  Hence all four copies must select the
same edge `A`.  Conversely, that selection plainly makes every one of the
four rectangle cells occur twice.  It is therefore the unique survivor.
Its coefficient is

```text
(epsilon_A/2)^4=1/16.                                      (3.1)
```

This reasoning is insensitive to the target edge and to all frustrated
signs.  The independent checker verifies more than the coefficient
expansion: its direct average on all fair matrices is `1/16` in each of the
`8*4=32` cases.  There is no cancellation among multiple constant terms;
there is exactly one.

Diagonal cells do not create an extra survivor.  They are already present
in the exhaustive four-by-four matrix and parity computations.

---

## 4. The remote disjoint mean is zero

For a remote role put `S=S_i` and retain the target two-word set `A_0`.
The row factors use the rectangle

```text
A_0 times S,
```

whereas the column factors use

```text
S times A_0.                                                (4.1)
```

Under `A_0 intersect S=empty`, these two cell sets are disjoint.  Within
the first rectangle, the two row copies of `Q_i` also use disjoint rows and
are independent under iid cells.  Each is centered, so the row-factor
product has mean zero.  It is independent of the column rectangle, proving

```text
E_iid K_i=0.                                                (4.2)
```

Equivalently, the independent full Walsh expansion has no constant term,
for every frustrated sign pattern and every cyclic relabeling of `S`.

The support premise is not cosmetic.  If one takes `S=S_0` and lets `A_0`
be an edge of that cycle, the same expansion becomes the target expansion
and has constant coefficient `1/16`.  Thus the report correctly refuses to
infer separation from weaker global-incidence language, and an overlapping
extension would require a genuinely new argument.

Overlaps among two different remote supports `S_i,S_j` do not matter here:
their commutators live in different oldest-role slabs, which are independent
as whole arrays.  Only `A_0 intersect S_i` is needed for the one-role mean
calculation.

---

## 5. Literal two-block pullbacks and constants

In the single ambient law `eta_(2d+1)`, keep the coordinate order

```text
(u,v,i),       u,v in [r]^d,       i oldest.                 (5.1)
```

Fixing all `u` axes at one word `a` leaves `(v,i)` in inherited order with
law `eta_(d+1)`.  Pulling back the hard relation for the two words
`a in A_0` and multiplying gives

```text
R_i=product_(a in A_0) Q_i((Y_i(a,v))_(v in S_i)),
product_i R_i=sigma^2=1.                                    (5.2)
```

Fixing all middle `v` axes at `a` leaves `(u,i)`, again in inherited order,
with law `eta_(d+1)`.  The two corresponding pullbacks give

```text
C_i=product_(a in A_0) Q_i((Y_i(u,a))_(u in S_i)),
product_i C_i=sigma^2=1.                                    (5.3)
```

The second construction deletes axes; it does not exchange `u` and `v`.
The support sits in the first coordinate in (5.3) because that is the
remaining `d`-axis block.  All four identities are pullbacks from
individual literal faces of the same probability law.  Intersecting four
full-measure preimages is legitimate and asserts no independence between
those faces.

Multiplying (5.2) and (5.3) gives

```text
product_i K_i=1,       K_i=R_iC_i.                           (5.4)
```

Both possible original constants `sigma=+-1` have been squared twice, so
there is no missing sign.  Each `K_i` is a sign because every `Q_i` is a
sign pointwise.

This is exactly the same literal projectivity mechanism audited in R-700.
It uses neither a newest-face product law nor an independently resampled
Markov square.

---

## 6. Fourier widths and legal termwise thin transfer

Expand the four quadratic factors in `K_i`.  Each raw product reduces,
after cancelling repeated cells modulo two, to one Walsh character.
Cancellation can only reduce its coordinate-label sets.

For the target, both address blocks draw labels only from the four complete
words of `S_0`; hence

```text
width_q <=4.                                                (6.1)
```

For a remote role, a block draws labels from `A_0 union S_i`, a set of at
most six complete words; hence

```text
width_q <=6.                                                (6.2)
```

These are per-chronological-axis bounds: six complete words can contribute
at most six scalar labels in each coordinate of a word.  They do not
require coordinatewise disjointness.

For `r>=7`, every nonconstant term in both (6.1) and (6.2) is strictly thin
in every one of the `2d` axes.  R-700 Lemma 3.2 therefore applies to each
term:

```text
E_(eta_(2d)) chi_beta=(E_mu z)^wt(beta).                     (6.3)
```

The base sign is centered, so all nonconstant terms have expectation zero;
the constant term has expectation one.  The expansion is finite, so
linearity makes the expectation of `K_i` exactly its constant Walsh
coefficient.  Applying (6.3) termwise does not assume that `K_i` itself is
a character and introduces no uniform convergence issue.

Consequently

```text
E K_0=1/16,       E K_i=0 for i>0.                           (6.4)
```

The arity threshold is sharp for this particular proof.  At `r=6`, take
one-coordinate words

```text
A_0={0,1},       S_i={2,3,4,5},                              (6.5)
```

and choose opposite cycle edges in the two row factors and in the two
column factors.  The resulting nonconstant Walsh term has weight eight and
uses all six labels in each address axis.  The independent checker obtains

```text
width=(6,6).                                                 (6.6)
```

It is not covered by (6.3) at `r=6`, while it is strictly thin at `r=7`.
Thus R-706 correctly stops at `r>=7`; properness alone does not determine
the top six-label moment.  This is a limitation of the proof, not evidence
that a hard line exists at `r=5` or `r=6`.

---

## 7. Oldest-role independence and the contradiction

Every `K_i` is measurable with respect to the actual oldest-role slab
`Y_i`.  The remote family `Y_1,...,Y_(r-1)` is proper, so its joint law is

```text
eta_(2d)^(tensor(r-1)).                                     (7.1)
```

This is the certified product direction; no product claim is made for the
newest or middle faces used only for pullback.

Since `K_i^(-1)=K_i`, (5.4) gives pointwise

```text
K_0=product_(i>0) K_i.                                      (7.2)
```

Taking expectations and using only the remote product law yields

```text
1/16
 =E K_0
 =E product_(i>0)K_i
 =product_(i>0)E K_i
 =0.                                                        (7.3)
```

The target need not be independent of the remotes.  This confirms that the
independence step is both sufficient and used in the licensed oldest
direction only.

---

## 8. Physical typing, signed times, and scope firewall

The argument requires all of the following literal data.

1. The hard relation already lives in the actual oldest-role grouping of
   `eta_(d+1)`.
2. Each `Q_i` is a polynomial in the one fixed centered base Walsh sign on
   four distinct complete word coordinates.
3. `A_0` is an actual Fourier edge of `Q_0`.
4. As complete words in the same `[r]^d`, `A_0` is disjoint from every
   remote `S_i`.

An abstract norm-one vector after occurrence rematricization does not
supply these facts.  In particular, the support premise is stronger than
injectivity of only one selected pair tuple.  The primary report states
this restriction rather than hiding it.

The marked times may be positive, negative, or interlaced.  Fixing any word
in a face adds the same signed integer translate to every retained cell;
invariance removes that common translate.  Middle-axis deletion preserves
the inherited order.  Thus no monotone ordering of times is used.

The finite-depth contradiction applies separately at every depth at which
the exact typed hypotheses hold, so a moving sequence of exact hard lines
is also impossible.  This does not furnish a quantitative error floor for
approximate `C4` relations and does not expose a hard line from R-701's soft
scalar equality.

---

## 9. Final classification

**ACCEPT** the implication

```text
literal exact signed-C4 hard line
+ actual physical oldest-role typing
+ one target edge disjoint from every remote four-word support
+ centered fixed Walsh sign
+ recursively proper oldest slabs
+ r>=7
=> contradiction.                                          (9.1)
```

Do not register any of the following stronger claims:

```text
overlapping remote supports are covered;
global pair injectivity automatically gives the four-word separation;
r=5 or r=6 is excluded;
a soft crossed value exposes the required C4 line;
an approximate or rematricized relation has the literal typing.           (9.2)
```

Within (9.1), the normal form, `1/16` and zero means, pullback constants,
width bounds, termwise R-700 transfer, oldest-role factorization, and
arbitrary-signed-time projectivity all survive hostile audit.
