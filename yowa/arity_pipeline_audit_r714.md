# R-714: hostile audit of R-510 arity amplification through R-699--R-713

## 0. Verdict

There are two different assertions, and they must not be conflated.

1. **The arity reduction is sound.**  If, for every fixed even
   `R>=6`, one has a theorem excluding a marked PI off-diagonal cluster
   in `C_R(T)` using only the marked-row hypotheses, then R-510 implies
   that every twofold-mixing invertible `T` is mixing of all orders.
   Neither a uniform estimate in `R` nor a second appeal to the global
   least failed order is needed.

2. **R-699--R-713 do not presently prove that exclusion theorem.**
   No hidden lower-order-mixing hypothesis is the obstruction.  The
   missing arrows are physical extraction and soft exposure: a marked PI
   defect has not been shown to produce a nondecaying, fixed-payload,
   physically typed complete-injective response, nor has the resulting
   soft response been exposed as a mass-`1+o(1)` barycenter of
   role-factorized near-unit quadratics on actual fair address cubes.

Thus the exact answer is

```text
conditional closure at all marked even R>=6  ==>  all orders:  YES;
closure supplied by the present R-699--R-713 chain:             NO.
```

The second `NO` is not an arity or low-order failure.  It is the same
high-rank/soft-exposure gap already visible at a fixed arity.

---

## 1. What R-510 really transports

Let `lambda in C_r(T)`, `r=s+1>=3`, be a PI defect.  After translating
the row, write it as

```text
(0,p_1(m),...,p_s(m)).                                      (1.1)
```

Disintegrate `lambda(dx,dy)=mu(dx) kappa_x(dy)`.  R-510 takes two
ordinary diagonal arms of this same row and then deletes the common
anchor:

```text
rho(dy,dz)=int kappa_x(dy) kappa_x(dz) dmu(x),
r=s+1  |-->  2s=2(r-1).                                    (1.2)
```

The following points survive hostile inspection.

### 1.1 Same transformation and ordinary signed separation

For a fixed first-arm index `a_M`, every second-arm coordinate
`p_i(n)` escapes every finite set and the second arm is internally
separated.  Hence one may choose `b_M` so that

```text
min_{i,j}|p_i(b_M)-p_j(a_M)| > M                            (1.3)
```

as well as all internal gaps.  A countable determining algebra gives an
ordinary diagonal subsequence.  Only absolute gaps and invertibility are
used, so negative or interlaced signed times create no extra premise.
There is no auxiliary product system and no joining-realization
substitution: `rho` is an ordinary graph cluster of the original `T`.

### 1.2 Properness after deleting the anchor

A coordinate set in the two arms is `(I,J)`.  If it is proper, at least
one arm is incomplete.  Conditional privacy of that incomplete arm gives

```text
rho^{I,J}=mu^I tensor mu^J.                                (1.4)
```

Nonproductness is the positive conditional square

```text
int F(y)F(z) drho - (int F dmu^s)^2 = Var_mu(QF)>0.         (1.5)
```

The top Hoeffding sector contains a fixed bounded product witness
`F=prod_i f_i`, with every `f_i` centered.  The lifted witness uses the
same fixed `f_i` in both arms.  Thus payload functions do not drift with
the selected times.

### 1.3 A second lift is legitimate

The output `rho` is again a nonproduct ordinary off-diagonal cluster of
the same `T`, with every proper individual-coordinate marginal product.
It therefore satisfies the complete input of the lift, not merely a
weaker pairwise-independence statement.  Consequently

```text
3 -> 4 -> 6,                 4 -> 6,
k>=4 -> 2(k-1),                                                (1.6)
```

and every failure of multiple mixing yields a marked PI row at some even
`R>=6`.

### 1.4 What is structural, and what is not

The lift supplies a fixed arity, a literal same-`T` separated row, fixed
coordinate tests, all proper product marginals, and the usual literal
graph/face recursion.  It does **not** itself supply a nondecaying
quadratic history response, a preferred oldest cut, an honest fair
address quotient carrying the response, or rank-one exposure of a soft
coefficient tensor.

Two-arm symmetry causes no collision defect.  Exchanging the arms is
only a permutation of physical roles.  A complete-injective address mask
remains complete-injective after that permutation.  What is missing is
positive response mass on such a mask, not its combinatorial existence.

---

## 2. Does the least-order hypothesis reappear?

The initial contradiction proof may choose the global least failed order
`k` once, solely to obtain the first PI defect.  After R-510, all later
arguments must be read for one fixed marked row of arity `R`; the ambient
system may still fail at a lower order.  The audit criterion is therefore:

```text
Does the stage use only
  (i) twofold mixing,
 (ii) properness of every marginal of this marked row, and
(iii) literal graph recursion of this same row,
or does it invoke ambient mixing of every order < R?             (2.1)
```

Under that criterion, no positive conditional result in R-693 or
R-699--R-713 invokes ambient lower-order mixing.  Some introductions use
the phrase "least failed order" to explain one source of a proper-product
base row; that wording is not a proof input once a marked PI row is
given.  R-700's normative scope addendum makes this replacement explicit.

Three lexical traps were checked separately.

* R-699 opens by fixing a least failed order, but the report's positive
  content is a finite-state lemma and its main conclusion is a no-go
  stress construction.  Its use of proper-product role laws can be
  supplied verbatim by the amplified PI row; it proves no dynamical
  extraction in either formulation.
* R-693 says that a four-cell orthogonality step has only
  lower-order-product independence available.  The independence actually
  used there is productness of proper role sets of the marked row, not a
  theorem that the ambient transformation mixes at every order below the
  amplified arity.
* R-700 Lemma 4.1 assumes mixing through a finite order, but Section 4
  labels it an independent origin-side cross-check.  The main Theorem 5.1
  uses the recursive thin-moment formula instead.  The quantifier audit
  explicitly says eightfold mixing is not a premise.  The separate
  normative scope addendum replaces the introductory least-failed source
  by the exact required hypothesis: one proper-product base joining.

---

## 3. Dependency table

| Stage | Actual input used | Global least order or ambient lower-order mixing? | Same-`T` / physical status | Output and exact limitation |
|---|---|---|---|---|
| R-510 | One PI cluster in `C_r(T)` and ordinary separated graph provenance | Only once upstream to create the first PI row; not used by either lift | Literal same `T`; signed times allowed; projection after anchor deletion | Produces a marked PI row at an even `R>=6`; does not produce a history response or exposure |
| R-693 | Fixed `r>=5`, proper old slabs, a chosen physical cut/word/payload, and an injective response line | **No** | Its conditional equalities are physical if the chosen data are physical | Rematching/equality frontier; it does not extract the fixed data from the original defect, and soft equality is not a hard physical line |
| R-699 | Finite response-state compiler and proper-product role laws; opening narrative starts from a least failed order | **No** in the actual no-go/stress argument | Abstract stress laws need not be one-`T` laws | Proves finite-state compactness cannot freeze a payload; supplies no positive fixed-response theorem |
| R-700 | One marked proper-product base row, literal same-source recursion, a physically typed oldest-role Walsh pair line, complete address injectivity, and a fixed nondegenerate remote gap | **No**; the normative addendum explicitly permits any marked PI row | Literal same `T` once those inputs are present; all deletions are literal faces | Hard thin-moment terminal for `r>=5`; the typed pair line, injectivity-supported response, and fixed payload gap are premises, not conclusions |
| R-701 | Honest finite fair-cube coefficient program and its raw crossed scalar | **No** | Static exact LP; not by itself a dynamical extraction | Gives exact low-degree/soft-orbit constraints and finite obstructions; full high-density all-odd `b`-sector remains open |
| R-703 | A homogeneous quadratic on a fair cube with small Boolean defect | **No** | Static rounding theorem | Classifies/rounds a near-Boolean quadratic; raw scalar normalization does not imply its hypothesis |
| R-708 | Proper-product role law, actual fair role cubes, one physically typed rank-one quadratic correlation near one, and injective support | **No** | Physical only if the rank-one carrier and address cubes were physically exposed | Coercivity and inheritance under a pure rectangle; the barycentric rank-one exposure `(X)` is explicitly missing |
| R-709 | Fixed `r>=5`, literal recursively proper oldest slabs, every-face projectivity, fixed centered cell-Walsh typing, exposed fair address cubes, and global pair injectivity in the all-monomial branch | **No** | A genuine terminal for an actual hierarchy | Quantitative contradiction once exposure/calibration exist; it does not create them |
| R-710 | One signed bad row, an actual oldest cut, fixed scalar payload, complete-injective pair response, and `|D_d|>=epsilon` | **No** | The cut and mask are physical under the premise; finite cut-state pigeonholing is legitimate | Exact signed SVD yields a moving quadratic target and an entangled remote vector with only constant positive response; no role factorization, near-unit calibration, fair cube, or near-Booleanity |
| R-711 | A certified local fair product occurrence cube and all literal diagonal face identities | **No** | Local/static; fair disjoint slabs and literal faces must be certified separately | Gives `L2`/projective branching; the pure occurrence tensor loses `r^{-r}`, and a growing-rank positive carrier is not excluded |
| R-713 | Exact row/column graph laws plus remote-column independence | **No** | Static hard-model obstruction; independence corresponds to proper oldest slabs | Excludes the nonabelian finite-group cyclic-square stress; it does not rule out general soft high-rank coefficient laws |

The same conclusion applies to the terminal R-707 component invoked by
R-709: it uses the fixed marked-row hierarchy, not global minimality.

---

## 4. Requested typing audits

### 4.1 Same-`T` ordinary signed separation after one and two lifts

**Pass.**  The diagonal selection is ordinary, all within the original
transformation, and based on absolute gaps.  Anchor deletion is a
coordinate projection of the same graph joining.  Because the first
output is again a full PI defect, the second lift repeats verbatim.

### 4.2 Fixed payload and cut typing

**Split verdict.**

* Fixed coordinate witnesses pass through both lifts: the same bounded
  centered functions are used in duplicated roles.
* A physical oldest role can always be named in the later hierarchy, and
  finitely many cut/PQ states may be pigeonholed **after** a nondecaying
  response has been decomposed into those states.
* R-510 does not prove that the top PI defect feeds a nondecaying
  complete-injective quadratic response for one such fixed cut and
  scalar payload.  R-693/R-699 identify rather than close this extraction
  issue; R-710 begins after the needed nondecay premise.

Thus "fixed coordinate tests" must not be silently upgraded to "fixed
quadratic response payload".

### 4.3 Complete-injective mask

**Structurally passes; analytically unproved.**  At fixed `R`, the mask
is a selector on address occurrences.  Role duplication or arm exchange
does not identify two occurrences, and sufficiently separated graph
scales retain distinct physical cells.  R-708 also preserves injectivity
for a genuinely exposed pure rectangle.  What is not proved is that an
arbitrary soft barycenter has a rank-one component retaining enough mass
on the complete-injective support.

### 4.4 Proper oldest slabs and arbitrary faces

**Pass from a marked PI row.**  Every proper base marginal is product.
Literal same-row graph recursion transports this to the recursively
oldest proper slabs and to face deletions.  No statement that every
ambient order below `R` mixes is needed.  R-700 repairs the earlier
common-square ambiguity by insisting on the literal physical hierarchy.

This pass is conditional on staying in that hierarchy.  An abstract
projective array with the same formal marginals is not a substitute;
R-711 correctly keeps the fair disjoint-slab and literal-face provenance
as separate hypotheses.

### 4.5 Fair-cube quotient

**Not supplied by arity amplification.**  R-701/R-703 are exact once an
honest fair cube carrying the relevant coefficients is present.  A
nonatomic system admits fair signs, but an arbitrary fair sign need not
carry the bad response.  Nor does a general fixed bounded witness become
a cell-Walsh sign without an exposure/approximation argument that
preserves the response, faces, and injective support.  This is a physical
typing gap, not a lower-order-mixing gap.

### 4.6 Terminal use

**Pass once the missing exposure is granted.**  Every marked output has
fixed even `R>=6`, hence both numerical domain restrictions used by the
hard terminal hold:

```text
R>=5,                       4<R.                    (4.1)
```

The coefficient `R(2R-1)^R` in R-709 may be enormous, but `R` is fixed
after selecting the original bad row.  One may send the approximation
error to zero at that fixed `R`; no estimate uniform in all arities is
required.  Therefore coefficient growth does not resurrect a
least-order assumption.

R-713 is an auxiliary hard-model exclusion, not the general terminal.
It cannot replace R-708/R-709 for a diffuse high-rank carrier.

---

## 5. Exact open arrows

The current pipeline would become an all-orders proof if the following
fixed-arity arrows were closed for every marked even `R>=6`.

### B0. Origin-to-response extraction

Starting only from the nonzero top PI coefficient, derive on one literal
oldest-cut history a response of nonvanishing size with

* a fixed base scalar/cell-Walsh payload,
* complete-injective physical address support,
* all required literal face identities, and
* no substitution by an abstract stress joining.

R-510 fixes the original coordinate witness but does not prove this
quadratic-history nondecay.  R-710 is conditional on such nondecay and
therefore cannot serve as the missing origin arrow.

### B1. Soft barycentric exposure and calibration

From the raw crossed scalar or R-710's signed SVD target, expose a
mass-`1+o(1)` barycenter of role-factorized rank-one quadratic carriers
such that one carrier has response `1-o(1)`, rather than merely a fixed
positive constant.  The carrier must retain the physical cut, fixed
payload, and complete-injective support.

This is R-708's missing exposure statement `(X)`.  R-710 gives a moving
target with an entangled remote singular vector; it does not give the
factorization or near-unit normalization needed for coercivity and
near-Boolean rounding.

### B2. Honest fair-cube and face provenance

Certify that the exposed variables are finite fair address coordinates
inside the actual disjoint oldest slabs, and that every projective face
used by R-709 is a literal deletion of the same hierarchy.  Abstract
projectivity alone is insufficient.  R-711 starts after this
certification and does not manufacture it.

### B3. Growing-rank/high-density branch

Exclude a diffuse carrier in which no single rank-one term has near-unit
response.  R-701 leaves the high-density all-odd sector open; R-711's
projective energy estimate loses the occurrence factor and does not
contradict growing rank; R-713 removes only one nonabelian hard family.

These are closely related aspects of one exposure problem, but none is
equivalent to lower-order mixing.

---

## 6. Conditional closure theorem

### Proposition 6.1

Assume that for every fixed even `R>=6` there is a theorem `H_R` saying:

```text
No ordinary pairwise-separated PI defect belongs to C_R(T),            (6.1)
```

where `H_R` uses only twofold mixing, the proper-product marginals of
that marked row, and its literal same-`T` graph recursion.  Then every
twofold-mixing invertible probability-preserving transformation is
mixing of all orders.

#### Proof

If not, choose the least failed order `k>=3` and a nonproduct ordinary
cluster there.  Minimality makes it PI.  Apply R-510 once if `k>=4`, or
twice if `k=3`.  The result is a PI defect in `C_R(T)` for one fixed even
`R>=6`, still in the same transformation and with ordinary signed
separation.  This contradicts `H_R`.  The least-order hypothesis was
used only to obtain the initial PI row; it is not asserted for the
amplified row and is not required by `H_R`.  QED.

### Corollary 6.2 (status of R-699--R-713)

The hard terminal modules are compatible with Proposition 6.1 and do
not introduce a low-order blocker.  However, because B0--B3 remain open,
the present modules do not yet furnish the hypotheses `H_R`.  Therefore
one cannot currently append R-510 to R-699--R-713 and claim an
all-orders theorem.

---

## 7. Reproducible certificate

`verify_r714_arity_pipeline.py` checks, with exact rational arithmetic,

* the arity map and `3->4->6` route;
* the conditional-square lift for the model top-parity PI laws, including
  every proper marginal and two successive lifts;
* an explicit family of signed, interlaced two-arm rows with all internal
  and cross absolute gaps diverging;
* preservation of complete injectivity under the two-arm role
  permutation; and
* the fixed-arity domain conditions of the hard terminal.

The checker is a certificate for the quantitative/combinatorial portion
of this audit.  The dependency verdicts in Sections 2--5 are proof-scope
audits of the cited primary reports, not claims established by finite
enumeration.
