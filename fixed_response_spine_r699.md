# R-699: fixed-response extraction, diffuse spines, and orthogonal payload escape

## 0. Verdict

Fix a least failed order `r>=3` and retain the literal arbitrary signed row
quantifier

```text
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

This note does **not** extract the persistent fixed `P/Q` response required
in R-693 (6.2), and it does not prove or disprove the universal multiple
mixing implication.  It gives an exact negative answer to the proposed
finite-state/spine compactness shortcut.

There are three conclusions.

1. A positive projectively consistent law on a finite history alphabet can
   have aggregate response one at every depth and still have no atom and no
   cyclic spine.  Even a hard scalar equality aligns phases; it does not
   make the transition law deterministic.  Stationarity and zero entropy do
   not repair this: an invariant atom is periodic, but zero-entropy Sturmian
   measures are nonatomic.

2. More strongly, for every `r>=3` and all sufficiently large physical
   address depths there is a finite **positive proper-product Markov
   cochannel** on iid fair cell signs.  Its coefficient tensor on a complete
   bipartite family of honest pair payloads `h_u h_v`, with the same fixed
   `h(x)=x` in every cell, is flat, nonnegative, and rank one.  The
   cochannel has a hard unit sign (carried by a moving majority payload),
   while the pair compression obeys the one-matrix contraction budget.  Its
   complete injective history aggregate, with the exact R-499 normalization
   `N_d^(-r)`, is bounded below by

   ```text
   2^(-(2r+2)),                                        (0.2)
   ```

   while every individual coefficient tends to zero.  There is no signed
   cancellation.  Putting the stages in orthogonal payload blocks makes
   every fixed payload projection tend to zero even if an external finite
   bookkeeping state is forced to alternate periodically `P,Q,P,Q,...`.

3. Consequently, the missing implication is not supplied by exponential
   history counting, the one-matrix Hilbert--Schmidt budget, positivity,
   hard equality, finite-state recurrence, invariant occupation measures,
   Banach limits, or entropy zero.  A valid extraction theorem needs a new
   origin-sensitive localization statement: a fixed finite payload algebra,
   uniform integrability/tightness of the response-weighted payload laws, or
   an equally strong common compact response functional.  Literal one-`T`
   graph chronology is the only relevant registered hypothesis not modeled
   by the compiler below.

The compiler is an implication stress, not a mixing dynamical counterexample.
It has no claimed realization as the ordered off-diagonal hierarchy of one
fixed transformation and one fixed bad row.

---

## 1. What has to be extracted

At depth `d`, the physical quadratic endpoint has

```text
W_d=[r]^d,                  N_d=|W_d|=r^d,
E_d=binom(W_d,2),           M_d=binom(N_d,2).          (1.1)
```

After orientation, a complete history is an injective map

```text
phi: [r] times {0,1} -> W_d.                           (1.2)
```

The two occurrences of role `i` give an edge `e_i(phi) in E_d`.  For one
physical pair cochannel, all scalar coefficients are entries of one
contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),              (1.3)
```

and hence

```text
sum_(e_0,...,e_(r-1))|c_d(e_0,...,e_(r-1))|^2
 <=M_d.                                                (1.4)
```

The signed endpoint response has the exact normalization

```text
D_d=N_d^(-r) sum_(phi injective)c_d(e(phi)).           (1.5)
```

R-499 closes every history family whose support entropy is sufficiently
below the full `2r`-occurrence address entropy.  R-502 gives a strict loss
for one aligned exposed transverse layer.  What is not proved is the
following localization:

```text
nonzero limsup |D_d|
   => one fixed cut/state/rematching word and one fixed payload family
      carry a nonzero normalized response along one subsequence.       (1.6)
```

The matching/equality state is finite.  The coefficient tensor, payload
space, and injective selector are not.  The examples below separate those
two facts exactly.

The distinction is independent of signs in (0.1).  Sorting or translating
one signed row changes neither `W_d`, the injective map (1.2), nor the
normalization (1.5).  The registered physical use of this hierarchy starts
at `r>=5`; the algebraic obstruction below is valid for every `r>=3`.

---

## 2. Positive spine compactness does not give a cycle

### Proposition 2.1 (the fair branching spine)

Let `A` be a finite alphabet of size `q>=2`.  Give every word
`h in A^d` weight

```text
w_d(h)=q^(-d)                                          (2.1)
```

and hard terminal response `R_d(h)=1`.  Then

```text
sum_(h in A^d)w_d(h)R_d(h)=1,                          (2.2)
max_h w_d(h)=q^(-d)->0.                                (2.3)
```

The weights are exactly projectively consistent and define the fair
Bernoulli law on `A^N`.  It is positive, stationary after the usual
two-sided extension, ergodic, and has entropy `log q`.  Every individual
infinite path has mass zero.  In particular every periodic path has mass
zero, even though every leaf response in (2.2) is already hard.

This is a one-state Markov example: the automaton state may be taken to be
a single recurrent state, with `q` labeled self-loops.  Thus recurrence of
the finite state gives no atomic labeled cycle.

### Proposition 2.2 (what a martingale path argument really proves)

Suppose a rooted finite-branching tree carries numbers `z_v` with
`|z_v|<=1` and positive transition probabilities `p(v,a)` such that

```text
z_v=sum_a p(v,a)z_(va).                                (2.4)
```

If `|z_v|>=epsilon`, at least one child satisfies
`|z_(va)|>=epsilon`; recursion selects an infinite path with this scalar
lower bound.  If `|z_v|=1`, then every positive-probability child has

```text
z_(va)=z_v.                                            (2.5)
```

Equation (2.5) is only equality in the triangle inequality.  It aligns the
scalar phases and leaves the transition law free to branch.  Proposition
2.1 has `z_v=1` at every node and is still nonatomic.  Therefore even the
strongest hard scalar martingale equality gives a path, not a positive-mass
path, a periodic path, a fixed payload, or a fixed rematching tensor.

For signed transition weights, (2.4) does not even give the positive path
selection without a total-variation loss.  The positive example already
shows that cancellation is not the first obstruction.

### Proposition 2.3 (atoms, cycles, and entropy)

Let `sigma` be an invariant probability for the invertible two-sided shift
on a finite alphabet.  If `sigma({x})>0`, then `x` is periodic.  Indeed all
points on the shift orbit of `x` have the same atom mass; an infinite orbit
would have infinite total mass.  Thus the atomic part is a countable sum of
periodic-orbit measures.

The converse implication needed by a cycle proof is false under entropy
zero.  Coding an irrational circle rotation by the standard two-interval
Sturmian partition gives an invariant ergodic zero-entropy measure which is
nonatomic and has no periodic atom.  Hence neither invariant occupation nor
zero entropy forces the atomic/cyclic spine needed for a repeated `P/Q`
word.  One needs actual atomic mass or an equivalent deterministic finite
recurrent class.

---

## 3. A positive hard flat-payload compiler

The preceding tree is deliberately abstract.  We now impose the exact
one-matrix budget (1.4), positivity, all proper-role product marginals, a
hard Markov equality, and the honest physical pair form `h_u h_v` for one
fixed fair sign `h`.

### 3.1 A flat majority pair projection

Let `L>=3` be odd.  On `L` independent fair signs `(X_u)_(u in U)`, put

```text
M_U=sign(sum_(u in U)X_u).                             (3.1)
```

There are no ties.  The sign is centered and, for every `u in U`,

```text
a_L=E[M_U X_u]
   =2^(-(L-1)) binom(L-1,(L-1)/2).                    (3.2)
```

Indeed `X_u` can affect the majority precisely when the other `L-1` signs
tie.  On a disjoint second block `V` of `L` fair signs define `M_V` in the
same way and put

```text
A=M_U M_V.                                            (3.3)
```

Then `A` is a centered unit sign and, for every cross edge
`e={u,v}`, `u in U`, `v in V`,

```text
E[A X_u X_v]=a_L^2.                                   (3.4)
```

The cross-edge products `(X_uX_v)_(u,v)` are orthonormal honest pair
payloads in the iid cell algebra.  Bessel's inequality gives

```text
b_L:=L a_L^2<=1.                                      (3.5)
```

The central-binomial Wallis bounds give

```text
1/2<b_L<1,                 b_L->2/pi.                 (3.6)
```

For the lower bound it is enough to use, with `L=2n+1`,

```text
binom(2n,n)/4^n >=1/(2sqrt(n)),
b_L>=L/[2(L-1)]>1/2.                                  (3.7)
```

### 3.2 The proper-product hard law

For each role `i<r`, take an independent iid fair cell array containing
the two blocks `U,V`, and form its sign `A_i` from (3.3).  Under the
reference product cell law `mu^r`, define

```text
d lambda_L/d mu^r=1+product_(i=0)^(r-1)A_i.            (3.8)
```

The density is zero or two, so this is a positive probability law.  If any
role is integrated out, the second term vanishes because `E A_i=0`.
Consequently every proper role marginal is exactly the corresponding iid
cell product law.

Moreover, `lambda_L` is supported on

```text
product_i A_i=1,
A_0=product_(i=1)^(r-1)A_i                 a.s.        (3.9)
```

Thus the target-to-remote conditional expectation is hard on the moving
majority sign `A_0`.  For every choice of cross edges
`e_i={u_i,v_i}`, equations (3.4) and (3.8) give the exact pair coefficient

```text
E_lambda product_(i<r)(X_(i,u_i)X_(i,v_i))
 =a_L^(2r).                                           (3.10)
```

Put `M=L^2`.  On the `M` cross-edge pair modes, the scalar cochannel matrix
has `M^r` equal positive entries `a_L^(2r)`.  It is rank one.  Its only
singular value and its Hilbert--Schmidt norm are both

```text
a_L^(2r)sqrt(M^r)=(L a_L^2)^r=b_L^r<=1.               (3.11)
```

Equivalently, the normalized flat pair direction

```text
v_L=L^(-1)sum_(u in U,v in V)X_uX_v,
||v_L||_2=1                                           (3.11a)
```

satisfies

```text
Proj_pair(A)=b_L v_L,
B_L v_L=b_L^r v_L^(tensor(r-1)).                      (3.11b)
```

The conditional expectation is a positive unital Markov operator.  By
symmetry, the same calculation holds for every physical cut which chooses
one of the original `r` roles as target and the remaining roles as remote;
all these pair compressions are contractions.  The hard unit line (3.9)
lives in the full majority algebra; its pair projection (3.11) is a strict
soft line.  No occurrence realignment or simultaneous `P/Q` face square is
inferred.

### 3.3 Exact injective physical normalization

Take `W_d=[r]^d`, `N=N_d=r^d`, and let `L` be the largest odd integer at
most `N/2`.  For large `N`,

```text
N/4<L<=N/2.                                           (3.12)
```

Choose disjoint vertex sets `U,V subset W_d`, each of size `L`, and use the
complete bipartite pair family

```text
E'_d={{u,v}:u in U, v in V},            |E'_d|=L^2=M. (3.13)
```

Use one fair cell sign at each vertex, so the pair mode indexed by
`{u,v}` is literally the fixed payload `h_u h_v=X_uX_v`.  An ordered
`r`-tuple of edges in `E'_d` is vertex-disjoint exactly when its `U`
endpoints and its `V` endpoints are separately distinct.  Hence

```text
J_d=(L)_r^2                                             (3.14)
```

unordered-within-edge, ordered-by-role tuples contribute, and there are
`2^rJ_d` oriented occurrence maps.

If a pair is not a cross edge in (3.13), its correlation with `A` is zero:
an outside cell is independent and centered, while a pair contained in one
majority block leaves the other centered majority factor.  Hence a top
coefficient vanishes whenever any role edge lies outside `E'_d`.  Formula
(3.15) is therefore the value after applying the **complete** injective
selector to the whole pair table, not a favorable sub-sum obtained by
discarding other nonzero terms.

All these histories have the same positive coefficient `a_L^(2r)`.  Their
exact normalized aggregate is

```text
D_d=N^(-r)2^r(L)_r^2 a_L^(2r)
   =(2L/N)^r b_L^r [(L)_r/L^r]^2.                      (3.15)
```

If `L>=r(r-1)`, then

```text
(L)_r/L^r
 =product_(k=0)^(r-1)(1-k/L)
 >=1-r(r-1)/(2L)
 >=1/2.                                                (3.16)
```

Together with `2L/N>1/2` for all sufficiently large `N` and (3.6), this
gives the uniform persistent bound

```text
D_d>2^(-r)2^(-r)/4=2^(-(2r+2)).                        (3.17)
```

In fact the central-binomial asymptotic gives

```text
D_d->(2/pi)^r.                                        (3.18)
```

On the other hand every displayed scalar coefficient satisfies

```text
a_L^(2r)~[2/(pi L)]^r->0.                             (3.19)
```

The number `2^r(L)_r^2` of contributing histories is of order `N^(2r)`.
Equations (3.11), (3.15), and (3.19) simultaneously verify:

```text
full-entropy support and the exact N_d^(-r) normalization;
one contraction and one Hilbert--Schmidt budget;
positive proper-product origin on iid physical cells;
one fixed cell payload h(x)=x in every pair;
a hard norm-one majority phase and a soft pair projection;
no cancellation and a nonzero aggregate;
zero contribution from every fixed scalar pair coefficient.            (3.20)
```

Thus the R-499 budget rejects the old flat field on the much smaller
all-two alphabet, but it does not by itself reject a positive flat field on
a full-entropy exceptional sector.

### 3.4 Orthogonal payload escape defeats finite-state recurrence

Take the product over stages `d` of the finite laws (3.8), using independent
cell blocks.  This gives one positive proper-product joining of `r` copies
of one product marginal.  Let `A_(i,d)` be the hard majority sign in role
`i` at stage `d`.  Then

```text
C A_(0,d)=product_(i=1)^(r-1)A_(i,d),
||C A_(0,d)||_2=1,                                    (3.21)
```

and both `(A_(0,d))_d` and the corresponding flat pair directions
`(v_(0,d))_d` are orthonormal sequences.  Bessel's inequality gives, for
every fixed payload `g in L_2`,

```text
<g,A_(0,d)> ->0,              <g,v_(0,d)> ->0.        (3.22)
```

The same holds for the remote hard products.  The depth-`d` injective
selector in Section 3.3 sees only pair modes from the `d`-th independent
cell block.  Therefore no fixed finite payload algebra carries a positive
fraction of (3.15), although a hard line exists at every stage.

One may tag the stages deterministically by

```text
P,Q,P,Q,...                                            (3.23)
```

without changing any probability or coefficient formula.  The bookkeeping
automaton then has the desired two-cycle exactly, but its majority payload is
`A_(.,d)` and escapes orthogonally.  Conversely, iid `P/Q` tags give the
nonatomic Bernoulli spine of Section 2.  These variants separate the two
failed inferences:

```text
finite-state recurrence does not freeze the payload;
positive payload compactness does not create an atomic labeled cycle.  (3.24)
```

The tags in (3.23) are finite-state bookkeeping only.  They do **not**
construct two literal occurrence matchings on one cell square, compatibility
of the same coefficient table under `P` and `Q`, or the forward/adjoint face
maps required in R-693/R-696.

Weak compactness is not enough.  The rank-one selected operators

```text
K_d=|product_(i>0)A_(i,d)><A_(0,d)|                  (3.25)
```

have norm one and converge to zero in the weak operator topology.  Norm
equality on moving vectors is not preserved by that weak limit.

---

## 4. Exact extraction lemmas and their missing hypotheses

The stresses above do not say that extraction is impossible from literal
one-`T` origin.  They identify what an origin theorem must add.

### Lemma 4.1 (fixed finite payload localization is sufficient)

Let the finite cut/state set be `S`, let `H` be a Hilbert payload space, and
let `P_k` be increasing finite-rank projections converging strongly to the
identity.  Suppose a sequence of bounded coefficient tensors `K_d` has
responses decomposed over `S`, and for some `epsilon>0` there are fixed
`s in S` and `k` such that the response of the `P_k`-compressed `s`-sector
has modulus at least `epsilon` for infinitely many `d`.  Then finite-
dimensional compactness gives a subsequence and one fixed limiting tensor
with response at least `epsilon`.

This is the legitimate finite-state pigeonhole argument.  Its hypothesis is
already the missing localization.  In the compiler, every fixed `P_k`
captures asymptotically zero response by (3.22).

### Lemma 4.2 (uniform integrability/tightness is sufficient)

Let `T` be a countable payload transcript space with finite exhaustion
`K_k`, let `theta_d` be uniformly variation-bounded response charges, and
let `b:T->[ -1,1 ]` be the fixed terminal response.  If

```text
limsup_d |sum_t b(t)theta_d(t)|>=epsilon               (4.1)
```

and

```text
lim_(k->infinity) sup_d
 sum_(t notin K_k)|b(t)theta_d(t)|=0,                  (4.2)
```

then one fixed finite `K_k` carries response at least `epsilon/2` along a
subsequence.  Since `K_k` is finite, one fixed transcript satisfies the
quantitative bound

```text
limsup_d |b(t)theta_d({t})|>=epsilon/[2|K_k|]           (4.3)
```

along a further subsequence.  This is precisely the response-weighted
tightness/uniform-integrability aperture isolated in R-686.

Bounded variation alone does not imply (4.2).  Section 3 gives a positive
Hilbert version: unit response escapes through mutually orthogonal flat
payload blocks.

### Lemma 4.3 (a fixed continuous response survives path compactness)

Let `X=A^N` with finite `A`, let `sigma_d` be bounded signed measures, and
suppose `sigma_d` converges weak-* to `sigma`.  If one **fixed** continuous
function `F in C(X)` satisfies

```text
int F d sigma_d ->rho!=0,                              (4.4)
```

then a finite cylinder approximation to `F` has nonzero response along a
subsequence.  This is ordinary compactness.

It does not apply when the response functions `F_d` themselves move to
finer cylinders or orthogonal payload blocks.  The injective selector and
coefficient tensor in (1.5) are depth dependent; constructing one fixed
continuous `F` which retains their response is another formulation of the
missing theorem.

Even under (4.4), compactness yields a cylinder witness, not a periodic
atom.  The latter still requires atomic mass or deterministic recurrence as
in Proposition 2.3.

### Lemma 4.4 (the exact entropy/atomic hypothesis which does give a cycle)

Suppose, after the fixed-payload localization above, that the spine is a
stationary first-order Markov chain on one fixed finite state-payload set
`S`.  If its entropy rate is zero, then

```text
0=h=H(X_1|X_0)=sum_(s in S)pi(s)H(P(s,.)),             (4.5)
```

so every row `P(s,.)` with `pi(s)>0` is a point mass.  The stationary
support is consequently a finite union of deterministic cycles.  For any
fixed bounded response `F:S->C`,

```text
|sum_s pi(s)F(s)|>=epsilon                             (4.6)
```

implies that one of those cycles has orbit-average response of modulus at
least `epsilon`: the left side is a convex combination of the cycle
averages.  This gives a fixed cyclic spine with no loss in `epsilon`.

More generally, a positive atom of a two-sided stationary spine already
gives a periodic orbit by Proposition 2.3.  If only total atomic mass
`alpha>0` is known, at least one periodic orbit has positive mass, but no
uniform lower bound for one orbit follows without a bound on the number of
atoms.  The zero-entropy conclusion is valid here only because the chain is
Markov on a **fixed finite state-payload alphabet**.  Sturmian measures show
that zero entropy without that finite Markov hypothesis gives no atom.

---

## 5. Banach limits and invariant occupation measures

A Banach limit can make the depth-indexed occupation law stationary, but it
does not improve the preceding ledger.

* Applied to the fair tree, it returns the nonatomic Bernoulli occupation
  law.  Invariance does not create an atom.
* Applied to the orthogonal payload blocks, every fixed matrix coefficient
  has ordinary limit zero, so every Banach limit also returns zero on that
  fixed coefficient.  The norm-one response survives only when paired with
  the moving selector.
* For signed response laws, a Banach limit may additionally cancel a fixed
  alternating coefficient; total-variation occupation does not determine
  signed atomic response.  R-686 gives the exact Yosida--Hewitt formula.

Thus invariant occupation is useful only after a fixed response observable
has been constructed.  Using the moving selector to define that observable
would simply restate (1.6).

---

## 6. Scope against the actual dynamical problem

The positive compiler deliberately satisfies more than a bare Hilbert
counterfield:

```text
positivity and an explicit finite probability algebra;
all proper role marginals exactly product;
a genuine conditional-expectation cochannel;
a unit multiplicative-domain sign;
one-matrix operator and Hilbert--Schmidt bounds;
the exact injective selector and N_d^(-r) normalization;
all coefficients of the selected aggregate nonnegative.               (6.1)
```

It deliberately does **not** assert:

```text
that the stage laws are off-diagonal limits of powers of one fixed T;
that the depth-d selectors arise from one ordered nested row hierarchy;
that one common P/Q face square or every occurrence realignment exists;
that the stage-dependent cell blocks are translates of one fixed bounded
base reader (the local sign h is fixed, but the selected product coordinate
changes with d);
that the compiler is a persistent bad row of a mixing transformation.  (6.2)
```

Therefore it is not a counterexample to multiple mixing and cannot reject
an origin-sensitive extraction theorem.  It does reject every proof of
(1.6) which uses only finite matching recurrence, support compactness,
positivity, hard equality, entropy, and the registered one-matrix budgets.

The earliest remaining arrow can now be stated sharply.

> **Origin-localization frontier.**  Starting from one fixed arbitrary
> signed pairwise-separated bad row of one fixed transformation, prove that
> the response-weighted changing-rematching tensors are uniformly localized
> in one fixed finite payload algebra (or against one fixed compact response
> functional), while retaining the complete injective selector and one
> subsequence.  Only after this step may finite cut pigeonhole, P/Q cycle
> analysis, or the R-693/R-697 hard endpoint be applied.

No registered theorem proves this localization.  The construction above
shows why a claim based merely on a martingale spine, a finite-state
occupation measure, an entropy-zero assertion, or a weakly convergent unit
ball is invalid.

---

## 7. Checker and status

The exact checker

```text
verify_r699_fixed_response_spine.py                    (7.1)
```

verifies the majority Fourier formula, positivity and proper marginals in a
finite exhaustive instance, the literal pair coefficients, the
flat rank-one norm, the exact disjoint-edge count and normalized response
formula, the uniform lower bound, coefficient escape, and the nonatomic
finite-tree weights.

**R-699 status.**  Completed as an exact extraction no-go and frontier
lemma.  It supplies no universal mixing proof and no dynamical
counterexample.  The first unsupported implication remains an
origin-sensitive fixed-payload localization from one actual bad row.
