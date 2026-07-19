# Independent audit of R-680 random revealment

## Verdict

**ACCEPT.**  Theorem 3.1, Lemma 2.1, Corollaries 3.2--3.3, the XOR
transcript identity, the conditional heat-bath gap, the Bernoulli collision
lemma, and the two one-row compilers are correct with the conventions and
scope stated in `random_revealment_r680.md`.

No finite counterexample to the transcript-dependent canonical-omission
grouping exists: after fixing an omitted role `i`, every retained run avoids
role `i`, so membership in the retained group and its stopped output are
functions of the fixed `(-i)` block and the common seed.  The exhaustive
checker described below tests this fact directly rather than merely sampling
one decision tree.

There is no required mathematical repair.  The two optional wording
clarifications from the first audit pass have now been applied and checked:
the algorithm definition specifies the same input-independent seed law in
both experiments and an adapted stopped output, while Section 5 now states
that `1-rho^2` is the expected (equivalently, predictable total) quadratic
variation.  The latter does not confuse this value with the pathwise optional
quadratic variation `(H-rho)^2`.

The audited source versions were:

```text
3f74f2dde354cf9fc50b6f1770115c324decc6efefd9eec5481f9d4f2342cbc0  random_revealment_r680.md
580c8e27d87b16655e7cad5febfd2f0c6c129b8d4caab5470db9f83c22749c97  verify_r680_random_revealment.py
```

## 1. Theorem 3.1

### 1.1 Total-variation convention and constants

The report uses

```text
d_TV(alpha,beta) = sup_E |alpha(E)-beta(E)|
                 = (1/2)|alpha-beta|(Omega)
```

for probability measures.  With this half-norm convention:

- `|alpha h-beta h| <= d_TV(alpha,beta)` for `0<=h<=1`;
- the bound is `2 d_TV` for a general `|h|<=1` test;
- for a common sub-Markov kernel `K`,
  `(1/2)|(alpha-beta)K| <= (1/2)|alpha-beta|`;
- for bad sublaws of masses `p_B,q_B`, half their signed-measure variation is
  at most `(p_B+q_B)/2`.

These four facts give exactly the constants in (3.3).  In particular, there
is no missing factor two in either the face errors or the bad-event term.
Although the image submeasures under a sub-Markov kernel can have unequal
total mass, contraction of the full signed-measure variation, followed by
division by two, still proves (3.6).

### 1.2 An explicit killed-kernel construction

Fix `m,R,i`, and regard the signed gap word as a deterministic parameter.
For a `(-i)` block value `a` and seed `u`, simulate the algorithm one step at
a time.  Before answering a requested query, kill the simulation if its role
is `i` or its offset lies outside `[-R,R]`.  If the simulation stops before
being killed, retain it precisely when `i` is the least role absent from its
visited-role set.  Define

```text
K_i(a,E) = Pr_U(the simulation is retained and its stopped output lies in E).
```

For each `a`, this is a subprobability measure.  It is the same kernel in the
`P_m` and `Q` experiments because the decision rule, deterministic gap word,
and seed law are shared.  The actual output sublaws on the canonical group
are therefore

```text
(P_m)_(-i,R) K_i       and       Q_(-i,R) K_i.
```

This construction also resolves all of the potentially delicate cases:

- **Transcript-dependent omitted role.**  The condition that `i` is the
  least omitted role is tested only after a surviving stop.  It is a
  condition on the visited roles, hence on the same `(-i)` history.  It does
  not introduce a law-dependent mixture coefficient.
- **Row-dependent rule.**  `K_i` may depend on `m` and on the full signed gap
  word.  Data processing is applied at that same `m`, so no uniformity in the
  family of kernels is needed.
- **Shared random seed.**  Integrating the same seed distribution produces
  one kernel, rather than separate `P_m`- and `Q`-kernels.  Revealing or
  hiding the seed in the reported transcript is only a postprocessing issue.
- **Repeated queries.**  The fixed block supplies the same answer every time
  a coordinate is repeated.  Repetitions change the transcript but do not
  enlarge its input sigma-field.
- **Almost-sure but unbounded depth.**  “Stop at depth `n` and survive” is
  measurable for each finite `n`; the retained event and output are obtained
  from a countable disjoint union over `n`.  On block/seed pairs for which
  the killed simulation runs forever, assign zero kernel mass.  Almost-sure
  stopping under `P_m` and `Q` ensures that this loses no actual output mass.
- **Arbitrary standard-Borel output.**  Each retained finite-depth output map
  is measurable, and the countable union defines a subprobability kernel.
  The finite block domain makes the remaining kernel measurability immediate.

The good paths form the disjoint union of the `r` canonical groups, and the
remaining paths form the bad group.  Applying sub-Markov contraction once to
each canonical group and the elementary mass bound once to the bad group
proves

```text
d_TV(P_m^Z,Q^Z)
 <= (P_m(B_mR)+Q(B_mR))/2 + sum_i delta_(m,-i)(R).
```

The same proof applies to the complete finite transcript because its query
indices, answers, and stopping depth are all produced by the simulation.

### 1.3 Why transcript-dependent omission cannot falsify the sum

A putative counterexample would need two full inputs with the same `(-i)`
radius-`R` block for which exactly one run belongs to the canonical `i`
group, or for which both belong but have different retained outputs.  This
cannot occur.  Until a query of role `i` or an out-of-radius coordinate, both
runs have identical histories and make identical decisions.  If such a
forbidden query is requested, both are killed.  If neither is requested,
both stop with the same visited-role set and output.  Thus the canonical
group is exactly one sub-Markov image of the maximal `(-i)` face.

Different canonical groups can have signed output discrepancies with
different supports and signs, so a maximum of the face errors is not
justified.  The triangle inequality gives the displayed `sum_i`.  Conversely,
there is no leaf-count, coalition-count, or seed-count factor because all
leaves with the same canonical omitted role have already been combined into
one kernel.

## 2. Lemma 2.1 and its quantifiers

Let `S` be fixed with `|S|<=s` and let `R` be fixed.  The block observable

```text
B_R(x) = (P(T^u x))_|u|<=R
```

is one fixed finite-valued measurable function.  For each `i in S`, a block
atom is one fixed measurable set of the original system, even though it is
an intersection of `2R+1` shifted partition atoms.  Hence mixing of arity
`|S|`, applied along the subrow `(t_(i,m))_(i in S)`, gives convergence of
every block rectangle.  The subrow remains pairwise separated for arbitrary
signs and arbitrary chronological order.  A common translation is harmless
by invariance, so no role must be normalized to zero or placed first.

There are finitely many block rectangles.  Summing their absolute errors
gives total-variation convergence and, consequently, uniformity over every
test or decision rule on those fixed blocks, even when the test depends on
`m`.  The rule need not converge.  What must remain fixed is the input radius
`R`; no claim is made for `R=R_m`.

At a least failed arity `r`, the induction hypothesis is precisely mixing at
each arity `1,...,r-1`, along every arbitrary signed pairwise-separated row
and for every fixed collection of measurable sets.  It therefore applies to
every proper role set and, in particular, all `r` maximal faces `-i`.  The
lemma imports neither a rate nor order-`r` mixing.

## 3. Corollaries 3.2 and 3.3

For fixed `R`, Lemma 2.1 sends the finite sum of face errors in (3.3) to zero.
If the output TV has liminf at least `epsilon`, rearrangement gives

```text
liminf_m [P_m(B_mR)+Q(B_mR)] >= 2 epsilon.
```

Since `B_mR` is contained in the union of the full-role event and the
radius-tail event, subtracting the vanishing full-role probabilities yields
(3.10).  This is only a non-tightness statement and gives no comparison with
the row gaps.

For Corollary 3.3 the order is exactly:

1. fix `R`;
2. take `limsup` in `m`, using fixed-radius face convergence and (3.9);
3. send `R` to infinity using the explicit uniform-tail estimate (3.11).

No moving block is passed through qualitative mixing.  The constants for
bounded outputs also agree with the TV convention: expectation difference
`rho` implies TV at least `rho` for a `[0,1]` output and at least `rho/2` for
a `[-1,1]` output.

The fixed-atom extraction in Section 4 is valid.  If one face TV remains at
least `eta`, its finite block table has `L1` discrepancy at least `2 eta`.
Among at most

```text
N_R = |A|^((2R+1)(r-1))
```

atoms, one has discrepancy at least `2 eta/N_R`.  Finiteness first freezes an
omitted role and then an atom along a subsequence.  That atom is a rectangle
of fixed block events on a fixed proper role set, so ordinary lower-order
mixing forbids the discrepancy.  Zero-probability block words only reduce
the true number of atoms and cause no problem.

## 4. XOR transcript and heat-bath calculations

For

```text
P_rho(x) = 2^-r (1+rho H(x)),   H(x)=product_i x_i,
```

every proper marginal is the fair product law and
`d_TV(P_rho,Q)=|rho|/2`.  Conditional on the external seed, every proper
stopped transcript is a proper-role cylinder, so its likelihood is one.  A
full transcript determines `H` and has likelihood `1+rho H`.  Therefore

```text
E_Q[L-1 | transcript] = 1_F rho H
```

and

```text
d_TV(P_rho^transcript,Q^transcript)
    = (|rho|/2) Q(F).
```

For a fixed role `i`, the event that it is the last newly queried role is
decided when the algorithm first requests `i`, before seeing its answer.  It
is measurable in the other roles and the seed, so it has the same probability
under `P_rho` and `Q`.  Summing these disjoint events proves
`P_rho(F)=Q(F)`.  This remains valid with repeats, arbitrary adaptive order,
randomized seeds, `r=3`, and the hard endpoints `rho=+/-1`.

For the conditional heat-bath projections,

```text
E_i chi_S = rho chi_(S^c)   if i in S,
E_i chi_S = chi_S           if i notin S.
```

Under `P_rho`, two Walsh characters have nonzero inner product only when
their index sets agree or are complementary.  Thus the two-dimensional
complementary-pair subspaces are mutually orthogonal; within a pair the Gram
matrix is `[[1,rho],[rho,1]]`.  On the pair with `|S|=s`, the Laplacian matrix
has trace `r` and determinant `(1-rho^2)s(r-s)`, giving

```text
z^2-rz+(1-rho^2)s(r-s).
```

The lower root is smallest at `s=1` or `r-1`, hence

```text
lambda_r(rho)
 = [r-sqrt((r-2)^2+4(r-1)rho^2)]/2.
```

It equals one at `rho=0`, is strictly between zero and one for
`0<|rho|<1`, and tends to zero at the hard endpoints.  At `|rho|=1`, every
coordinate is a function of the other `r-1` coordinates on the support, so
each conditional projection is the identity and the actual heat-bath
generator is zero.  This explains why the algebraic two-vector matrix has a
spurious positive direction at the endpoint: the Gram matrix is then
singular and that direction is a null function.

The example `f=X_1` has variance one and Dirichlet energy `1-rho^2`, so the
unit product Efron--Stein constant fails for every nonzero interior `rho`.

## 5. Bernoulli collision and the compilers

Before the first cross-role physical-address collision, the common-source
Bernoulli experiment and the independent-role experiment expose the same
number of fresh iid symbols.  Coupling each newly exposed symbol, while
caching repetitions within a role, keeps their histories and adaptive next
queries identical.  The first collision decision is predictable from that
common history.  The coupling inequality therefore gives (7.3), and

```text
d_i+u=d_j+v  =>  |d_i-d_j| <= |u|+|v|
```

gives (7.4).  For a general discrete base law, a colliding equality test is
constant one under the common source and is one with probability
`sum_a p(a)^2` under independent roles, so its output TV is exactly
`1-sum_a p(a)^2`.

The typed Bernoulli compiler is correct for arbitrary distinct signed roots:
reader `i` at relative address `-d_i`, translated by `d_i`, reads lane `i` of
site zero.  All lanes at that site have the prescribed joint law.  The
readers depend on the one chosen tuple, and the report explicitly disclaims
a single fixed reader family for an escaping row.

For the homogeneous compiler, normalizing the signed shape to
`0=d_1<...<d_r=K` is harmless.  Each de Bruijn edge has probability

```text
(1/2)(1+rho z product_(d in D\{K}) x_d).
```

For `0<|rho|<1` both append choices are positive.  Summing the two predecessor
symbols cancels the interaction through the `d=0` factor, proving stationarity
of the uniform `K`-block law.  Appending any target word reaches its state in
exactly `K` positive steps, so the state chain is primitive.  Summing unused
old-block coordinates gives exactly the soft-parity selected law.  The
transition floor is `(1-|rho|)/2`.  At `|rho|=1` the floor is zero, which is
why Proposition 8.2 correctly excludes those endpoints.  A primitive finite
Markov shift is all-orders mixing, so this use is independent of the open
Rokhlin implication.

## 6. Registry overlap and circularity

Only the families cited in Sections 11--12 were compared.

- **R-102 and R-393** already contain exact proper-product/full-reveal and
  stochastic-localization obstructions.  R-680 correctly treats its XOR
  calculation as overlap.  Its additional registered content is the robust
  fixed-radius TV estimate for approximate faces, auxiliary orbit-name
  queries, and arbitrary row-dependent stopped trees.
- **R-648 and R-650** allocate terminal quadratic energy or transport it by
  priorities/Palm mass transport.  They do not contain the canonical-omission
  submeasure contraction, and R-680 does not claim their allocation or
  transport results as new.  Proposition 8.2 is correctly identified as the
  binary case of R-648's primitive compiler.
- **R-677** is a Hellinger-jump duplicate/no-go.  R-680 uses no Hellinger
  budget, so there is no circular dependence.
- **R-624 and R-670** isolate moving readers and norm-precompact reader
  hulls.  R-680 assumes or concludes only radius tightness/non-tightness; it
  does not derive the compactness needed to solve the target.
- **R-678** is the separate active ordered-gap crossing/Palm branch.  The
  signed gap word in R-680 is deterministic side information to a query
  rule; no crossing-flux identity is imported.
- **R-036 and R-214** amplify through empirical or hypergraph replicas and
  encounter directing-kernel or likelihood-mass escape.  R-680 uses neither
  amplification nor a claim that an independent branch retains the defect.
- **R-398** already supplies Eulerian/de Bruijn and primitive finite-diagram
  stresses.  R-680 properly labels its scalar Markov compiler as overlap and
  counts the stopping estimate, not the compiler, as new.
- **R-660** proves fixed-presentation finite-state order descent and isolates
  the span-uniform bridge assertion.  A fixed-radius revealment experiment is
  compatible with that boundary; R-680 leaves growing radius unresolved.

Theorem 3.1 is not circular: its proof is finite-experiment data processing.
Its least-order application invokes only fixed-radius proper-face convergence.
The defect-selective, proper-stop, uniformly tight algorithm asserted in
Section 10 is explicitly unproved and target-sufficient.  No part of the
proof of Theorem 3.1 assumes that assertion or order-`r` mixing.

Within these cited registry scopes, the canonical-omission stopped-output
bound and its exact radius-escape consequence are a narrow nonduplicate
increment.  They do not solve the all-orders problem.

## 7. Independent checker

`verify_audit_r680_revealment.py` adds the following exact tests:

1. all **244** deterministic binary no-repeat decision-tree topologies on
   three roles;
2. for every topology, all **1,296** ordered pairs from the denominator-two
   probability grid, checking (3.3) after clearing denominators;
3. all **59,536** ordered pairs of those trees with a hidden external seed of
   weights `1/3,2/3`, checking the randomized bound and sub-Markov column
   masses;
4. **65,536** finite configurations of an offset-query tree with repeated
   queries and out-of-radius killing, checking that every retained canonical
   group factors through its maximal face;
5. all 244 trees at `r=3` for `rho=-1,-2/5,0,2/5,1`, giving **1,220** exact
   XOR transcript/endpoint tests;
6. the heat-bath characteristic polynomial for `r=3,4,6`, including
   `rho=0` and both hard endpoints;
7. **62** primitive Markov shape/sign cases through memory five, plus the
   excluded hard-endpoint transition floor;
8. an adaptive repeated-query Bernoulli collision, the general alphabet
   equality formula, and arbitrary-signed typed address placement.

Run:

```text
python3 verify_r680_random_revealment.py
python3 verify_audit_r680_revealment.py
python3 -m py_compile verify_r680_random_revealment.py verify_audit_r680_revealment.py
```

All checks pass.
