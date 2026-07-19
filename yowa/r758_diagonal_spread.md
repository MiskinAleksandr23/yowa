# R-758: origin-critical protected trace and the exact no-spread selector

## 0. Verdict

There is one useful origin theorem which was being carried as an assumption
in the R-756/R-757 protected-reader route.  Let

```text
R=2t>=6,             W_d=[R]^d,             N=R^d,
E_d=binom(W_d,2),    M=|E_d|,
```

and let

```text
G_d(bold e,bold f)
 =<K_d v_(bold e),K_d v_(bold f)>,
bold e,bold f in E_d^t,                              (0.1)
```

be the **actual** protected R-519 arm Gram of one completed literal
hierarchy.  Assume its role-pair payloads are fixed bounded finite
polarized/projective pure two-cell payloads, or range in one bounded finite
cell-projective class of R-733.  (No arbitrary bounded pure two-cell kernel
outside such a projective class is asserted.)
Then its full collision-permitting diagonal trace obeys

```text
A_(d,pair):=sum_(bold e in E_d^t)G_d(bold e,bold e)
             <=C M^(t/2).                            (0.2)
```

The proof is short but genuinely origin-sensitive.  A Gram diagonal
duplicates each of the `t` arm edges in the two protected arms, so its
`R=2t` physical role edges use at most `R` source words.  R-478 bounds each
such source-incidence aggregate.  The only apparently dangerous
one-full-degree case gains an extra `sqrt(N)` in the generic R-478 bound,
but the protected duplicate-arm form then forces

```text
v<=t+1,
```

and the raw exponent is still at most `N^t`.  Positivity of every Gram
diagonal removes any cancellation issue.  This proves (0.2) uniformly in
the R-733 class.  On the internally injective arm catalogue the already
stronger R-519 axis-line estimate gives

```text
A_(d,pair)^arm-inj<=C dN.                            (0.3)
```

Thus the critical trace upper premise in the global-reader formula of
R-756 and in R-757 collision retention is no longer an independent gate
once actual bounded finite-projective-payload R-519 provenance is present.
This theorem does
**not** produce the reader or a positive normalized pair flat.

The lower/spread direction remains open, and an exact stress shows why
ordinary convergence rates cannot prove it.  In a finite proper-face
conditional Markov model, reveal `L=floor(sqrt(M))` all-role equal-label
parities.  Then the full deleted square has every proper role face exactly
product, while

```text
A_(d,all)=L,        A_(d,pair)=L,
lambda_k=1          for every diagonal release,      (0.4)

M^(-1/2)A_(d,all)->1,
Q_pair/Q_all=M^(-(t-1)/2).                          (0.5)
```

The same construction can use vertex-derived edge parities on a matching,
so it respects the edge-cycle relations relevant to the pair catalogue.
It is still a static/invariant independent-track conditional joining, not
an off-diagonal graph hierarchy of powers of one fixed payload under one
`T`.

There is a precise rate conclusion.  For every **previsible finite** test
catalogue at depth `d`, ordinary subsequence selection can make its
finite-row proper-face error smaller than any prescribed
`epsilon_d`, in particular `o(M_d^(-t/2))`.  Hence the literal rare-flag
model of R-757 cannot survive merely as an approximation error on such a
catalogue.  This does not close diagonal spread: the selector (0.4) has
zero face error, and a completed/future-dependent inherited mark is not a
previsible catalogue for an earlier active row.

The remaining origin statement is therefore not a mixing-rate lemma.  It
must use the same one-`T`, same-payload, recursive marked graph chronology
to turn the positive normalized all-equal trace into either a critical
pair-flat response or critical mass/coherence on the protected compiler.
No such lower theorem is proved here, and no proof or counterexample for
multiple mixing is claimed.

---

## 1. Typed protected trace

Fix one amplified row with `R=2t>=6`.  At completed depth `d`, let

```text
v_(bold e)=k_(e_1) tensor ... tensor k_(e_t),
bold e=(e_1,...,e_t) in E_d^t,                      (1.1)
```

where the protected pair-address synthesis is isometric.  The R-512/R-519
arm operator has a factorization

```text
P_d^arm=K_d^*K_d,             0<=P_d^arm<=I,        (1.2)
```

and (0.1) is its compression to (1.1).  In particular

```text
G_d(bold e,bold e)=||K_dv_(bold e)||_2^2>=0.         (1.3)
```

For role-dependent payloads, `v_(bold e)` abbreviates the tensor of the
corresponding rolewise edge syntheses.  The two protected occurrences
`(0,i)` and `(1,i)` use the identical/conjugate payload required by the
R-519 Gram cut.  Arbitrary unrelated payload choices in the two arms would
not give (1.2)--(1.3) and are outside this theorem.

The trace in (0.2) is the full Cartesian, collision-permitting trace used
in R-755 and R-756.  It is not yet restricted to tuples whose `2t`
endpoints are internally distinct.  This distinction is important:
collision sectors can carry most of (0.2), while the arm-injective trace
has the much smaller bound (0.3).

The origin identification needed below is literal, not an analogy.  Write

```text
Gamma_d(a_(0,1),...,a_(0,t),a_(1,1),...,a_(1,t))   (1.3a)
```

for the chronological physical order-`R` pair coefficient of this same
completed R-519 row, with the same role payloads and cut.  R-519's arm
flattening says

```text
G_d(bold e,bold f)
 =Gamma_d(e_1,...,e_t,f_1,...,f_t).                 (1.3b)
```

Consequently

```text
G_d(bold e,bold e)
 =Gamma_d(e_1,...,e_t,e_1,...,e_t),                 (1.3c)
```

so it is exactly an R-478 coefficient with `R` physical role edges, not
the diagonal of an unrelated abstract positive contraction.  Equality
(1.3c) is where actual one-`T` R-519 provenance enters.  Without it the
trace theorem below is false for a general PSD matrix.

The physical coefficient behind (1.3) has `R=2t` role edges.  For every
`i in [t]`, the ket role `(0,i)` and bra role `(1,i)` carry the same
unordered source edge `e_i`.  If `V(bold e)` is the union of these source
endpoints and

```text
v=|V(bold e)|,
d_a=#{physical roles whose edge contains a},        (1.4)
```

then

```text
2<=v<=R,             sum_(a in V)d_a=2R.            (1.5)
```

Every `d_a` is even because each arm edge is duplicated.  R-478 calls
`a` full-degree when `d_a=R`.

---

## 2. Critical trace theorem

### Theorem 2.1 (origin-critical protected trace)

Under the setup of Section 1 and the bounded-payload hypothesis in the
verdict, there is a constant

```text
C=C(mathcal H,R,K,B),
```

where `mathcal H` denotes the fixed selected ordered hierarchy and its
finite physical cut data, such that

```text
A_(d,pair)<=C N^t<=C' M^(t/2)                      (2.1)
```

for every completed depth `d>=1`.  For one literally fixed normalized
finite-projective payload, the dependence on `K,B` may be absorbed into
the fixed hierarchy/payload data.  No uniform constant over all
transformations or all selected hierarchies is claimed.

#### Proof

By (1.3c), partition the sum in (0.2) by the finite source-incidence
pattern of its `R` duplicated physical role edges.  R-478 Section 5, before
the final normalization `M^(-R/2)`, gives the following raw bounds for one
fixed pattern with `v` source vertices:

```text
no full-degree vertex:      C N^(v/2),
one full-degree vertex:     C N^((v+1)/2),
two full-degree vertices:   C N^2.                 (2.2)
```

Only R-733 Section 2 is used here: it makes the R-478 raw collision
estimates uniform over the declared completed-depth-moving bounded
finite-projective payload class.  Its constants are uniform in `d` and in
the payload inside that class, but may depend on the fixed hierarchy as
recorded above.  No R-733/R-516 complete-injective endpoint estimate is
invoked.  Notice that every pattern here has `v<=R<2R`; no uncontrolled
complete-injective `2R`-source statistic is being used.

If there is no full-degree vertex, (1.5) gives

```text
N^(v/2)<=N^(R/2)=N^t.                              (2.3)
```

Suppose next that one vertex `a` has degree `R`.  Then every physical role
edge contains `a`.  Since the two roles `(0,i)` and `(1,i)` carry one and
the same edge, that edge has the form

```text
e_i={a,b_i}.
```

There are at most `t` distinct vertices among the `b_i`, and therefore

```text
v<=t+1,
(v+1)/2<=(t+2)/2<=t                    (t>=2).      (2.4)
```

Thus the second line of (2.2) is also `O(N^t)`.

Finally, if two vertices `a,b` have degree `R`, every role edge contains
both.  An edge has only two endpoints, so every `e_i={a,b}`, `v=2`, and
the third line of (2.2) is `O(N^2)=O(N^t)` because `t>=3` here.
There cannot be three full-degree vertices.

There are only finitely many source-incidence patterns at fixed `R`.
Moreover every summand in each pattern is the nonnegative Gram diagonal
(1.3), so the absolute aggregate estimated by R-478 is the aggregate
itself; no sign cancellation is being used to prove a trace bound.  Sum
(2.2)--(2.4) over the finite pattern list.  This gives the first inequality
in (2.1).

For `N>=2`,

```text
M=N(N-1)/2>=N^2/4,
```

so `N^t<=2^tM^(t/2)`.  This proves the second inequality and the theorem.
QED.

### 2.1 The internally injective trace

Let

```text
mathcal A_d={bold e:|V(bold e)|=2t=R}.              (2.5)
```

On a protected Gram diagonal every vertex in such a tuple has degree two,
one occurrence in each arm.  Hence there is no full-degree vertex.  More
is known: R-478's exact `v=R` source dichotomy, used already in R-519
Section 5.1, says the coefficient vanishes unless those `R` source words
form one coordinate-axis line in `[R]^d`.  There are `dR^(d-1)` such lines,
and only a constant depending on `R` labeled matchings on one line.
Since a normalized Gram diagonal is at most one,

```text
A_(d,pair)^arm-inj
 :=sum_(bold e in mathcal A_d)G_d(bold e,bold e)
 <=C_R dR^(d-1)=C_R' dN.                           (2.6)
```

This is (0.3).  It is compatible with a nonzero protected flat square:
that square is mostly an off-diagonal Gram sum, whereas (2.6) is only the
Gram trace.

### 2.2 No circularity with the terminal endpoint

R-478's first failed source statistic for physical arity `R` has `2R`
distinct source words.  A protected Gram diagonal has at most `R`, so
Theorem 2.1 uses only the already certified moment range through degree
`2R-1`.  It neither invokes R-506/R-516 complete-injective decay nor
assumes the desired reader response.

The theorem is also not a generic PSD trace inequality.  An abstract
positive contraction on the `M^t`-dimensional tuple space can have trace
far above `M^(t/2)`.  The estimates (2.2) come from the literal one-`T`
source-line regrouping and completed hierarchy moment bounds.

---

## 3. Consequence for the global-reader route

R-756 writes, after a protected pair node,

```text
A_0=sum_(bold e)||K_dv_(bold e)||^2,
u_d=M^(-t/2)sum_(bold e)v_(bold e).                  (3.1)
```

If a same-compiler inherited reader satisfies

```text
||y_d||^2<=B_0,
|<y_d,K_du_d>|>=rho>0,                              (3.2)
```

then its denominator-free protected square is positive, and R-756 gives
the cumulative pair-coherence lower bound once
`A_0<=CM^(t/2)`.  Theorem 2.1 supplies precisely that trace bound from
actual R-519/R-733 provenance.  R-757 then shows that (3.2) survives
internal endpoint deletion and that R-478 removes the remaining cross-arm
collisions before the R-506/R-516 endpoint.

Accordingly the conditional chain can now be written

```text
actual bounded finite-projective-payload R-519 compiler
 -> A_0=O(M^(t/2));                                  PROVED

same compiler + inherited normalized-flat reader
 -> positive arm-injective square -> CI contradiction; PROVED

actual DER mark
 -> inherited normalized-flat reader on that compiler; OPEN. (3.3)
```

This does not make `G_diagonal-spread` disappear from the original
R-755 adjacent-release route.  It says that a route which constructs the
global reader directly no longer needs to postulate the trace upper scale.
Producing the reader, or transporting the all-equal marked Gram supplied
conditionally by R-757 into that reader, is still the lower/origin gate.

---

## 4. What ordinary rate acceleration does and does not remove

### Lemma 4.1 (previsible finite-catalogue acceleration)

Let one active ordinary graph row converge weakly to its prescribed
completed joining.  For each `d`, let `mathcal F_d` be a finite family of
bounded continuity-set tests which is fixed before the active row index is
sent to infinity, and let `epsilon_d>0` be arbitrary.  There is a
subsequence along which, simultaneously for all `F in mathcal F_d`,

```text
|int F d lambda_(m_d)-int F d lambda|<=epsilon_d.   (4.1)
```

The subsequence may also be chosen so that all already required signed
role gaps exceed any prescribed finite threshold.

#### Proof

For fixed `d`, weak convergence is simultaneous on the finite set
`mathcal F_d`; choose an index beyond the maximum of the finitely many
individual thresholds.  Also choose it beyond the finite separation
threshold and beyond the previously chosen index.  Recursion gives the
subsequence.  At finite hierarchy depth, repeat the same choice from the
inside out, freezing every earlier axis before selecting the next one.
Only finitely many tests occur at each finite stage.  QED.

For a finite discrete parity catalogue, include all of its atom tests in
`mathcal F_d`.  After dividing the desired total-variation tolerance by
the finite atom count, (4.1) gives the same conclusion in total variation.
Therefore one may take, for example,

```text
epsilon_d=M_d^(-t/2-10).                            (4.2)
```

The R-757 rare-flag selector has a proper-face defect of order
`M_d^(-t/2)`.  If it is proposed only as an error introduced while a known
finite catalogue approaches an exact completed proper face, (4.2) rules
out that explanation.  At the completed R-519 law the corresponding
proper physical role faces are exact anyway.

There are two firewalls.

1. The catalogue must be previsible.  A mark or nonlinear label selected
   from the completed future of the same active row is not a fixed test in
   (4.1).  Accelerating convergence for it would be the forbidden moving-
   test interchange.
2. Small or zero proper-face error is not a spread theorem.  An exact
   proper-face Markov selector can still retain only the all-equal labels,
   as the next section shows.

Thus ordinary hierarchy rates dispose of the literal approximate rare
branch in their licensed scope, but do not close the origin gate.

---

## 5. An exact critical all-equal selector with no spread

Let every remote role contain independent fair signs

```text
x_(i,e),             i in [t], e in E, |E|=M.       (5.1)
```

Choose a set `S subset E` of size

```text
L=floor(sqrt(M)),                                   (5.2)
```

and reveal at the anchor the vector

```text
B_e=product_(i=1)^t x_(i,e),       e in S.          (5.3)
```

Let `Kf=E(f|B)` and, for `bold e in E^t`, put

```text
v_(bold e)=product_i x_(i,e_i).                     (5.4)
```

### Proposition 5.1 (exact no-spread Markov selector)

The anchor is independent of every proper collection of remote roles, and
the relative two-arm square over the anchor has product law on every
proper collection of its full `2t` physical role blocks.  Moreover

```text
K v_(bold e)
 =v_(bold e)       if e_1=...=e_t=e in S,
 =0                otherwise,                      (5.5)
```

so

```text
G(bold e,bold f)
 =1_(bold e=bold f=(e,...,e), e in S).              (5.6)
```

Consequently every R-755 partial diagonal-release trace is

```text
A_k=L,              0<=k<=t-1,
lambda_k=1,          0<=k<t-1.                      (5.7)
```

In particular

```text
M^(-1/2)A_all=L/sqrt(M)->1,
A_pair=L,
Q_pair/Q_all=M^(-(t-1)/2).                          (5.8)
```

All mass in (5.8) is collision-locked.  For `t>=2`, every surviving tuple
has `e_1=...=e_t`, hence uses only two source endpoints rather than the
`2t` endpoints required by the internally injective R-519 arm catalogue.
Thus, with `mathcal A` as in (2.5),

```text
A_pair^arm-inj
 =sum_(bold e in mathcal A)G(bold e,bold e)=0.       (5.8a)
```

This does not weaken the intended stress: it refutes a soft implication
from exact proper faces and a critical collision-permitting all-equal
trace to collision-permitting diagonal spread.  It is not a nonzero
physical complete-injective endpoint.

#### Proof

After any proper set of role blocks is fixed, at least one missing role
supplies the independent signs `(x_(i,e))_(e in S)`.  They one-time-pad
the coordinates `(B_e)_(e in S)` independently, proving anchor/face
product.

In Fourier language the revealed code is

```text
C_S={(a,...,a):supp(a) subset S}.                   (5.9)
```

Every singleton role projection of `C_S` is injective.  The full deleted-
square relation code is `Delta C_S`; deleting any one of its `2t` role
blocks kills every nonconstant relation.  This proves the stronger
deleted-square proper-face statement.

The character (5.4) belongs to `C_S` only when every one of its role-block
unit vectors is the same `delta_e` with `e in S`.  Conditional expectation
therefore gives (5.5).  Distinct Walsh characters are orthogonal, proving
(5.6).  At every partial diagonal release exactly the same `L` all-equal
tuples survive, which proves (5.7)--(5.8).  QED.

### 5.1 Vertex-derived edge version

The independent-edge syntax is not essential.  Let every role instead
contain independent vertex signs `z_(i,u)`, `u in [N]`, and put

```text
x_(i,{u,v})=z_(i,u)z_(i,v).                         (5.10)
```

Choose `S` to be a matching.  Its edge parities are independent within
each role, and no nontrivial sum of two or more matching-edge incidence
vectors is another edge incidence vector.  Revealing (5.3) therefore gives
the same formulas (5.5)--(5.7) on the entire vertex-derived edge catalogue,
including all of its cycle relations.  A maximum matching has

```text
L=floor(N/2) asymp sqrt(M),                          (5.11)
```

so the normalized all-equal trace in (5.8) stays bounded away from zero.

Taking iid copies over time and conditioning on the invariant sigma-field
generated by all time translates of these revealed parities makes the
stress stationary and gives an honest invariant conditional expectation.
One may include independent coordinate blocks for all tested depths in one
Bernoulli alphabet.  Every displayed proper-face identity remains exact;
there is no `M^(-t/2)` rare defect for a rate argument to remove.

The firewall remains decisive.  The role tracks and the depth blocks are
independent coordinates selected for this factor.  They are not the
recursive persistent cells and powers of one fixed role payload in one
nonproduct off-diagonal graph hierarchy.  The Bernoulli marginal mixes of
all orders.  Hence this is an exact Markov/proper-face implication stress,
not an R-519 graph construction and not a counterexample.  In particular,
the exact deleted-square face law does not manufacture the missing
one-`T` provenance (1.3b), and (5.8a) prevents reading the selector as an
arm-injective lower bound.

---

## 6. Exact remaining gate

The protected diagonal ledger is now

```text
actual bounded finite-projective-payload R-519 origin
 -> full Cartesian trace A_pair=O(M^(t/2));          PROVED

same origin, internally injective Gram diagonal
 -> A_pair^arm-inj=O(dN);                           PROVED

previsible finite proper-face approximation
 -> arbitrary o(M^(-t/2)) row error by subsequence; PROVED

exact proper faces + Markov/CE + critical all-equal trace
 -> G_diagonal-spread;                              FALSE as a soft
                                                    implication

actual inherited DER mark + same one-T recursive chronology
 -> critical pair-flat reader / lower spread on the same compiler;
                                                    OPEN.       (6.1)
```

The shortest remaining assertion for the global-reader route is:

> **Marked graph lower-frame gate.**  On the actual completed protected
> compiler, transport the inherited DER response to one reader `y_d` with
> bounded norm and
> `|<y_d,K_d M^(-t/2)sum_(bold e)v_(bold e)>|>=rho>0`.

Theorem 2.1 then supplies its trace scale automatically, and R-757 supplies
collision retention and the terminal contradiction.  The original
adjacent-release formulation may instead prove cumulative
`G_diagonal-spread` and then `G_pair-coherence`; Proposition 5.1 shows that
neither exact proper faces nor faster ordinary convergence is enough for
that lower direction.

No lower-frame theorem, multiple-mixing theorem, or graph counterexample
is claimed here.
