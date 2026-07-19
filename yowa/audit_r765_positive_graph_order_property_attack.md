# Independent hostile audit of R-765 positive graph origin/order property

## 0. Verdict

**ACCEPT, WITH THE HILBERT-VERSUS-WAP AND AXIS-PROVENANCE FIREWALLS
ESSENTIAL.**

The central functional-analytic statement is correct.  A bounded positive
semidefinite completion of a rectangular table on the disjoint union of its
two parameter axes is equivalent to a bounded separated Hilbert
factorization.  Such a factorization implies the Grothendieck double-limit
property and hence WAP.  The word "Hilbert" matters: the statement does not
claim that every abstract WAP/reflexive factorization has a Hilbert
factorization or a PSD completion.

The finite half-graph estimate is exact.  If `T_N(i,j)=1_(i<=j)` admits an
axis PSD completion with diagonal at most `C`, then

```text
C>=gamma_2(T_N)>=||T_N||_*/N
 >=(1/pi)log N+O(1).                                (0.1)
```

Thus one bounded axis kernel cannot contain half-graphs of unbounded size.
This does not exclude a different finite constant `C_d` at every frozen
depth.

Both Bernoulli stresses are also correct and correctly scoped.

* The positive four-point moment
  `E(X_0X_aX_bX_(a+b))` gives `[[1,1],[1,0]]` on `{0,1}`, so positivity of
  the probability state does not make the parameter matrix PSD.
* The Bernoulli equality coefficient is a PSD one-`T` kernel with diagonal
  one, yet jointly chosen names `alpha(a,b),beta(a,b)` pull it back to the
  infinite half-graph.  The selector uses both axes and forces a time
  collision on exactly one half.  It is not an R-730-legal R-749 chart.

The additive positive-definite theorem is valid: if the **whole** response
already has the form `phi(u(a)+v(b))`, its GNS representation supplies the
required separated vectors.  Ordinary additivity of Koopman exponents does
not prove that a nonlinear marked higher moment is one such coefficient.

There is no hidden conclusion about the two remaining graph-origin gates.
`G_axis-PSD` is an open sufficient condition.  If proved for one particular
non-all-two reverse-HA table, WAP plus the already-zero opposite order would
give `G_PG-HA` for that table.  If proved for one transverse all-two cycle
table, it would give `G_PG-cycle-swap` for that table.  If proved only for
the complete response-weighted table, it gives the total first-swap equality,
not termwise versions of either lemma.  The primary proves none of these PSD
completions.

The independently audited ledger is

```text
bounded axis PSD completion
 <-> bounded separated Hilbert factorization;                 PROVED

bounded separated Hilbert factorization
 -> WAP/double-limit property;                                PROVED

arbitrary WAP/reflexive factorization
 -> Hilbert factorization / axis PSD completion;              NOT CLAIMED

N by N half-graph axis completion cost
 -> C >= gamma_2(T_N) >= ||T_N||_*/N ~ log(N)/pi;             PROVED

positive probability moment
 -> PSD matrix in its graph parameters;                       FALSE

PSD kernel + jointly (a,b)-dependent pullback
 -> WAP of the rectangular table;                             FALSE

positive-definite coefficient + separated additive pullback
 -> axis PSD / WAP;                                           PROVED

R749 joint frozen-weight frame S_(a,b)
 -> axis PSD completion;                                      NO ARROW

genuine R749 graph origin
 -> G_PG-HA or G_PG-cycle-swap;                               OPEN

genuine R749 graph origin
 -> a positive half-graph counterexample;                     NOT SHOWN.
```

No multiple-mixing theorem and no graph-origin counterexample is obtained.

---

## 1. Axis PSD completion and Hilbert factorization

Let `A,B` be disjoint index sets and `H:A times B->C`.  Suppose a PSD kernel
`K` on `A disjoint_union B` satisfies

```text
K(a,b)=H(a,b),
sup_s K(s,s)<=C.                                    (1.1)
```

Kolmogorov's construction produces a Hilbert space and vectors `z_s` with

```text
K(s,t)=<z_s,z_t>,       ||z_s||^2=K(s,s).           (1.2)
```

Putting `xi_a=z_a`, `eta_b=z_b` gives

```text
H(a,b)=<xi_a,eta_b>,
sup_a||xi_a||<=sqrt(C),
sup_b||eta_b||<=sqrt(C).                            (1.3)
```

Conversely, the Gram kernel of any two bounded Hilbert families satisfying
(1.3) is a PSD completion with diagonal at most `C`.  This proves the exact
equivalence in Proposition 1.1 for arbitrary, not merely finite, axis sets.

If the original two side norm bounds are `A_0,B_0`, rescale

```text
xi_a ->sqrt(B_0/A_0)xi_a,
eta_b->sqrt(A_0/B_0)eta_b.                          (1.4)
```

The common vector-norm bound becomes `sqrt(A_0B_0)`; equivalently the common
diagonal bound is `A_0B_0`.  If `A_0,B_0` instead denote squared norm bounds,
the common diagonal is `sqrt(A_0B_0)`.  This is the harmless normalization
intended by the primary.

Bounded subsets of a Hilbert space are weakly relatively compact.  Given
two parameter sequences on which both iterated scalar limits exist, pass to
weakly convergent subnets/subsequences of the two vector families.  Separate
weak continuity of the inner product identifies both iterated limits with
the same pairing.  Hence (1.3) implies WAP.

This implication is one-way at the level of classes:

```text
axis PSD <-> Hilbert factorization -> WAP.           (1.5)
```

The general WAP criterion permits factorization through an arbitrary
reflexive Banach space.  Proposition 1.1 neither states nor needs the
converse `WAP -> Hilbert factorization`.

---

## 2. Exact half-graph lower bound

Let `T_N` be the upper-triangular all-one matrix.  For a Hilbert
factorization

```text
T_N(i,j)=<xi_i,eta_j>,
max_i||xi_i|| max_j||eta_j||<=C,                    (2.1)
```

write `T_N=XY^*`, with the `xi_i` as rows of `X` and the `eta_j` as rows of
`Y`.  The Schatten inequality gives

```text
||T_N||_*<=||X||_(S_2)||Y||_(S_2)
 <=N max_i||xi_i|| max_j||eta_j||.                 (2.2)
```

Taking the factorization infimum proves

```text
gamma_2(T_N)>=||T_N||_*/N.                          (2.3)
```

The inverse of `T_N` is the bidiagonal first-difference matrix.  Diagonalizing
its tridiagonal square gives the singular values

```text
s_k(T_N)=1/[2 sin((2k-1)pi/(4N+2))],
1<=k<=N.                                            (2.4)
```

Therefore

```text
||T_N||_*/N
 =1/(2N)sum_(k=1)^N csc((2k-1)pi/(4N+2)).          (2.5)
```

Using `sin x<=x`,

```text
||T_N||_*/N
 >=(2N+1)/(pi N)sum_(k=1)^N 1/(2k-1)
 =(1/pi)log N+O(1).                                 (2.6)
```

A PSD completion with diagonal bound `C` is a factorization with both side
norms at most `sqrt(C)`, hence its factorization product is at most `C`.
Equations (2.3)--(2.6) prove the primary's lower bound.

This is a within-table obstruction.  It rules out one finite `C` for an
infinite half-graph, but it does not require uniform factor bounds across
different frozen depths.

---

## 3. What state positivity does and does not index

For jointly moving tests `Z_(a,b)`, positivity gives

```text
G((a,b),(a',b'))
 =int Z_(a,b) conjugate(Z_(a',b'))dmu,              (3.1)
```

a PSD kernel on the **joint configuration set** `A times B`.  It does not
give vectors `xi_a,eta_b` separately indexed by the two axes.  Equivalently,
it does not fill the two diagonal blocks in

```text
[ K_A  H   ]
[ H^*  K_B ]                                             (3.2)
```

with uniformly bounded diagonals so that every finite block is PSD.  Doing
that would already prove `G_axis-PSD`.

The frozen-weight frame has the same typing:

```text
S_(a,b)=sum_gamma
 |htilde_(gamma,a,b)><htilde_(gamma,a,b)|.          (3.3)
```

Every individual `S_(a,b)` is positive and finite rank.  The family is not
an operator-valued positive-definite kernel in the parameter indices, and
its vectors are not of the form `xi_a` or `eta_b`.  Pointwise complete
positivity and pointwise rank do not repair that missing provenance.

### 3.1 Finite Bernoulli moment matrix

For independent Bernoulli coordinate signs,

```text
C(a,b)=E[X_0X_aX_bX_(a+b)].                         (3.4)
```

At `(a,b)=(0,0),(0,1),(1,0)` every coordinate multiplicity is even, so the
moment is one.  At `(1,1)` the product reduces to `X_0X_2`, whose expectation
is zero.  Thus

```text
(C(a,b))_(a,b in {0,1})=[[1,1],[1,0]],
det C=-1.                                           (3.5)
```

The probability law and the transformation are positive; the parameter
matrix is not PSD because the four-point moment is not typed as a
star-square Gram coefficient in `(a,b)`.  The collisions at zero and one
make this a finite implication stress, not a legal separated graph row.

### 3.2 Joint selector half-graph

On the same Bernoulli shift,

```text
K(s,t)=<U^sX_0,U^tX_0>=1_(s=t)                     (3.6)
```

is PSD with diagonal one.  For an injection `q:N^2->N`, put

```text
alpha(a,b)=2q(a,b),
beta(a,b)=2q(a,b)       if a<=b,
          2q(a,b)+1     if a>b.                    (3.7)
```

Then `K(alpha(a,b),beta(a,b))=1_(a<=b)`.  This realizes the exact order
property inside a positive one-`T` kernel only because both names inspect
the pair `(a,b)`.  On the positive half they deliberately collide; on the
negative half they deliberately split.  Neither axis has a separately
chosen name.

The example therefore proves

```text
PSD ambient kernel + joint selector
 -> rectangular WAP                                      FALSE. (3.8)
```

It does not prove a positive graph-origin half-graph with genuine R-749
history, pairwise separation or R-730 legality.

---

## 4. The additive positive-definite theorem

Let `G` be abelian and let

```text
phi(g)=<pi(g)zeta,zeta>                              (4.1)
```

be a positive-definite coefficient.  For arbitrary separate maps
`u:A->G`, `v:B->G`, unitarity and commutativity give, with the primary's
inner-product convention,

```text
phi(u(a)+v(b))
 =<pi(u(a))zeta,pi(-v(b))zeta>.                    (4.2)
```

Both vector families have norm `||zeta||`, so (4.2) is an axis PSD/Hilbert
factorization.  A finite sum is handled in the Hilbert direct sum.  The
regular representation with `phi(g)=1_(g=0)` gives the separated equality
kernel as a special case.

The hypotheses concern the **whole scalar response**.  The elementary
identity

```text
U^[p_i(b)+p_j(a)]=U^[p_i(b)]U^[p_j(a)]             (4.3)
```

separates one Koopman exponent but does not express a higher product moment
or the moving nonlinear atom reader as a single coefficient (4.1).  The
finite moment matrix (3.5) is an exact warning against that inference.

Thus the additive theorem is a valid sufficient route and not a proof that
the R-749 response satisfies its premise.

---

## 5. No termwise graph-tail conclusion

There are three distinct conditional uses of an axis PSD theorem.

1. If the **whole fixed-depth response table** has an axis PSD completion,
   its two first-swap iterated limits agree.  This is the response-weighted
   `G_first-stage-WAP(d)` conclusion.
2. If a particular fully split non-all-two reverse-HA table has an axis PSD
   completion, R-507 gives zero in the opposite Fubini order and WAP forces
   its reverse order to be zero.  This would prove that instance of
   `G_PG-HA`.
3. If a particular transverse all-two cycle table has an axis PSD
   completion, WAP gives the equality required by that instance of
   `G_PG-cycle-swap(d)`.

The first statement does not logically imply the two termwise statements:
cancellation in a weighted sum can commute even when its summands do not.
Conversely, termwise control would imply the total conclusion only after the
separate cylinder-transfer and finite-catalogue ledger is preserved.

R-765 constructs none of these completions for genuine graph origin.  The
Bernoulli selector half-graph is joint and illegal; the four-point matrix is
a collision stress; and the additive theorem assumes the desired separated
coefficient syntax.  Accordingly the report does not prove or disprove
`G_PG-HA`, `G_PG-cycle-swap(d)`, `G_first-stage-WAP(d)`, or the universal
multiple-mixing implication.

---

## 6. Final scope

The frozen primary and its checker pass their declared computations.  The
independent checker accompanying this audit additionally verifies the exact
singular-value formula against direct finite-matrix diagonalization, tests
finite Gram completions, reconstructs the Bernoulli moment and joint-selector
tables, and checks general finite-cyclic positive-definite additive
coefficients.

**Final audit verdict: ACCEPT.**  `G_axis-PSD(d)` is a genuine stronger
sufficient lemma, not a consequence already hidden in positivity.  Both
origin-sensitive graph-tail gates remain open, and no counterexample has
been constructed.
