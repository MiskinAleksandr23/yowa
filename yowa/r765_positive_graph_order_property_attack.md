# R-765: positive graph origin versus the order property

## 0. Verdict

Positivity excludes an infinite half-graph only after the parameter axes
have been separated inside one bounded positive-definite kernel.  In that
case the conclusion is immediate: a bounded PSD completion of the cross
table is the same thing as a bounded Hilbert factorization, hence the table
is WAP and its two iterated limits agree.

The current R-749 first-swap scalar has no such licensed completion.  The
underlying probability state is positive, and each active frozen-weight
atom frame is positive finite rank, but the frame has the joint type

```text
S_(a,b),                                               (0.1)
```

not `S_a` or `S_b`.  State positivity makes Gram matrices on the **joint
configuration index** `(a,b)` positive.  It does not make the rectangular
response matrix `(H(a,b))_(a,b)` positive definite, nor does it give a PSD
kernel on the disjoint union of the `a`-axis and the `b`-axis.

This distinction is exact.

1. If

   ```text
   H(a,b)=K(alpha(a),beta(b))                       (0.2)
   ```

   for one PSD kernel `K` with bounded diagonal, then `H` has a separated
   Hilbert factorization and is WAP.
2. If the selectors are allowed to depend jointly,

   ```text
   H(a,b)=K(alpha(a,b),beta(a,b)),                  (0.3)
   ```

   even the equality kernel of one Bernoulli shift realizes the infinite
   half-graph exactly.  Thus positivity plus one-`T` syntax does not repair
   missing axis provenance.
3. A positive probability moment is not automatically a positive-definite
   function of its graph configuration.  The fixed Bernoulli four-point
   correlation below gives the matrix `[[1,1],[1,0]]`, of determinant `-1`.
4. There is a genuine positive result for additive origin.  If the **whole
   response** is one positive-definite coefficient `phi(u(a)+v(b))`, then
   the additive pullback is separated and WAP.  What is missing is exactly
   the claim that the nonlinear marked top response is such a coefficient.

Consequently literal separated one-`T` origin plus positivity would prove
`G_PG-HA` and `G_first-stage-WAP`; but “separated” is the unproved content,
not a free consequence of graph origin.  The exact kernel target is

```text
G_axis-PSD(d):
the whole fixed-depth first-swap table has a PSD completion on the disjoint
a- and b-axes with some finite diagonal bound C_d.                 (0.4)
```

The constant `C_d` may depend arbitrarily on `d`.  R-749/R-733 positivity
and finite rank do not currently imply (0.4).  No positive graph-origin
half-graph compatible with the genuine chronology is constructed here, and
no multiple-mixing theorem is proved.

---

## 1. The exact PSD-completion criterion

Let `A,B` be the two cofinal parameter sets and let `H:A times B->C` be
bounded.

### Proposition 1.1 (axis PSD completion equals Hilbert factorization)

The following are equivalent for a finite constant `C`.

1. There is a PSD kernel `K` on the disjoint union `A disjoint_union B`
   such that

   ```text
   K(a,b)=H(a,b),
   sup_(s in A disjoint_union B)K(s,s)<=C.           (1.1)
   ```

2. There is a Hilbert space `calH` and maps

   ```text
   H(a,b)=<xi_a,eta_b>_calH,
   sup_a||xi_a||<=sqrt(C),
   sup_b||eta_b||<=sqrt(C).                          (1.2)
   ```

Either statement implies Grothendieck's double-limit equality for `H`.

#### Proof

Kolmogorov's construction for a PSD kernel gives vectors `z_s` with
`K(s,t)=<z_s,z_t>` and `||z_s||^2=K(s,s)`.  Restricting to the two axes
gives (1.2).  Conversely, put the two bounded families in one Hilbert space
and define the Gram kernel of their union.  Bounded Hilbert families are
weakly relatively compact, so the two existing iterated limits agree.
QED.

The balanced diagonal bound in (1.1) is only a normalization.  A
factorization with side bounds `A_0,B_0` can be rescaled to the common bound
`sqrt(A_0B_0)`.

Call (1.1) `G_axis-PSD`.  It is a kernel reformulation of the R-764
per-depth factorization target, not a weaker consequence of abstract state
positivity.

### Finite half-graph cost

For `T_N(i,j)=1_(i<=j)`, any completion (1.1) obeys

```text
C>=gamma_2(T_N)
 >=||T_N||_*/N
 =1/(2N)sum_(k=1)^N csc((2k-1)pi/(4N+2))
 >=(1/pi)log N+O(1).                                (1.3)
```

Thus no single bounded-diagonal axis kernel contains half-graphs of all
sizes.  This is the correct positive-kernel exclusion.  It says nothing
against an arbitrary finite `C_d` for a different table at each fixed
depth.

---

## 2. What positivity of a graph state actually supplies

At a finite graph configuration let `Z_(a,b)` be the complete bounded
marked monomial or polarized test.  Positivity of `mu` gives the joint Gram
kernel

```text
G((a,b),(a',b'))
 =int Z_(a,b) conjugate(Z_(a',b')) dmu.              (2.1)
```

This kernel is PSD on `A times B`.  The response value may be a coefficient

```text
H(a,b)=<Z_(a,b),1>,                                  (2.2)
```

or a finite polarized variant.  Equations (2.1)--(2.2) do not produce a
kernel on `A disjoint_union B`: the vector in (2.2) still depends jointly
on both parameters.

The same firewall appears in the corrected R-764 HS notation.  Each
frozen-weight atom operator `S_(a,b)` is positive and has rank at most the
number of retained atoms.  Positivity holds separately at each joint
configuration.  It imposes no block-matrix assertion

```text
[ K_A(a_i,a_j)   H(a_i,b_l)      ]
[ H(a_k,b_j)^*   K_B(b_k,b_l) ] >=0                 (2.3)
```

with diagonals bounded independently of the finite subsets.  Assertion
(2.3) would already be `G_axis-PSD`.

Complete positivity of an individual conditional expectation has the same
limitation.  A family of jointly selected positive maps `P_(a,b)` need not
be an operator-valued positive-definite kernel in the parameter indices.
The rank-two conditional-projection half-graph in R-764 is the exact finite
warning.

---

## 3. Finite positive one-`T` moment need not be PSD in the parameters

Let `T` be the two-sided fair Bernoulli shift and let `X_k(x)=x_k`.  Define
the fixed four-occurrence graph moment

```text
C(a,b)=int X_0 X_a X_b X_(a+b) dmu.                 (3.1)
```

On the parameter set `{0,1}` its rectangular matrix is

```text
[ C(0,0) C(0,1) ]   [ 1 1 ]
[ C(1,0) C(1,1) ] = [ 1 0 ].                       (3.2)
```

Indeed the first three entries contain every Bernoulli coordinate an even
number of times, whereas
`C(1,1)=E(X_0X_2)=0`.  The determinant of (3.2) is `-1`, so the matrix is
not PSD.

Everything behind (3.1) is positive: one probability measure, one
all-orders-mixing transformation, one fixed bounded centered cylinder, and
additive graph times.  What fails is the star-square typing needed to turn
the rectangular parameter matrix into a Gram matrix.

This is only a finite collision stress.  It is not an R-730-legal cofinal
row and does not refute `G_PG-HA`.  It proves that a future positivity proof
must use the precise separated/graph chronology, not the slogan that all
moments of a positive state are positive definite.

---

## 4. Infinite joint-pullback half-graph inside a PSD one-`T` kernel

The loss of axis provenance can encode the full order property even before
any nonlinear atom is introduced.  On the same Bernoulli shift put

```text
f(x)=x_0,
K(s,t)=<U^s f,U^t f>=1_(s=t).                       (4.1)
```

This is a positive-definite unitary coefficient with diagonal one.  Choose
any injection `q:N^2->N`, and define

```text
alpha(a,b)=2q(a,b),
beta(a,b)=2q(a,b),       a<=b,
beta(a,b)=2q(a,b)+1,     a>b.                       (4.2)
```

Then exactly

```text
K(alpha(a,b),beta(a,b))=1_(a<=b).                  (4.3)
```

The two iterated limits of (4.3) are one and zero.  Hence a bounded PSD
kernel, a fixed payload, one all-orders-mixing `T`, and literal Koopman
powers do not exclude a half-graph under a **joint** selector.

This stress is deliberately not the genuine first-swap chart.  The names
in (4.2) are chosen using both parameters, and the marked entries use a
time collision exactly on the positive half.  R-730 legality and R-749
history do not supply that rule.  The example proves only that positivity
cannot recover the missing separated maps from joint syntax.

The finite version is even more elementary.  The two-point equality kernel
`K(i,j)=1_(i=j)` is PSD with diagonal one, while

```text
alpha(a,b)=0,
beta(a,b)=0 if a<=b and 1 otherwise                 (4.4)
```

pulls it back to every finite half-graph.  Thus finite PSD tests on an
ambient name set have no force until the pullback respects the two axes.

---

## 5. The positive additive case that really closes

There is a useful exact positive theorem.  Let `G` be an abelian group and
let `phi` be positive definite:

```text
phi(g)=<pi(g)zeta,zeta>.                             (5.1)
```

For arbitrary maps `u:A->G`, `v:B->G`, the additive pullback

```text
H(a,b)=phi(u(a)+v(b))                                (5.2)
```

has the separated representation

```text
H(a,b)=<pi(u(a))zeta,pi(-v(b))zeta>                 (5.3)
```

up to the harmless inner-product convention.  Both vector families have
constant norm `||zeta||`, so `H` is WAP.

More generally, any finite sum of uniformly bounded positive-definite
coefficients of separated additive histories is WAP.  For the equality
kernel this says that a table

```text
1_(u(a)=v(b))                                       (5.4)
```

is a Gram cross-kernel.  Such equality rows are equivalence-class
rectangles and cannot form the half-graph already at size two.

This theorem locates the attractive route precisely.  It would be enough
to prove that every frozen R-749 top response is a bounded positive-definite
coefficient of a configuration which decomposes as `u(a)+v(b)`.  Ordinary
Koopman additivity gives

```text
U^[p_i(b)+p_j(a)]=U^[p_i(b)]U^[p_j(a)],             (5.5)
```

but it does not linearize the nonlinear whole-flat atom reader
`htilde_(gamma,a,b)` or turn the full higher moment into (5.1).  The finite
Bernoulli stress (3.1) shows why positivity of the moment alone cannot fill
that step.

---

## 6. Consequence for `G_PG-HA`

The hierarchy of possible inputs is now exact:

```text
positive probability/Markov state;                         AVAILABLE

positive finite-rank frozen-weight frame S_(a,b);           AVAILABLE

PSD Gram kernel on joint configurations (a,b);              AVAILABLE

bounded PSD completion on the disjoint a- and b-axes;        G_axis-PSD OPEN

separated Hilbert/HS factorization of the whole active table;
                                      equivalent sufficient form, OPEN

G_axis-PSD -> G_first-stage-WAP -> first legal swap;         PROVED
                                                        conditionally.
```

For the R-507 reverse-`HA` form, `G_axis-PSD` would give `G_PG-HA`
immediately: one Fubini order is already zero, and WAP forces the other to
be zero.  Conversely, the response-weighted `G_PG-HA` lemma is weaker than
constructing a PSD completion; it asks only for the required reverse tail
to vanish.

The positive-kernel route therefore remains viable but has not bypassed the
chronology problem.  To advance it, one must derive an axis PSD completion
from literal off-diagonal graph provenance, or prove `G_PG-HA` directly.
Pointwise positivity, Markovness, finite atom rank, and additive Koopman
notation do not supply that derivation.

---

## 7. Final ledger

```text
bounded PSD kernel + separated axis pullback
 -> WAP/double-limit equality;                                 PROVED

finite N half-graph
 -> bounded-axis PSD completion cost at least c log N;         PROVED

positive one-T higher moment
 -> parameter matrix PSD;                                     FALSE
                                                    finite stress (3.2)

bounded PSD one-T kernel + jointly parameterized pullback
 -> exclusion of infinite half-graph;                          FALSE
                                                    exact stress (4.3)

positive-definite coefficient + separated additive history
 -> bounded Hilbert factorization/WAP;                          PROVED

genuine R749 positive graph origin
 -> such a coefficient or G_axis-PSD;                          OPEN

genuine R749 positive graph origin
 -> infinite half-graph/order property;                        NOT SHOWN.
```

The narrow next lemma is `G_axis-PSD` for the actual active table, or the
weaker origin-sensitive `G_PG-HA`.  Proving either would be real progress;
assuming axis separation would merely rename `G_first-stage-HS`.
