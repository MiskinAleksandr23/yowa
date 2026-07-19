# R-649 — Nested exceptional reservoirs and nonsummable chart fusion

**Status.**  The finite localized recoding problem has an exact answer.  A
prescribed physical reservoir is legal precisely when the source and target
cell tables agree on its complement.  If the reservoir may be chosen after
the source and target are known, its least possible mass is a finite
min-cost-flow value; it lies between the total cell imbalance and
\(M-1\) times that imbalance, and both constants are sharp.

Nested physical reservoirs really can replace a summability ledger in a
*conditional* fusion theorem.  Setwise preservation of every old reservoir,
label preservation outside it, and finite controls for both a chart and its
inverse give a Cauchy sequence in the full two-sided automorphism topology
whenever the reservoir masses tend to zero.  No sum of those masses is used.

This does not produce the required fusion from twofold mixing.  Once an old
reservoir is preserved as a set, its complement is a sealed transport
component, and all source/target cell masses there must agree **exactly**.
Mixing only makes these discrepancies tend to zero.  An exponentially mixing
finite-state Markov example, augmented by independent fresh and reservoir
lanes, has a nonzero discrepancy at every finite time.  More decisively, a
consecutive no-gap fusion which monotonically retains its old block codes
retains an increasingly long immediate past.  For every finite partition
with an entropy deficit, every fresh recoding then needs a reservoir of mass
bounded away from zero.  In particular this rules out the proposed shrinking
reservoir mechanism on every nontrivial zero-entropy mixing finite-generator
stress.

Thus the results below are a true finite lemma, a true nonsummable conditional
fusion theorem, and a sharp falsification of the monotone no-gap implementation.
No implication from twofold mixing to multiple mixing is claimed.

---

## 1. Conventions and the exact fixed-reservoir theorem

Work on a standard nonatomic probability space \((X,\mathcal B,\mu)\).  All
equalities are modulo null sets.  A labeled finite partition is also denoted
by its label map, for example

\[
 C:X\to I,\qquad Q,W:X\to A,\qquad |A|=M.             \tag{1.1}
\]

An automorphism acts on sets by **image**:

\[
 k\mathcal Q=(kQ_a)_{a\in A},\qquad
 kQ_a:=\{kx:x\in Q_a\}.                              \tag{1.2}
\]

Consequently

\[
 k\mathcal Q=\mathcal W
 \quad\Longleftrightarrow\quad W(kx)=Q(x)\quad\text{a.e.}             \tag{1.3}
\]

This convention is important in all cell calculations below.

### Definition 1.1 (physical localized recoding)

A set \(B\in\mathcal B\) is a physical reservoir for
\((\mathcal C,\mathcal Q,\mathcal W)\) if there is an automorphism \(k\)
such that

\[
 k\mathcal Q=\mathcal W,\qquad kB=B,\qquad
 C(kx)=C(x)\quad\text{for a.e. }x\in B^c.             \tag{1.4}
\]

The second and third requirements are logically different.  The condition
\(kB=B\) prevents points from entering or leaving the exception.  The last
condition says that outside the exception \(k\) rearranges only within
\(C\)-atoms.  Neither implies the other.  For a trivial \(C\), for example,
the last condition is vacuous and says nothing about \(kB\).  Requiring
\(k\) to be the identity on \(B^c\) would be strictly stronger than (1.4).

### Theorem 1.2 (fixed physical reservoir: necessary and sufficient cells)

Let \(\mathcal C=(C_c)_{c\in I}\) and
\(\mathcal Q=(Q_a)_{a\in A},\mathcal W=(W_a)_{a\in A}\) be finite labeled
partitions, and let \(B\in\mathcal B\).  There is a \(k\) satisfying (1.4)
if and only if

\[
 \mu(B^c\cap C_c\cap Q_a)
 =\mu(B^c\cap C_c\cap W_a)
 \quad(c\in I, a\in A),                            \tag{1.5}
\]

and

\[
 \mu(B\cap Q_a)=\mu(B\cap W_a)\quad(a\in A).         \tag{1.6}
\]

If \(Q\) and \(W\) have the same labeled law, then (1.5) already implies
(1.6), so (1.5) is the only condition that needs checking.

#### Proof

Suppose first that \(k\) satisfies (1.4).  For \(x\in B^c\cap C_c\cap Q_a\),
setwise preservation gives \(kx\in B^c\), control preservation gives
\(kx\in C_c\), and (1.3) gives \(kx\in W_a\).  The same argument for
\(k^{-1}\) shows that \(k\) maps

\[
 B^c\cap C_c\cap Q_a
 \quad\text{bijectively mod null sets onto}\quad
 B^c\cap C_c\cap W_a.                              \tag{1.7}
\]

Measure preservation proves (1.5).  Likewise \(k\) maps
\(B\cap Q_a\) onto \(B\cap W_a\), proving (1.6).

Conversely, assume (1.5)--(1.6).  The finitely many source pieces on the
left of (1.7) and target pieces on the right have matching masses.  Choose
measure-preserving isomorphisms between each matching pair.  For every
\(a\), also choose one between \(B\cap Q_a\) and \(B\cap W_a\).  Positive
measurable subsets of a standard nonatomic space are standard nonatomic,
so these isomorphisms exist.  Their finite disjoint union is an automorphism
\(k\).  It maps \(Q_a\) onto \(W_a\), maps \(B\) onto itself, and maps every
outside piece within the same \(C_c\), which proves (1.4).

Finally, if the global labeled laws agree, summing (1.5) over \(c\) gives
equal \(Q_a,W_a\) masses on \(B^c\); subtracting from the equal global
masses gives (1.6).  \(\square\)

The theorem is exact, not an approximation statement.  An arbitrarily small
nonzero discrepancy in one cell of (1.5) forbids the requested automorphism.

---

## 2. Choosing a reservoir: the exact flow and its sharp size

The fixed-\(B\) criterion becomes a finite capacitated-flow problem if \(B\)
may be selected after \(C,Q,W\) are known.  Assume throughout this section
that \(Q\) and \(W\) have the same labeled law.

Put

\[
 m_{cab}:=\mu(C_c\cap Q_a\cap W_b),                  \tag{2.1}
\]

regarded, for each fixed \(c\), as the capacity of the directed edge
\(a\to b\).  Use the **outgoing-minus-incoming** convention

\[
 d_{ca}:=\sum_bm_{cab}-\sum_bm_{cba}
 =\mu(C_c\cap Q_a)-\mu(C_c\cap W_a).                 \tag{2.2}
\]

For a proposed reservoir define

\[
 y_{cab}:=\mu(B\cap C_c\cap Q_a\cap W_b).            \tag{2.3}
\]

### Theorem 2.1 (selectable-reservoir LP)

The least mass of a physical reservoir is

\[
 \rho(C,Q,W)=
 \min\left\{
   \sum_{c,a,b}y_{cab}:
   \begin{array}{l}
    0\le y_{cab}\le m_{cab},\\[1mm]
    \displaystyle\sum_b(y_{cab}-y_{cba})=d_{ca}
       \quad(c,a)
   \end{array}\right\}.                             \tag{2.4}
\]

Every feasible array \(y\) is realized by a measurable reservoir \(B\) of
that mass and an automorphism from Theorem 1.2.  Conversely every physical
reservoir gives a feasible \(y\).

#### Proof

Atomlessness permits choosing, independently in every triple cell from
(2.1), a subset of any prescribed mass \(0\le y_{cab}\le m_{cab}\).  Let
\(B\) be their union.  In \(B^c\cap C_c\), the remaining \(Q=a\) mass is

\[
 \sum_b(m_{cab}-y_{cab}),                            \tag{2.5}
\]

whereas the remaining \(W=a\) mass is

\[
 \sum_b(m_{cba}-y_{cba}).                            \tag{2.6}
\]

These are equal exactly when the divergence equation in (2.4) holds.
Theorem 1.2 then supplies \(k\).  The same calculation applied to an
existing \(B\) proves necessity.  The feasible set is compact and is
nonempty because \(y=m\) is feasible.  Hence the minimum is attained.
\(\square\)

Define the total cell imbalance

\[
 \delta(C,Q,W):={1\over2}\sum_{c,a}|d_{ca}|.         \tag{2.7}
\]

If \(W\) is independent of \(C\) and has the law of \(Q\), this is exactly

\[
 \eta(C,Q):={1\over2}\sum_{c,a}
 |\mu(C_c\cap Q_a)-\mu(C_c)\mu(Q_a)|.                \tag{2.8}
\]

### Theorem 2.2 (sharp universal capacity bounds)

For \(M=|A|\),

\[
 \boxed{\qquad
 \delta(C,Q,W)\le\rho(C,Q,W)
 \le (M-1)\delta(C,Q,W).
 \qquad}                                             \tag{2.9}
\]

Both constants are sharp, including among examples in which \(W\) is
independent of \(C\).

#### Proof

Fix \(c\), and write

\[
 \delta_c=\sum_{a:d_{ca}>0}d_{ca}
 ={1\over2}\sum_a|d_{ca}|.                          \tag{2.10}
\]

For any feasible \(y\), summing its divergence over the positive nodes
shows that at least \(\delta_c\) units of \(y\)-mass leave those nodes.
Thus \(\sum_{a,b}y_{cab}\ge\delta_c\).  Summing over \(c\) gives the lower
bound.

For the upper bound, view \(m_c=(m_{cab})\) as a directed flow with
divergence \(d_c\).  Add a supersource with an edge of capacity \(d_{ca}\)
to each positive-divergence node \(a\), and add an edge of capacity
\(-d_{cb}\) from every negative-divergence node \(b\) to a supersink.  The
flow \(m_c\), together with these new edges, is a source-to-sink flow of
value \(\delta_c\).  Decompose it into source-to-sink paths and directed
cycles and discard every cycle.  Delete repeated-vertex cycles from each
remaining path.  Each path then uses at most \(M-1\) original edges.  Its
restriction to the original graph is a subflow \(0\le y_c\le m_c\) with
divergence \(d_c\), and

\[
 \sum_{a,b}y_{cab}\le(M-1)\delta_c.                 \tag{2.11}
\]

Summing over \(c\) proves the upper bound.  \(\square\)

The LP is equivalently a min-cost-flow problem: every original directed
edge has unit cost, and the supersource/supersink edges have zero cost.
The lower value \(\delta\) is attained precisely when every required unit
can travel in one original edge.  More explicitly, for each \(c\), let
\(P_c=\{a:d_{ca}>0\}\), \(N_c=\{b:d_{cb}<0\}\).  Equality
\(\rho=\delta\) holds exactly when the bipartite network

\[
 s\to a\ (d_{ca}),\qquad
 a\to b\ (m_{cab}),\qquad
 b\to t\ (-d_{cb})                                  \tag{2.12}
\]

has maximum flow \(\delta_c\) for every \(c\).  This is also an exact
max-flow/min-cut capacity test.

### 2.1 Sharp examples

The following tables give unnormalized triple-cell masses; rows are \(Q\)
labels and columns are \(W\) labels.  There are two equally sized \(C\)
atoms.  Dividing all entries by the grand total gives probability tables.

For the lower bound, take

\[
 m_0=\begin{pmatrix}3&1&0\\0&2&0\\0&0&3\end{pmatrix},\qquad
 m_1=\begin{pmatrix}2&0&0\\1&3&0\\0&0&3\end{pmatrix}.              \tag{2.13}
\]

Every column sum is \(3\), so \(W\) is uniform and independent of \(C\).
The divergences are \((1,-1,0)\) and \((-1,1,0)\).  Removing the displayed
direct off-diagonal edge in each cell costs \(2\), exactly the total
imbalance \(\delta=2\).

For the upper bound at \(M=3\), take

\[
 m_0=\begin{pmatrix}3&1&0\\0&2&1\\0&0&2\end{pmatrix},\qquad
 m_1=\begin{pmatrix}2&0&0\\1&2&0\\0&1&3\end{pmatrix}.              \tag{2.14}
\]

Again every column sum is \(3\), and the global \(Q,W\) laws are both
uniform.  The divergences are \((1,0,-1)\) and \((-1,0,1)\).  In the first
\(C\)-cell the only positive-capacity route from label \(0\) to label \(2\)
is \(0\to1\to2\); the second cell has the reverse path.  Hence
\(\delta=2\) but every feasible reservoir has mass at least \(4\), and the
two path flows attain \(4=(M-1)\delta\).  A path of \(M-1\) edges and its
reverse give sharpness for every \(M\ge2\).

### 2.2 A universal lower bound for fresh targets

If \(W\perp C\), every localized recoding satisfies

\[
 \mu(B)\ge\eta(C,Q).                                \tag{2.15}
\]

This is both the first inequality in (2.9) and the optimal-control-change
lower bound: under \(W(kx)=Q(x)\), the pair
\((C(kx),Q(x))=(C(kx),W(kx))\) has product law, while the original
\((C(x),Q(x))\) has its given joint law.  The event \(C(kx)\ne C(x)\),
which is contained in \(B\), is a coupling mismatch between these two cell
laws.

---

## 3. Restricted regions versus sealed old reservoirs

There are two different finite questions which must not be conflated.
Throughout this section \(Q\) and \(W\) have the same labeled law.

### Theorem 3.1 (an unsealed capacity region)

Let \(R\in\mathcal B\), and merely require the newly selected physical
reservoir \(B\) to satisfy \(B\subseteq R\).  Do **not** require \(kR=R\).
Put

\[
 m^R_{cab}=\mu(R\cap C_c\cap Q_a\cap W_b).           \tag{3.1}
\]

Then such a \(B\) exists exactly when there is an array

\[
 0\le y_{cab}\le m^R_{cab},\qquad
 \sum_b(y_{cab}-y_{cba})=d_{ca},                    \tag{3.2}
\]

where \(d\) is the global divergence (2.2).  The least mass is the
corresponding restricted min-cost-flow value.

The point is that (3.2) may use the retained part \(R\setminus B\) to
balance discrepancies on \(R^c\), because an automorphism satisfying only
(1.4) is allowed to move points between \(R\setminus B\) and \(R^c\) inside
one \(C\)-atom.  Therefore Theorem 3.1 is **not** the physical nested case.

### Theorem 3.2 (sealed old reservoir: exact hierarchy criterion)

Now require

\[
 B\subseteq R,\qquad kB=B,\qquad kR=R,
 \qquad C(kx)=C(x)\quad(x\in B^c),                  \tag{3.3}
\]

as well as \(kQ=W\).  Such \((B,k)\) exist if and only if

\[
 \mu(R^c\cap C_c\cap Q_a)
 =\mu(R^c\cap C_c\cap W_a)\quad(c,a),               \tag{3.4}
\]

and there is \(0\le y\le m^R\) satisfying

\[
 \sum_b(y_{cab}-y_{cba})=d^R_{ca},
 \quad
 d^R_{ca}:=\mu(R\cap C_c\cap Q_a)
             -\mu(R\cap C_c\cap W_a).              \tag{3.5}
\]

If the global \(Q,W\) laws agree, the remaining inside-\(B\) label balance
is automatic.  Conditional on (3.4), the least possible \(B\)-mass lies
between

\[
 \delta_R={1\over2}\sum_{c,a}|d^R_{ca}|
 \quad\text{and}\quad (M-1)\delta_R.                \tag{3.6}
\]

#### Proof

Setwise preservation of \(R\) seals \(R^c\).  Since \(R^c\subseteq B^c\),
\(k\) must map every \(R^c\cap C_c\cap Q_a\) onto the corresponding
\(R^c\cap C_c\cap W_a\), proving (3.4).  Within \(R\), selecting \(B\) from
triple cells leaves \(R\setminus B\), on which both the \(R\)-label and
\(C\)-label must be retained.  The row-column calculation (2.5)--(2.6)
gives exactly (3.5).  These conditions allow atomwise isomorphisms on
\(R^c\), on \(R\setminus B\), and on \(B\), proving sufficiency.  The bounds
follow by applying the flow proof of Theorem 2.2 to \(m^R\).  \(\square\)

Equivalently, add the two-atom partition \(\{R,R^c\}\) to the control and
apply Theorems 1.2 and 2.1.  This is the correct formulation for a later
correction that must preserve an old physical reservoir.

### 3.1 What twofold mixing does supply

Let \(T\) be mixing, let \(\mathcal R=(R_a)_{a\in A}\) be a fixed finite
partition with positive atom probabilities \(p_a\), and put
\(Q_{n,a}=T^nR_a\).  Fix finite \(C\), a target \(W\) with law \(p\) which
is independent of \(C\), and first allow the new reservoir to roam freely.
Then

\[
 d_{ca}(n)=\mu(C_c\cap T^nR_a)-\mu(C_c)p_a\longrightarrow0,           \tag{3.7}
\]

so Theorems 2.1--2.2 give \((B_n,k_n)\) with

\[
 k_n\mathcal Q_n=\mathcal W,\qquad
 \mu(B_n)\le(M-1)\eta(C,Q_n)\longrightarrow0.       \tag{3.8}
\]

This is a genuine positive localized finite-window lemma.  If a finite
signed offset set \(F\subset\mathbb Z\) is fixed first, replace
\(\mathcal R\) by \(\bigvee_{j\in F}T^j\mathcal P\); (3.7)--(3.8) remain
valid.  The horizon and every signed offset are fixed before \(n\to\infty\).

There is also a useful unsealed restricted-capacity statement.  If a
positive region \(E\) obeys

\[
 \mu(E\cap C_c\cap W_b)>0\quad(c,b),                 \tag{3.9}
\]

then mixing gives

\[
 \mu(E\cap C_c\cap W_b\cap T^nR_a)
 \longrightarrow p_a\mu(E\cap C_c\cap W_b)>0.       \tag{3.10}
\]

Let \(\kappa\) be the minimum of the positive limits.  Eventually every
capacity in (3.1) is at least \(\kappa/2\), while, after increasing the
threshold once more, every cell imbalance in (3.7) is smaller than
\(\kappa/M\) in absolute value.  The direct flow

\[
 f_{ab}={d_a^+d_b^-\over\delta_c}                    \tag{3.11}
\]

with \(f=0\) if \(\delta_c=0\), has row sums \(d_a^+\), column sums
\(d_b^-\), and

\[
 f_{ab}\le\delta_c
 ={1\over2}\sum_a|d_{ca}|<\kappa/2\le m^E_{cab}.     \tag{3.11a}
\]

Thus it fits every directed capacity.  The unsealed Theorem 3.1 is
eventually legal and attains the lower mass \(\delta\).

This does not help with Theorem 3.2: the exact equalities (3.4) on the
sealed complement are not consequences of convergence in (3.7).

### 3.2 Exact all-orders-mixing stress for the sealed condition

Fix \(0<\lambda<1\).  Let \((X_n)_{n\in\mathbb Z}\) be the stationary fair
two-state Markov chain satisfying

\[
 \Pr(X_{n+1}=X_n)={1+\lambda\over2},qquad
 \mathbb E(X_n\mid X_0)=\lambda^nX_0.               \tag{3.12}
\]

Let \((Y_n)\) be an independent fair iid sign process and let \((Z_n)\) be
an independent iid Bernoulli process with \(\Pr(Z_0=1)=r\in(0,1)\).  Take
the product shift.  A primitive finite-state Markov chain has exponential
factorization across every growing gap; iterating the Markov property proves
mixing of every finite order.  Products preserve that property, so this
whole system is mixing of every order.

Use

\[
 C=X_0,\qquad Q=X_n,\qquad W=Y_0,\qquad R=\{Z_0=1\}.                  \tag{3.13}
\]

The labeled laws of \(Q,W\) are both fair.  The fresh target \(W\) is
independent of \(C,Q,R\), and \(R\) is independent of all three label
partitions.  Nevertheless, on the sealed complement,

\[
 \begin{aligned}
 \mu(R^c\cap\{C=+1\}\cap\{Q=+1\})
   &=(1-r){1+\lambda^n\over4},\\
 \mu(R^c\cap\{C=+1\}\cap\{W=+1\})
   &=(1-r){1\over4}.
 \end{aligned}                                                        \tag{3.14}
\]

The discrepancy \((1-r)\lambda^n/4\) is nonzero for every finite \(n\),
although it tends to zero exponentially.  Theorem 3.2 therefore forbids
every \(k\) which maps \(Q\) to \(W\), preserves \(R\), and changes \(C\)
only in \(R\).  This is not a failure of mixing or multiple mixing; it is
an exact counterexample to deriving a sealed physical-reservoir condition
from asymptotic mixing.

### 3.3 Freshness provenance

Abstractly, a finite \(C\) always admits a same-law \(W\perp C\): split
each nonatomic \(C\)-atom in the proportions \(p_a\).  In a *fixed* product
chart, however, calling \(W\) a fresh coordinate requires more.  A coordinate
outside the support of a cylinder control is independent of that control,
but an exactly flow-selected reservoir need not be a cylinder and can be
correlated with every preassigned coordinate.  Thus an iteration must either
maintain exact unused-coordinate independence of all reservoir controls or
construct a compatible new product chart.  The latter is additional work;
atomwise freshness at each finite stage alone does not prove that the final
coordinates are one generating product chart.

---

## 4. What nested reservoirs would prove without summability

This section isolates the valid positive part of the proposal.

Choose a countable Boolean algebra \((A_j)_{j\ge1}\) dense in the measure
algebra.  For automorphisms define the two-sided metric

\[
 d_\pm(g,h)=\sum_{j\ge1}2^{-j-1}
 \bigl(\mu(gA_j\triangle hA_j)
       +\mu(g^{-1}A_j\triangle h^{-1}A_j)\bigr).      \tag{4.1}
\]

After closing the list under finite Boolean operations, this is a compatible
complete metric.  Indeed, a \(d_\pm\)-Cauchy sequence and its inverses extend
from the dense algebra to inverse isometries of the complete measure algebra.

### Lemma 4.1 (one-step hypotheses imply cumulative confinement)

Let

\[
 B_{t+1}\subseteq B_t,qquad \mu(B_t)=\beta_t,        \tag{4.2}
\]

and let finite partitions \(D_t\) increase by refinement.  Suppose that for
every \(t\ge1\), \(k_{t+1}\) satisfies

\[
 k_{t+1}B_{t+1}=B_{t+1},\qquad
 D_t(k_{t+1}x)=D_t(x)\quad(x\in B_{t+1}^c),          \tag{4.3}
\]

and \(D_t\) records the membership of every old \(B_r\), \(r\le t\).  Then
every \(k_{t+1}\) preserves every \(B_r\), \(r\le t\), and, for

\[
 K_{m,s}=k_mk_{m-1}\cdots k_{s+1}\quad(m>s),         \tag{4.4}
\]

one has

\[
 K_{m,s}B_s=B_s,qquad
 D_s(K_{m,s}x)=D_s(x)\quad(x\in B_s^c).              \tag{4.5}
\]

The same label identity holds for \(K_{m,s}^{-1}\).

#### Proof

For \(r\le t\), the nesting gives \(B_{t+1}\subseteq B_r\).  Points in
\(B_{t+1}\) stay there by (4.3).  On its complement, membership in \(B_r\)
is a \(D_t\)-label and is preserved.  Hence \(k_{t+1}B_r=B_r\).  A point
outside \(B_s\) stays outside it and retains its \(D_s\)-label under every
factor of (4.4), proving (4.5).  Apply the same argument backwards, using
setwise preservation, for the inverse.  \(\square\)

Setwise preservation in (4.3) is indispensable.  Label confinement alone
does not stop an intermediate map from carrying a point into a later
exceptional region.

### Theorem 4.2 (two-sided nonsummable nested fusion)

Let

\[
 g_s=k_sg_{s-1}\qquad(s\ge1).                        \tag{4.6}
\]

Assume (4.2)--(4.5), with

\[
 \beta_s\longrightarrow0,                            \tag{4.7}
\]

and assume \(D_s\) refines the two finite families

\[
 A_1,\ldots,A_s,qquad g_sA_1,\ldots,g_sA_s.         \tag{4.8}
\]

Then \((g_s)\) is \(d_\pm\)-Cauchy and converges to an automorphism
\(g_\infty\).  No assumption on \(\sum_s\beta_s\) is used.

#### Proof

For \(m>s\ge j\), (4.5) and (4.8) give

\[
 \begin{aligned}
 \mu(g_mA_j\triangle g_sA_j)
 &=\mu(K_{m,s}g_sA_j\triangle g_sA_j)\le\beta_s,\\
 \mu(g_m^{-1}A_j\triangle g_s^{-1}A_j)
 &=\mu(K_{m,s}^{-1}A_j\triangle A_j)\le\beta_s.
 \end{aligned}                                                        \tag{4.9}
\]

Given \(\varepsilon>0\), first truncate the weighted sum (4.1), and then
use (4.7) for the finitely many remaining tests.  This proves the Cauchy
property.  Completeness gives \(g_\infty\in\operatorname{Aut}(X,\mu)\).
The second line of (4.9), rather than only the first, is what prevents a
noninvertible graph limit.  \(\square\)

One-sided control is genuinely insufficient.  On a countable product,
let \(g_N\) cyclically permute the first \(N\) coordinates.  For each fixed
coordinate \(j\), its forward image eventually equals coordinate \(j+1\),
but \(g_N^{-1}\) sends coordinate \(1\) to coordinate \(N\), which has no
limit in measure.  The apparent forward limit is the unilateral coordinate
shift, not an automorphism.

### Theorem 4.3 (conditional no-gap chart conclusion)

Let \((\mathcal P_r)_{r\ge1}\) be a countable Rokhlin-metric-dense family of
finite partitions.  Let finite intervals

\[
 J_s=[a_s,b_s],\qquad a_{s+1}=b_s+1,                 \tag{4.10}
\]

partition an integer tail.  Put

\[
 \mathcal Q_s=\bigvee_{\substack{r\le s\\n\in J_s}}T^n\mathcal P_r.
                                                                    \tag{4.11}
\]

Fix a reference product presentation with independent coordinate
sigma-algebras \((\mathcal U_j)_{j\ge1}\) whose join is \(\mathcal B\), and
write

\[
 \mathcal C_i:=\bigvee_{j\ne i}\mathcal U_j.          \tag{4.11a}
\]

Thus \(\mathcal C_i\) is the complement of the \(i\)-th coordinate, not the
sigma-algebra of that coordinate.

In addition to Theorem 4.2, suppose that

1. \(g_s\mathcal Q_s=\mathcal W_s\) exactly;
2. \(D_s\succeq\mathcal W_s\);
3. \(\mathcal W_s\) is measurable in the one-coordinate algebra
   \(\mathcal U_{j_s}\), where the \(j_s\)'s are distinct and
   \(j_s>s\).

Then, for \(r,i\le s\) and \(n\in J_s\),

\[
 H(g_\infty T^n\mathcal P_r\mid\mathcal C_i)
 \le \Phi_{M_r}(\beta_s),                            \tag{4.12}
\]

where \(M_r\) is the number of positive atoms and

\[
 \Phi_M(t)=
 \begin{cases}
 h_2(t)+t\log(M-1),&0\le t\le1-1/M,\\
 \log M,&1-1/M\le t\le1.
 \end{cases}                                         \tag{4.13}
\]

Consequently the limiting genuine product chart satisfies

\[
 H(T^n\mathcal P\mid g_\infty^{-1}\mathcal C_i)\longrightarrow0
 \quad(n\to+\infty)                                 \tag{4.14}
\]

for every finite \(\mathcal P\) and fixed \(i\).

#### Proof

For equally labeled finite partitions write
\(d_{\rm lab}(R,S)=\mu\{x:R(x)\ne S(x)\}\).  Then, for \(m>s\), (4.5)
gives

\[
 d_{\rm lab}(g_m\mathcal Q_s,\mathcal W_s)
 =d_{\rm lab}(K_{m,s}\mathcal W_s,\mathcal W_s)
 \le\beta_s.                                        \tag{4.15}
\]

Pass to the limit in measure.  Each \(T^n\mathcal P_r\) in (4.11) is a
label coarsening of \(\mathcal Q_s\); its predictor is the corresponding
coarsening of \(\mathcal W_s\).  Since \(j_s>s\ge i\), that predictor is
\(\mathcal C_i\)-measurable.  Fano's inequality proves (4.12).  The no-gap
condition, (4.7), and density of the \(\mathcal P_r\)'s prove (4.14).
\(\square\)

For completeness, the shared-source independent-complements argument is
short enough to record here.  Put
\(\mathcal D_i=g_\infty^{-1}\mathcal C_i\) and let \(P_i\) denote conditional
expectation onto \(\mathcal D_i\).  The transported one-coordinate algebras
\(g_\infty^{-1}\mathcal U_j\) are independent and generate \(\mathcal B\).
Consequently the \(P_i\)'s commute and

\[
 P_1\cdots P_q
 =\mathbb E\!\left(\,\cdot\,\middle|
     \bigvee_{j>q}g_\infty^{-1}\mathcal U_j\right).   \tag{4.15a}
\]

If \(f\) is bounded and \(q_m\to+\infty\), (4.14), first for a finite
simple approximation to \(f\), implies

\[
 \left\|f\circ T^{-q_m}-P_i(f\circ T^{-q_m})\right\|_2\longrightarrow0
 \quad\text{for every fixed }i.                       \tag{4.15b}
\]

Indeed, conditional entropy tending to zero gives a
\(\mathcal D_i\)-measurable maximum-posterior predictor whose label error
tends to zero; bounded simple functions then converge in \(L^2\), and a
uniform simple approximation handles general bounded \(f\).

Now fix a row of pairwise-separated times and pass, if necessary, to one of
the finitely many subsequences on which their ordering is fixed.  Relabel so
that \(n_{0,m}\) is the largest time, put
\(q_{j,m}=n_{0,m}-n_{j,m}\), and use invariance to write the correlation as

\[
 \int f_0\prod_{j=1}^{r-1}(f_j\circ T^{-q_{j,m}})\,d\mu.
                                                                    \tag{4.15c}
\]

Every \(q_{j,m}\to\infty\).  For
\(G_m=\prod_{j=1}^{r-1}(f_j\circ T^{-q_{j,m}})\), products of the
\(\mathcal D_i\)-measurable approximants in (4.15b) show
\(\|(I-P_i)G_m\|_2\to0\) for every fixed \(i\).  Hence, for every fixed
\(q\),

\[
 \|G_m-P_1\cdots P_qG_m\|_2
 \le\sum_{i=1}^q\|(I-P_i)G_m\|_2\longrightarrow0.     \tag{4.15d}
\]

Only the finitely many factors and the fixed indices \(i\le q\) occur here,
so the ordinary one-parameter limits in (4.15b) are uniform over the finite
list actually used; no estimate over a moving coordinate index is assumed.

Approximate \(f_0\) in \(L^2\) by a bounded function \(F\) of the first
\(q\) transported coordinates.  The right side of (4.15a) is independent
of those coordinates, so (4.15d), followed by this cylinder approximation,
gives

\[
 \int f_0G_m\,d\mu-\left(\int f_0\,d\mu\right)
                         \left(\int G_m\,d\mu\right)\longrightarrow0.
                                                                    \tag{4.15e}
\]

Induction on \(r\), starting with the trivial one-factor assertion, applies
the same conclusion to the remaining \(r-1\) pairwise-separated times and
proves factorization.  If the original sequence has no fixed ordering, any
allegedly bad subsequence has a further fixed-order subsequence, contradicting
the result just proved.  This also shows explicitly that negative times and
arbitrary, non-arithmetic configurations are included.  Thus (4.14) has the
full Rokhlin strength:

\[
 \begin{aligned}
 &\forall r\ge2\ \forall f_0,\ldots,f_{r-1}\in L^\infty
 \ \forall(n_{j,m})\subset\mathbb Z,\\
 &\quad \min_{j\ne k}|n_{j,m}-n_{k,m}|\to\infty
 \ \Longrightarrow\
 \int\prod_{j<r}f_j(T^{n_{j,m}}x)\,d\mu
 \to\prod_{j<r}\int f_j\,d\mu.                    \tag{4.16}
\end{aligned}
\]

No positivity, common ordering, or one-sidedness of the times in (4.16) is
assumed.  Thus Theorem 4.3 is a conditional theorem-strength certificate,
not a proof that twofold mixing supplies its stages.

### 4.1 Why nonsummability itself is harmless here

Take \(B_s=[0,1/s]\subset[0,1]\), and let \(k_s\) be any automorphism
supported in \(B_s\).  Then \(\sum_s\mu(B_s)=\infty\), but every tail product
after stage \(s\) is supported in \(B_s\), so its uniform distance from the
identity is at most \(1/s\).  This is the simplest model of Theorem 4.2.

By contrast, shrinking but nonnested supports do not work.  On
\([0,1]\times\{0,1\}\), at level \(m=2^r\), successively flip the bit over
each of the \(m\) intervals of length \(1/m\).  Every individual support has
mass \(1/m\to0\), while the product of the corrections within each completed
level is the global bit flip.  Hence the cumulative maps at successive level
endpoints alternate between the identity and the global bit flip and are not
Cauchy.  This typewriter example identifies the
real gain from physical nesting: cumulative confinement, not a disguised
Borel--Cantelli estimate.

### 4.2 Hybrid with summable leakage outside the nested core

There is a legitimate weakening of exact outside-label preservation.  Keep
the physical reservoirs exactly sealed, but suppose that at step \(t\) the
increasing precontrol \(D_{t-1}\) may change outside \(B_t\) on a set of
measure at most \(\ell_t\):

\[
 k_tB_r=B_r\quad(r\le t),\qquad
 \mu\{x\in B_t^c:
 D_{t-1}(k_tx)\ne D_{t-1}(x)\}\le\ell_t.             \tag{4.17}
\]

Put

\[
 \Lambda_s:=\sum_{t>s}\ell_t.                        \tag{4.18}
\]

For every \(m>s\), every \(D_s\)-measurable set or labeled coarsening has
both forward and inverse tail error at most

\[
 \boxed{\qquad \beta_s+\Lambda_s.\qquad}             \tag{4.19}
\]

Indeed, trajectories starting in \(B_s^c\) remain there because every later
map preserves \(B_s\).  Telescope the \(D_s\)-labels along the composition.
The \(t\)-th mismatch has measure at most \(\ell_t\), because \(D_{t-1}\)
refines \(D_s\) and measure is preserved.  Starting points in \(B_s\) cost
at most \(\beta_s\).  For an inverse step, change variables to obtain

\[
 \mu\{x\in B_s^c:D_s(k_t^{-1}x)\ne D_s(x)\}
 =\mu\{x\in B_s^c:D_s(k_tx)\ne D_s(x)\},             \tag{4.20}
\]

so the same telescoping bound holds backwards.

Consequently the exact metric estimates (4.9) become

\[
 \begin{aligned}
 \mu(g_mA_j\triangle g_sA_j)&\le\beta_s+\Lambda_s,\\
 \mu(g_m^{-1}A_j\triangle g_s^{-1}A_j)
   &\le\beta_s+\Lambda_s\qquad(j\le s),              \tag{4.21}
 \end{aligned}
\]

and the coding bound (4.12) becomes
\(\Phi_{M_r}(\beta_s+\Lambda_s)\).  Thus

\[
 \beta_s\to0,\qquad \sum_t\ell_t<\infty              \tag{4.22}
\]

still gives a genuine limiting automorphism and the same conditional
all-order conclusion.  The nested core may remain nonsummable.

This hybrid removes the exact \(C\)-cell equality on \(B_s^c\), but it does
not automatically remove every exact constraint caused by sealing \(B_s\).
For \(kQ=W\) and \(kB_s=B_s\), one still needs

\[
 \mu(B_s^e\cap Q_a)=\mu(B_s^e\cap W_a)
 \quad(e\in\{0,1\},a\in A),                          \tag{4.23}
\]

where \(B_s^1=B_s\) and \(B_s^0=B_s^c\).  Assuming these slice laws agree,
the exact least outside control leakage is the atomwise maximal-coupling
quantity

\[
 L_{\rm out}
 =\sum_a\mu(B_s^c\cap Q_a)\,
 \operatorname{TV}\!\left(
  \mathcal L(C\mid B_s^c,Q=a),
 \mathcal L(C\mid B_s^c,W=a)\right).                \tag{4.24}
\]

Terms with zero common slice-label mass are omitted.

This follows by coupling the two conditional \(C\)-distributions separately
inside each sealed slice and common target label, exactly as in Theorem 1.2.
It also proves optimality.

The general finite legal choice is slice-relative.  For the realized source
\(Q\), put

\[
 p_a^e={\mu(B_s^e\cap Q_a)\over\mu(B_s^e)}
 \quad\text{when }\mu(B_s^e)>0,                     \tag{4.24a}
\]

and, inside each sealed slice \(B_s^e\), choose \(W\) conditionally
independent of \(C\) with law \(p^e\).  Then (4.23) holds exactly.  For a
fixed horizon translated to time \(n\), mixing of \(T^n\mathcal R\) against
the fixed partition \(C\vee\{B_s,B_s^c\}\) makes the source conditional
\(C\)-laws tend to the slice \(C\)-laws, so (4.24) tends to zero.  Thus a
prescribed leakage value \(\ell_t\) can be met after the finite state,
horizon, and tolerance are frozen.

This slice-relative \(W\) is an abstract atomwise fresh target chosen after
the time \(n\) is known.  It need not be a partition of one preassigned
unused product coordinate.  If one insists instead that \(W\) be fixed and
independent of \(C\vee\{B_s,B_s^c\}\) with one global law \(p\), one must
add the exact condition

\[
 \mu(B_s^e\cap Q_a)=\mu(B_s^e)p_a\quad(e,a),          \tag{4.24b}
\]

which qualitative mixing only approximates.  This is a separate product
chart provenance obstruction.

In either version, choosing a prescribed summable value \(\ell_t\) returns
to the exact threshold order

\[
 \text{freeze }(C,B_s,L,\ell_t)
 \quad\longrightarrow\quad
 \text{choose a start beyond its mixing threshold}.                 \tag{4.25}
\]

At consecutive starts that threshold is state- and horizon-dependent and
is not supplied by qualitative mixing; this is precisely the R-637
self-fitting horizon problem.  The hybrid also does not beat the retained
past wall once the current control retains a growing consecutive past with
error \(\varepsilon_s\to0\), but the exact coupling constant depends on
which of the two target versions above is used.

Refine the current control by the sealed-slice bit
\(E_s=1_{B_s}\), and write
\(\widetilde C_s=C_s\vee\sigma(E_s)\); this adds no mismatch because
\(k_sB_s=B_s\).  If the target is globally fresh from this refined control,
then the original coupling bound is

\[
 \beta_s+\ell_s
 \ge \eta(\widetilde C_s,g_{s-1}T^{a_s}\mathcal P)
 \ge \alpha-2\varepsilon_s.                         \tag{4.26}
\]

For the general slice-relative target, the middle joint law need not be a
global product.  Conditional independence given \(E_s\) and contraction of
total variation give the sharp universal estimate

\[
 \operatorname{TV}\!\left(
  \mathcal L(\widetilde C_s,W_s),
  \mathcal L(\widetilde C_s)\otimes\mathcal L(W_s)
 \right)
 \le 2\beta_s(1-\beta_s).                            \tag{4.26a}
\]

Indeed, before applying the two conditional sampling kernels, the two laws
are respectively the diagonal coupling and the independent coupling of two
Bernoulli\((\beta_s)\) slice bits, whose total variation distance is
\(2\beta_s(1-\beta_s)\).  The triangle inequality between the source joint
law, this slice-relative target joint law, and the product law now gives the
fully explicit coupling triangle

\[
 \begin{aligned}
 \beta_s+\ell_s
 &\ge \operatorname{TV}\!\left(
     \mathcal L(\widetilde C_s,g_{s-1}T^{a_s}\mathcal P),
     \mathcal L(\widetilde C_s,W_s)\right)\\
 &\ge \eta(\widetilde C_s,g_{s-1}T^{a_s}\mathcal P)
       -2\beta_s(1-\beta_s)\\
 &\ge \alpha-2\varepsilon_s-2\beta_s(1-\beta_s).
 \end{aligned}                                                        \tag{4.26b}
\]

The first inequality uses the actual recoding coupling: its second label is
matched exactly, its refined-control label can differ on all of \(B_s\) and
on at most \(\ell_s\) of \(B_s^c\), and those two regions are disjoint.
Rearranging gives

\[
 (3-2\beta_s)\beta_s+\ell_s
 \ge \alpha-2\varepsilon_s.                         \tag{4.26c}
\]

The correction from (4.26) to (4.26c) is necessary.  On a two-atom model
take \(C_s=Q_s=W_s=E_s\), \(\mu(E_s=1)=\beta_s<1/2\), \(k_s\) equal to the
identity, and \(\ell_s=0\).  This is a legal slice-relative target and
\(\eta(E_s,E_s)=2\beta_s(1-\beta_s)>\beta_s\), so the globally fresh bound
in (4.26) would be false in this version.  Equality holds in (4.26a), which
also verifies the constant used in the triangle estimate.

Thus in either target version \(\beta_s\to0\) and summable (hence vanishing)
\(\ell_s\) are incompatible with such monotone consecutive coding whenever
the entropy deficit is positive.  Section 5.1 verifies that the nested fusion
controls still retain a slowly growing past even after the summable leakages
are included.  The Markov example alone does not exclude this approximate
hybrid; equations (4.25)--(4.26c) and that retained-past audit identify its
actual threshold and row-rate obstructions.

---

## 5. Consecutive starts force a uniform reservoir on retained pasts

The preceding fusion theorem is valid but its natural stage construction is
incompatible with shrinking reservoirs on entropy-deficient names.

For finite partitions \(R,Q\), write

\[
 \eta(R,Q)={1\over2}\sum_{r,a}
 |\mu(R_r\cap Q_a)-\mu(R_r)\mu(Q_a)|.                \tag{5.1}
\]

The quantity cannot increase under coarsening either argument.

### Lemma 5.1 (entropy deficit forces TV dependence)

Let \(\mathcal P\) have \(M\ge2\) positive atoms and put

\[
 \mathcal P^-_L=\bigvee_{j=1}^LT^{-j}\mathcal P,qquad
 h(T,\mathcal P)=\lim_{L\to\infty}
 H(\mathcal P\mid\mathcal P^-_L).                   \tag{5.2}
\]

Then

\[
 H(\mathcal P)-H(\mathcal P\mid\mathcal P^-_L)
 \le \Phi_M\bigl(\eta(\mathcal P^-_L,\mathcal P)\bigr).            \tag{5.3}
\]

If

\[
 I_\infty:=H(\mathcal P)-h(T,\mathcal P)>0,          \tag{5.4}
\]

there are \(L_0\) and

\[
 \alpha=\Phi_M^{-1}(I_\infty/2)>0                  \tag{5.5}
\]

such that

\[
 \eta(\mathcal P^-_L,\mathcal P)\ge\alpha
 \quad(L\ge L_0).                                  \tag{5.6}
\]

Here and below the inverse is the monotone generalized inverse

\[
 \Phi_M^{-1}(u):=\inf\{t\in[0,1-1/M]:\Phi_M(t)\ge u\},
 \qquad 0\le u\le\log M.                            \tag{5.6a}
\]

#### Proof

Let \(p\) be the law of \(\mathcal P\), and let \(p^r\) be its conditional
law on an atom \(r\) of \(\mathcal P^-_L\), of weight \(w_r\).  Then

\[
 \eta(\mathcal P^-_L,\mathcal P)
 =\sum_rw_r\operatorname{TV}(p^r,p).                 \tag{5.7}
\]

The sharp finite-alphabet entropy-continuity bound gives

\[
 |H(p^r)-H(p)|\le
 \Phi_M(\operatorname{TV}(p^r,p)).                  \tag{5.8}
\]

The function \(\Phi_M\) is concave and nondecreasing.  Hence Jensen gives

\[
 \begin{aligned}
 H(p)-\sum_rw_rH(p^r)
 &\le\sum_rw_r|H(p)-H(p^r)|\\
 &\le\Phi_M\left(\sum_rw_r\operatorname{TV}(p^r,p)\right),
 \end{aligned}                                                        \tag{5.9}
\]

which is (5.3).  The left side tends to \(I_\infty\), proving
(5.5)--(5.6).  \(\square\)

For a nontrivial finite partition in a zero-entropy system,
\(h(T,\mathcal P)=0<H(\mathcal P)\), so (5.6) always applies.

The estimate is robust under approximate retained coding.  If
\(\widehat R\) is \(C\)-measurable and has the same labels as \(R\), with

\[
 \mu\{\widehat R\ne R\}\le\varepsilon,              \tag{5.10}
\]

then data processing and two triangle inequalities in total variation give

\[
 \eta(C,Q)\ge\eta(\widehat R,Q)
 \ge\eta(R,Q)-2\varepsilon.                         \tag{5.11}
\]

### Theorem 5.2 (uniform reservoir wall for monotone no-gap coding)

Suppose a stage target \(Q_s\) contains, as a label coarsening, the next
name \(g_{s-1}T^{a_s}\mathcal P\).  Suppose the current control \(C_s\)
contains a labeled code for the preceding \(L_s\) consecutive names, with
pointwise label error at most \(\varepsilon_s\), where

\[
 L_s\to\infty,\qquad\varepsilon_s\to0.               \tag{5.12}
\]

Let \(W_s\perp C_s\) have the same labeled law as \(Q_s\).  Every
automorphism \(k_s\) which maps \(Q_s\) exactly to \(W_s\), preserves its
physical exception \(E_s\), and changes the \(C_s\)-label only in \(E_s\)
satisfies

\[
 \mu(E_s)\ge\alpha-2\varepsilon_s                   \tag{5.13}
\]

for all large \(s\), with \(\alpha>0\) from (5.5).  In particular
\(\mu(E_s)\not\to0\).

#### Proof

Coarsen \(Q_s,W_s\) to the next \(\mathcal P\)-label.  The coarsened fresh
target remains independent of \(C_s\).  Equations (2.15), (5.11), stationarity,
and invariance under \(g_{s-1}\) give

\[
 \begin{aligned}
 \mu(E_s)
 &\ge\eta(C_s,g_{s-1}T^{a_s}\mathcal P)\\
 &\ge\eta(\mathcal P^-_{L_s},\mathcal P)-2\varepsilon_s
 \ge\alpha-2\varepsilon_s.
 \end{aligned}                                                        \tag{5.14}
\]

\(\square\)

### 5.1 The nested fusion hypotheses automatically retain such a past

This is not merely an artificially strong control choice.  Under the
no-gap hypotheses of Theorem 4.3, after stage \(r\),

\[
 g_r\mathcal Q_r=\mathcal W_r.                       \tag{5.15}
\]

At the beginning of stage \(s>r\), cumulative confinement gives a labeled
disagreement between \(g_{s-1}\mathcal Q_r\) and \(\mathcal W_r\) contained
in \(B_r\).  Because the reservoirs are nested, joining the codes for

\[
 r=t,t+1,\ldots,s-1                                  \tag{5.16}
\]

creates a disagreement contained in
\(\bigcup_{r=t}^{s-1}B_r=B_t\), not in a sum of exceptions.  Choose, for
example, \(t=\lfloor s/2\rfloor\).  The joined intervals in (5.16) are a
consecutive immediate past of length at least \(s-t\to\infty\), while its
control-measurable \(W\)-code has error at most

\[
 \mu(B_t)=\beta_t\longrightarrow0.                  \tag{5.17}
\]

Thus (5.12) follows from the very nesting that made the nonsummable Cauchy
argument work.  Theorem 5.2 then contradicts shrinking current reservoirs
whenever \(I_\infty>0\).

The same conclusion survives the hybrid of Section 4.2.  At the beginning
of stage \(s\), the code from stage \(r<s\) has error at most
\(\beta_r+\Lambda_r\).  For the join of the last \(K\) stage codes, nesting
and the union bound improve the naive sum to

\[
 \varepsilon_{s,K}
 \le \beta_{s-K}+\sum_{r=s-K}^{s-1}\Lambda_r
 \le \beta_{s-K}+K\Lambda_{s-K}.                     \tag{5.17a}
\]

Because \(\beta_n\to0\) and \(\Lambda_n\downarrow0\), one can choose
\(K_s\to\infty\), \(K_s\le s/2\), with

\[
 K_s\Lambda_{s-K_s}\to0.                             \tag{5.17b}
\]

For example, take the integer part of the smaller of \(s/2\) and
\(\Lambda_{\lfloor s/2\rfloor}^{-1/2}\), with the evident convention when
that tail is zero.  Then (5.17a) tends to zero, while the last \(K_s\)
nonempty no-gap intervals contain an immediate past of length at least
\(K_s\to\infty\).  Thus summable outside leakage does not evade Theorem
5.2; it only changes how slowly the retained-past horizon may be taken.

For a symmetric Markov chain from (3.12), the obstruction is visible after
only one retained symbol:

\[
 \eta(X_{-1},X_0)={|\lambda|\over2}.                 \tag{5.18}
\]

So a natural no-gap monotone code needs reservoir mass at least
\(|\lambda|/2\) (up to the approximation error), even though the system is
exponentially mixing of every order.  For an iid Bernoulli generator the
quantity is zero, and this particular wall disappears.  The obstruction is
therefore a wall for this coding mechanism, not an invariant obstruction to
multiple mixing.

### 5.2 Consecutive horizons and the threshold quantifiers

For a frozen finite control \(C\), frozen finite horizon partition
\(R_L\), and tolerance \(\epsilon\), mixing gives a finite threshold

\[
 \tau(L;C,R_L,\epsilon)<\infty
 \quad\text{such that}\quad
 \eta(C,T^aR_L)<\epsilon\quad(a\ge\tau).             \tag{5.19}
\]

It chooses the start after \((L,C)\) have been fixed.  A no-gap fusion has

\[
 a_{s+1}=a_s+L_s+1,                                  \tag{5.20}
\]

so the next start is already the preceding endpoint, while the next control,
chart, reservoir, and threshold depend on the correction chosen at the
current horizon.  Qualitative mixing contains no self-fitting assertion for
this recurrence.  In the sealed-reservoir version it does not even give the
exact equalities (3.4).  The retained-past bound above shows that on the
zero-entropy stress the desired small dependence at the prescribed no-gap
start is actually false, not merely unproved by a rate argument.

Leaving a large gap permits (5.19) to be used after the state is frozen, but
then the certified intervals do not cover every sufficiently late time and
do not prove (4.14).  Increasing or signed finite shapes are legal only when
each whole finite shape is fixed before its common translation is selected;
mixing has no uniform statement for a moving diameter.

---

## 6. Stress tests and strength classification

### 6.1 Bernoulli

In the standard iid time-coordinate chart, a finite past cylinder \(C\), a
disjoint future cylinder \(Q\), and a disjoint fresh coordinate target \(W\)
have identical \(C\)-cell laws exactly.  The empty reservoir is legal, and
an atomwise automorphism preserving \(C\) maps \(Q\) to \(W\).  Consecutive
disjoint iid blocks therefore pass the finite and no-gap balance tests.  This
is consistent with the standard Bernoulli chart already satisfying the
desired deletion-tail property.

The conclusion is not uniform over arbitrary Bernoulli observables or
arbitrary preassigned reservoirs.  Infinite-coordinate controls need not
become exactly independent at any finite shift, and the Markov presentation
of a Bernoulli automorphism can have the retained-past wall (5.18).  A proof
for general mixing cannot import exact disjoint-coordinate independence.

### 6.2 Zero entropy

For every nontrivial finite \(\mathcal P\) in a zero-entropy system,
\(I_\infty=H(\mathcal P)>0\).  Hence Theorem 5.2 gives a uniform positive
reservoir lower bound.  This applies in particular to nontrivial
zero-entropy mixing finite-generator and rank-one stresses.  It does not
disprove the existence of some product chart satisfying the deletion-tail
property; it disproves the monotone retained-past shrinking-reservoir
construction.

### 6.3 Typewriter and nonsummable schedules

The nested \(B_s=[0,1/s]\) example proves that nonsummability is not itself
an obstruction.  The nonnested bit-flip typewriter proves that
\(\mu(B_s)\to0\) without cumulative confinement is insufficient.  The
needed invariant is the physical containment of every whole tail product,
not the sizes of successive change events.

### 6.4 Inverse controls

Controlling old labels only in the forward direction proves convergence of
selected images but not convergence in the automorphism group.  The cyclic
coordinate-permutation example after Theorem 4.2 has an endomorphism as its
one-sided limit.  A legal fusion must put both \(A_j\) and \(g_sA_j\) into
finite controls, or otherwise verify the two lines of (4.9).

### 6.5 Exact classification

* **Unconditional finite theorem:** Theorems 1.2, 2.1, and 2.2 are exact
  necessary-and-sufficient localized recoding results.
* **What twofold mixing supplies:** For every frozen finite horizon and
  finite control, it supplies arbitrarily small freely roaming reservoirs,
  and it supplies restricted flow capacity under a fixed full-slack
  hypothesis.  It does not supply exact balance on a sealed complement.
* **Conditional theorem-strength result:** Theorems 4.2--4.3 show that a
  nested physical-reservoir schedule would converge without summability and
  would imply every finite mixing order with the full arbitrary signed
  pairwise-separated quantifiers (4.16).
* **Summable-leakage hybrid:** Replacing exact outside-label preservation by
  leakage \((\ell_s)\in\ell^1\) changes every forward and inverse tail bound
  from \(\beta_s\) to
  \(\beta_s+\sum_{t>s}\ell_t\).  It is a valid conditional fusion, but legal
  consecutive stages still require the state-dependent mixing thresholds,
  exact sealed-slice label balance, and the retained-past row-rate bound.
* **Falsified implementation:** A schedule which uses fresh independent
  targets, consecutive no-gap blocks, monotonically retained old block
  codes, and reservoirs of mass tending to zero is impossible for every
  entropy-deficient finite name, hence for every nontrivial zero-entropy
  stress.
* **Remaining possibility:** One would have to abandon monotone retained-past
  protection and jointly move old and new predictors while retaining only
  their eventual componentwise errors, or prove an exact self-fitting
  reservoir-balancing theorem beyond qualitative mixing.  Either input is
  already of order-closing strength; neither is proved here.

The companion executable `verify_r649_nested_reservoir.py` checks the exact
integer min-cost-flow formulation, both sharp constants, a restricted
capacity failure, the sealed Markov discrepancy, the slice-relative coupling
correction, and the nonnested typewriter ledger.
