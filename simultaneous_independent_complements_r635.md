# R-635 — Simultaneous independent complements and the one-chart wall

**Status.** Completed/registered and independently audited.  The
finite low-influence recoding theorem, its exact constants, the controlled
finite-window Baire theorem, the shared-source implication, and the
zero-entropy summability obstruction are proved below.  No single product
chart with the required eventual-tail property is constructed for an
arbitrary mixing automorphism, and no unrestricted multiple-mixing theorem
is claimed.

## 0. Verdict

Let \((X,\mathcal B,\mu,T)\) be an invertible mixing automorphism of a
standard nonatomic probability space.  A **product chart** is a
measure-space isomorphism

\[
 h:X\longrightarrow([0,1]^{\mathbb N},\lambda^{\mathbb N}).
\]

Write \(\xi_i=\operatorname {pr}_i\circ h\) and

\[
 \mathcal A_i=\sigma(\xi_j:j\ne i).                    \tag{0.1}
\]

The proposed one-chart property is

\[
 \boxed{\quad
 H_\mu(T^n\mathcal P\mid\mathcal A_i)\longrightarrow0
 \quad(n\to+\infty)
 \quad}                                                \tag{SC}
\]

for every fixed \(i\) and every finite measurable partition
\(\mathcal P\).  Here \(T^n\mathcal P=\{T^nP:P\in\mathcal P\}\).

The exact conclusions are these.

1. **(SC) is already a closing mechanism.**  The product deletion
   algebras have trivial completed intersection.  Their conditional
   expectations are self-adjoint bistochastic Markov operators and (SC)
   has exactly the orientation

   \[
    U^{-n}E_{\mathcal A_i}U^n\longrightarrow I
    \quad\hbox{strongly},\qquad Uf=f\circ T^{-1}.       \tag{0.2}
   \]

   The shared-source coupling then proves mixing of every finite order,
   including arbitrary signed pairwise-separated rows.  Section 1 gives
   the proof rather than citing this as a black box.

2. **Every finite joint law has an exact robust product encoding.**  If a
   joint target has \(M\) positive-probability values and \(d\ge2\), cut
   the normalized sum of \(d\) iid Gaussians at its Gaussian quantiles.
   This realizes every atom probability exactly.  Deleting any one of the
   \(d\) coordinates has classification error at most

   \[
    \delta_{M,d}:=\min\left\{1,{M-1\over\pi\sqrt{d-1}}\right\},           \tag{0.3}
   \]

   independent-coordinate resampling changes the joint category with
   probability at most \(2\delta_{M,d}\), and Fano gives

   \[
    H(Q\mid\mathcal A_i)
       \le h_2(\bar\delta)+\bar\delta\log(M-1),
    \quad
    \bar\delta=\min\{\delta_{M,d},1-1/M\}.             \tag{0.4}
   \]

   Atomwise isomorphisms transfer this coding to an arbitrary finite joint
   partition on \(X\) while retaining a full generating product chart.
   This is one chart for one finite joint target, not a compatible chart
   for an infinite orbit tail.

3. **Mixing and fiberwise rearrangements give exactly finite windows.**
   In the Polish space of product charts, for every finite coordinate set,
   finite partition, accuracy, lower time cutoff, and window length, the
   charts having some later good window are open dense.  Hence a residual
   chart has arbitrarily late good intervals of every prescribed finite
   length.  The proved quantifiers are

   \[
   \forall L\ \forall M_0\ \exists N\ge M_0\
      \forall\,0\le r\le L:
      H(T^{N+r}\mathcal P\mid\mathcal A_i)<\varepsilon. \tag{0.5}
   \]

   They are not

   \[
   \exists N\ \forall n\ge N:
      H(T^n\mathcal P\mid\mathcal A_i)<\varepsilon.    \tag{0.6}
   \]

   The quantifier exchange from (0.5) to (0.6) is the first exact gap.

4. **Compactness does not repair compatibility.**  Graphs of product
   charts can converge to a nondeterministic product coupling; iid output
   coordinates survive while their measurability from, and generation of,
   the source are lost.  A Bernoulli shift of charts gives the explicit
   example.  Generation and the graph property are not weakly closed.

5. **Marginal independence is orthogonal to deletion influence.**  Exact
   parity is independent of every proper coordinate set but has maximal
   deletion entropy.  Conversely, majority of independent pair parities
   is exactly independent of each individual raw coordinate and has
   deletion entropy of order \(d^{-1/2}\).  The moving one-time pad
   \(Y_n=U_1\oplus U_{n+1}\) is asymptotically independent of every fixed
   event while deletion of \(U_1\) remains maximal.  A linear rechart makes
   that particular sequence fresh, showing that it is a fixed-chart stress,
   not a chart-invariant obstruction.

6. **Zero entropy forces any successful recovery to be slow.**  For a
   finite zero-entropy generator, every remote future half-line is the
   whole algebra.  If the conditional entropies in (SC), or the genuine
   heat-bath disagreement probabilities, were summable in \(n\) for even
   one deletion algebra, that algebra would equal \(\mathcal B\), which is
   impossible for an atomless product coordinate.  Thus a hypothetical
   chart on a zero-entropy mixing rank-one stress must have nonsummable
   deletion errors for every coordinate.  This blocks diagonal arguments
   that secretly choose summable accuracies, but does not disprove (SC).

The finite theorem therefore is not the missing ingredient.  The missing
statement is one infinite, generating, product chart satisfying the
ordinary eventual-tail limit (SC) simultaneously.  By item 1, proving that
statement from twofold mixing is theorem-strength: it proves the full
Rokhlin conclusion.

---

## 1. Product complements and the exact Markov closing theorem

All sigma-fields below are completed modulo null sets.  Logarithms are
natural unless a base is displayed.

### 1.1 The intersection really is trivial

Let \(\Omega=[0,1]^{\mathbb N}\), let \(\zeta_i\) be its coordinate maps,
and put

\[
 \mathcal C_i=\sigma(\zeta_j:j\ne i),\qquad
 \mathcal F_m=\sigma(\zeta_1,\ldots,\zeta_m).          \tag{1.1}
\]

### Lemma 1.1 (independent-complement intersection)

\[
 \bigcap_{i\ge1}\mathcal C_i=\{\varnothing,\Omega\}
 \quad\hbox{modulo }\lambda^{\mathbb N}.              \tag{1.2}
\]

Equivalently,

\[
 \bigcap_{i\ge1}L^2(\mathcal C_i)=\mathbb C1.         \tag{1.3}
\]

#### Proof

Let \(f\) belong to every \(L^2(\mathcal C_i)\), and put
\(f_m=E(f\mid\mathcal F_m)\).  Product conditional expectations commute,
and for each \(i\le m\),

\[
 f_m\in L^2(\mathcal F_m\cap\mathcal C_i)
      =L^2(\sigma(\zeta_j:1\le j\le m,\ j\ne i)).      \tag{1.4}
\]

A function of \((\zeta_1,\ldots,\zeta_m)\) which is measurable after
deleting each one of these \(m\) independent coordinates is constant.
One can see this by applying the coordinate expectations successively, or
by the finite product Hoeffding decomposition.  Hence \(f_m=\int f\) for
every \(m\).  The increasing martingale theorem gives
\(f_m\to f\) in \(L^2\), so \(f\) is constant. \(\square\)

Pulling (1.2) back by any product chart proves

\[
 \bigcap_i\mathcal A_i\text{ is trivial}.             \tag{1.5}
\]

Each \(E_i:=E_{\mathcal A_i}\) is a positive unital self-adjoint
contraction with \(E_i1=1\), hence a bistochastic Markov operator.  In
product coordinates its coupling keeps every coordinate except \(i\) and
resamples coordinate \(i\) independently.

### 1.2 Orientation of conditional entropy

Use the Koopman convention

\[
 Uf=f\circ T^{-1}.                                    \tag{1.6}
\]

Orthogonal projection onto a transported subalgebra gives

\[
 U^{-n}E_{\mathcal A}U^n=E_{T^{-n}\mathcal A}.        \tag{1.7}
\]

Invariance of conditional entropy under \(T^n\) gives

\[
 H(\mathcal P\mid T^{-n}\mathcal A)
   =H(T^n\mathcal P\mid\mathcal A).                  \tag{1.8}
\]

Thus the displayed orientation in (SC) is exactly the positive one-sided
strong-homoclinic orientation in (0.2).

For completeness, if \(B\in\mathcal B\) and
\(p=E(1_B\mid\mathcal A)\), then

\[
 \|1_B-E_{\mathcal A}1_B\|_2^2=\int p(1-p),
 \qquad
 H(\{B,B^c\}\mid\mathcal A)=\int h_2(p).             \tag{1.9}
\]

Since \(p(1-p)\le h_2(p)\), (SC) for binary partitions implies
strong convergence on indicators, hence on simple functions and then all
of \(L^2\).  Conversely, strong convergence on every indicator implies
entropy convergence for every finite partition by convergence in
probability and bounded convergence.  Therefore (SC) and (0.2) are
equivalent.

### 1.3 Shared-source proof, including arbitrary signed rows

The following is the exact implication needed here.

### Theorem 1.2 (independent complements close every finite order)

Let \(T\) be invertible.  Suppose there is a product chart satisfying
(SC).  Then \(T\) mixes of every finite order.  In particular, for every
\(r\ge2\), bounded \(f_0,\ldots,f_{r-1}\), and integer array
\(n_{j,m}\) with

\[
 |n_{j,m}-n_{k,m}|\longrightarrow\infty\quad(j\ne k), \tag{1.10}
\]

one has

\[
 \int\prod_{j=0}^{r-1} f_j(T^{n_{j,m}}x)\,d\mu(x)
 \longrightarrow\prod_{j=0}^{r-1}\int f_j\,d\mu.     \tag{1.11}
\]

#### Proof

By (1.5), (1.7), and (SC), the countable self-adjoint family
\(\{E_i:i\ge1\}\) satisfies

\[
 U^{-n}E_iU^n\to I\text{ strongly for every fixed }i,
 \qquad
 \bigcap_i\ker(E_i-I)=\mathbb C1.                    \tag{1.12}
\]

If desired, the whole family packs into one reversible step.  For any
\(p_i>0\), \(\sum_ip_i=1\), put \(K=\sum_ip_iE_i\).  Truncation of the
probability sum gives \(U^{-n}KU^n\to I\) strongly, while

\[
 \langle(I-K)f,f\rangle
   =\sum_ip_i\|f-E_if\|_2^2                           \tag{1.12a}
\]

shows \(\ker(K-I)=\mathbb C1\).  Thus neither countability nor
synchronizing the family is an additional gap.

We prove (1.11) by induction on \(r\).  From any subsequence of the array,
pass to a further subsequence on which the order of the finitely many roles
is fixed.  Translate all times by the largest time and relabel.  The graph
law then has the form

\[
 \lambda_m=\operatorname {Law}
  (x,T^{-d_{1,m}}x,\ldots,T^{-d_{r-1,m}}x),            \tag{1.13}
\]

where every \(d_{j,m}\to+\infty\) and the remote row remains pairwise
separated.  Take a weak cluster \(\lambda\).  By induction, its remote
\((r-1)\)-coordinate marginal is \(\mu^{r-1}\); for \(r=2\) this is just
the one-coordinate marginal and needs no separate hypothesis.

Fix \(i\), and let \(q_i(x,dy)\) be the resampling kernel of \(E_i\).
Because its sampled marginal is \(\mu\), the graph integral is exactly

\[
 \int\mu(dx)q_i(x,dy)\,
       f_0(y)\prod_{j=1}^{r-1}f_j(T^{-d_{j,m}}y).       \tag{1.14}
\]

Use the same sampled point \(y\) for all roles.  Telescope the remote
factors in (1.14) from \(T^{-d_{j,m}}y\) to
\(T^{-d_{j,m}}x\).  Apart from the fixed product of the other sup norms,
the \(j\)-th error is at most

\[
 \left(\int
 |f_j(T^{-d_{j,m}}y)-f_j(T^{-d_{j,m}}x)|^2
 \,d\mu(x)q_i(x,dy)\right)^{1/2}.                    \tag{1.15}
\]

Its square is

\[
 2\|f_j\|_2^2
 -2\operatorname {Re}
   \langle U^{-d_{j,m}}E_iU^{d_{j,m}}f_j,f_j\rangle,
                                                               \tag{1.16}
\]

which tends to zero by (1.12).  Hence

\[
 \lambda(f_0\otimes F)=\lambda(E_if_0\otimes F)       \tag{1.17}
\]

for every bounded remote tensor \(F\), and hence every bounded remote
function by a monotone-class argument.

Let \(h(x_0)=E_\lambda(F\mid x_0)\).  Equation (1.17) says
\(E_i^*h=h\).  The operators are self-adjoint and their common fixed space
is constant, so \(h\) is constant.  Together with the product remote
marginal, this gives \(\lambda=\mu^r\).

Every subsequence has a further subsequence with only the product cluster;
therefore the original signed row converges. \(\square\)

The common source in (1.14) is essential.  Independently resampling a new
coordinate for each role would not preserve the original graph integral
and does not prove (1.17).

### 1.4 A countable observable test is enough

Choose a countable Boolean algebra dense in the measure algebra and list
its finite labeled partitions as \((\mathcal P_s)_{s\ge1}\).  Suppose (SC)
holds for these partitions.  Given any labeled \(M\)-atom partition
\(\mathcal P\), choose \(\mathcal Q=\mathcal P_s\) with the same labels and

\[
 \eta=\mu\{\mathcal P(x)\ne\mathcal Q(x)\}
       ={1\over2}\sum_{a=1}^M\mu(P_a\triangle Q_a)     \tag{1.18}
\]

arbitrarily small.  For every subalgebra \(\mathcal A\),

\[
 H(\mathcal P\mid\mathcal A)
 \le H(\mathcal Q\mid\mathcal A)
       +h_2(\eta)+\eta\log(M-1).                      \tag{1.19}
\]

Apply (1.19) after \(T^n\) and let first \(n\), then \(\eta\), tend to the
appropriate limits.  Thus no uncountable Baire intersection over all
partitions is needed.

---

## 2. Exact finite Gaussian recoding

This section separates the completely solvable finite problem from the
infinite compatibility problem.

### 2.1 The coding and its deletion decoder

Let \(p=(p_1,\ldots,p_M)\), where every \(p_a>0\) and
\(\sum_ap_a=1\).  Put

\[
 c_a=\sum_{b\le a}p_b,\qquad
 q_a=\Phi^{-1}(c_a)\quad(1\le a<M),                   \tag{2.1}
\]

with \(q_0=-\infty,q_M=+\infty\).  On the product space take iid standard
Gaussians \(Z_1,\ldots,Z_d\), \(d\ge2\), and define

\[
 V={1\over\sqrt d}\sum_{j=1}^d Z_j,
 \qquad
 Q=a\quad\Longleftrightarrow\quad q_{a-1}<V\le q_a.   \tag{2.2}
\]

Since \(V\sim N(0,1)\), \(P(Q=a)=p_a\) exactly, with no rationality,
central-limit, or correction error.

For a prescribed coordinate \(i\le d\), put

\[
 V_{-i}={1\over\sqrt d}\sum_{j\ne i}Z_j
       \sim N\left(0,{d-1\over d}\right),             \tag{2.3}
\]

and let \(\widehat Q_i\) cut \(V_{-i}\) at the same thresholds \(q_a\).
This decoder is measurable after deleting \(Z_i\).

### Theorem 2.1 (fully quantified finite recoding)

For every \(i\le d\),

\[
 P(Q\ne\widehat Q_i)
 \le {M-1\over\pi\sqrt{d-1}}.                         \tag{2.4}
\]

If \(Z_i'\) is an independent standard Gaussian and \(Q^{(i)}\) is formed
after replacing \(Z_i\) by \(Z_i'\), then

\[
 P(Q\ne Q^{(i)})
 \le {2(M-1)\over\pi\sqrt{d-1}}.                     \tag{2.5}
\]

Let \(\mathcal A_i^Z=\sigma(Z_j:j\ne i)\), let

\[
 \delta=\min\left\{1,{M-1\over\pi\sqrt{d-1}}\right\},
 \qquad \bar\delta=\min\{\delta,1-1/M\}.             \tag{2.6}
\]

Then

\[
 H(Q\mid\mathcal A_i^Z)
 \le h_2(\bar\delta)+\bar\delta\log(M-1).            \tag{2.7}
\]

For \(M=1\), all three quantities are zero and the logarithmic formula is
read as zero.

#### Proof

The density of \(V_{-i}\) has supremum

\[
 \|f_{-i}\|_\infty=\sqrt{d\over2\pi(d-1)}.           \tag{2.8}
\]

For one threshold \(q_a\), disagreement between the two threshold tests
can occur only when \(q_a\) lies between \(V_{-i}\) and
\(V_{-i}+Z_i/\sqrt d\).  Conditional on \(Z_i=z\), this is an interval for
\(V_{-i}\) of length \(|z|/\sqrt d\).  Hence

\[
 \begin{aligned}
 P(q_a\text{ is crossed})
 &\le {E|Z_i|\over\sqrt d}\|f_{-i}\|_\infty\\
 &= {\sqrt{2/\pi}\over\sqrt d}
    \sqrt{d\over2\pi(d-1)}
  ={1\over\pi\sqrt{d-1}}.                            \tag{2.9}
 \end{aligned}
\]

Union over the \(M-1\) internal thresholds proves (2.4).  Both \(Q\) and
\(Q^{(i)}\) disagree with the same decoder based on \(V_{-i}\) with the
bound (2.4); the union bound proves (2.5).

Let \(e_*\) be the Bayes error for predicting \(Q\) from
\(\mathcal A_i^Z\).  Then \(e_*\le P(Q\ne\widehat Q_i)\) and always
\(e_*\le1-1/M\).  Fano's elementary decoder inequality gives

\[
 H(Q\mid\mathcal A_i^Z)
 \le h_2(e_*)+e_*\log(M-1).                           \tag{2.10}
\]

The right side is increasing on \([0,1-1/M]\), which proves (2.7).
\(\square\)

The \(d^{-1/2}\) rate is uniform in the atom probabilities.  Extreme atom
probabilities move the thresholds far into the tails but do not affect the
supremum-density argument.

### 2.2 Joint targets and component targets

Let \((Y^1,\ldots,Y^r)\) have an arbitrary finite joint law.  Treat its
positive-probability joint values as the \(M\) categories above, and let
\(Y^\ell=\psi_\ell(Q)\).  The construction realizes the entire joint law
exactly.  If \(Y^\ell\) has \(M_\ell\) values, the joint decoder induces a
decoder for \(Y^\ell\) with error at most (2.4), so

\[
 H(Y^\ell\mid\mathcal A_i^Z)
 \le h_2(\delta_\ell)+\delta_\ell\log(M_\ell-1),       \tag{2.11}
\]

where

\[
 \delta_\ell=
 \min\left\{{M-1\over\pi\sqrt{d-1}},1-{1\over M_\ell}\right\}.        \tag{2.12}
\]

When \(M_\ell=1\), the right-hand side of (2.11) is read as zero.

Thus one finite recoding handles any prescribed finite family
simultaneously; it does not require separate coordinates for separate
targets.

### 2.3 Heat-bath influence versus deletion entropy

For any finite random variable \(Q\) and subalgebra \(\mathcal A\), let
\(p_a=P(Q=a\mid\mathcal A)\).  If \(Q,Q'\) are conditionally iid over
\(\mathcal A\), define

\[
 r_\mathcal A(Q)=P(Q\ne Q')
   =E\left(1-\sum_ap_a^2\right),                       \tag{2.13}
\]

and let

\[
 e_\mathcal A(Q)=E(1-\max_ap_a)                       \tag{2.14}
\]

be the Bayes deletion error.  Pointwise,

\[
 1-\max_ap_a
 \le1-\sum_ap_a^2
 \le2(1-\max_ap_a).                                  \tag{2.15}
\]

Also, in natural units,

\[
 r_\mathcal A(Q)\le H(Q\mid\mathcal A)
 \le h_2(e_\mathcal A(Q))+e_\mathcal A(Q)\log(M-1).  \tag{2.16}
\]

The left inequality uses \(-\log t\ge1-t\).  Thus heat-bath mismatch,
Bayes deletion error, and conditional entropy vanish together for a fixed
finite alphabet, but they are not the same quantity.  Formula (2.5) is a
genuine resampling influence; formula (2.7) is conditional deletion
entropy.

### 2.4 Transfer to an arbitrary nonatomic space

Let \(\mathcal Q=(Q_1,\ldots,Q_M)\) be a finite labeled partition of the
standard nonatomic space \(X\), with \(\mu(Q_a)=p_a>0\).  On
\(\Omega=[0,1]^{\mathbb N}\), put

\[
 Z_j=\Phi^{-1}(u_j),\quad1\le j\le d,                 \tag{2.17}
\]

and let \(D_a\) be the Gaussian category event in (2.2).  Each normalized
space \((Q_a,\mu/p_a)\) and \((D_a,\lambda^{\mathbb N}/p_a)\) is a standard
nonatomic probability space.  Choose an isomorphism \(h_a:Q_a\to D_a\)
and take their disjoint union

\[
 h=\bigsqcup_{a=1}^M h_a:X\to\Omega.                  \tag{2.18}
\]

Then \(h\) is a measure-space isomorphism, its pulled-back coordinates are
iid uniform and generate all of \(\mathcal B\), and

\[
 h(Q_a)=D_a.                                          \tag{2.19}
\]

Consequently Theorem 2.1 applies to the original partition in this product
chart.  Zero-probability atoms are discarded before the construction and
may be restored as null atoms afterward.  If the entire space is trivial,
the conclusion is vacuous; the product-chart statement is intended for the
nonatomic case in the task.

This atomwise step is where exact law matching and full generation are
retained.  Merely constructing a random category of law \(p\) on an
external product space would not identify it with the given partition.

### 2.5 Exact binary audit

Atomless coordinates avoid every dyadic-probability issue.  If binary
coordinates are desired, expand each \(u_j\) into its nonterminating binary
digits \((B_{j,k})_{k\ge1}\), ignoring the null set of dyadic ambiguity.
The double array is iid fair and generates the same product algebra.

Deleting one digit leaves a larger algebra than deleting the whole uniform
coordinate containing it.  Therefore

\[
 H(Q\mid\sigma(B_{r,s}:(r,s)\ne(j,k)))
 \le H(Q\mid\sigma(u_r:r\ne j)),                      \tag{2.20}
\]

and the same monotonicity holds for the conditional-variance/heat-bath
energy.  Hence the exact arbitrary probabilities and the bound (2.7)
survive after flattening the double array to countably many binary
coordinates.  Digits belonging to unused uniform coordinates have zero
influence.  The intersection of all binary one-digit complements is
trivial by Lemma 1.1.  There is no hidden tail atom.

The cost is conceptual: one atomless coordinate becomes an infinite block
of bits.  Treating a finite binary word as though it could realize arbitrary
irrational atom probabilities would be incorrect.

---

## 3. Exact parity, one-time-pad, and robust-code stresses

These finite models show why marginal statements cannot replace conditional
deletion statements.

### 3.1 Bad parity: all proper marginals are perfect

Let \(U_1,\ldots,U_d\) be iid fair bits and

\[
 Y=U_1\oplus\cdots\oplus U_d.                          \tag{3.1}
\]

Then \(Y\) is independent of every proper subset of the raw coordinates.
Nevertheless, for
\(\mathcal A_i=\sigma(U_j:j\ne i)\),

\[
 H_2(Y\mid\mathcal A_i)=1,qquad
 P(Y\ne Y^{(i)})={1\over2},                           \tag{3.2}
\]

where \(Y^{(i)}\) uses a freshly resampled \(U_i\).  Thus even independence
from all information remaining after deletion means maximal uncertainty,
not recoverability.  This is the exact one-time-pad sector.

### 3.2 A robust code with the same local marginal invisibility

The opposite behavior is also possible with exactly equal one-coordinate
marginals.  Let \(m=2s+1\) be odd, take \(2m\) iid fair bits, put

\[
 V_j=U_{2j-1}\oplus U_{2j}\quad(1\le j\le m),
 \qquad
 Y=\operatorname {Maj}(V_1,\ldots,V_m).               \tag{3.3}
\]

Every raw bit \(U_k\) is independent of the entire parity vector
\((V_1,\ldots,V_m)\), hence is independent of \(Y\) exactly.  On deleting
one raw bit in pair \(j\), all other pair parities are known.  The majority
depends on the missing bit only when those other \(m-1\) votes tie.  Thus

\[
 H_2(Y\mid\mathcal A_k)
 ={\binom{m-1}{(m-1)/2}\over2^{m-1}},                 \tag{3.4}
\]

and

\[
 P(Y\ne Y^{(k)})
 ={1\over2}{\binom{m-1}{(m-1)/2}\over2^{m-1}}
 =O(m^{-1/2}).                                        \tag{3.5}
\]

Parity (3.1) and the robust code (3.3) both have locally equal conditional
marginals \(P(U_k=0\mid Y)=P(U_k=1\mid Y)=1/2\), yet their deletion
influences are opposite.  Local marginal equality, proper-coordinate
independence, and error-correcting deletion are three different properties.

### 3.3 A moving one-time pad

On iid fair bits \((U_j)_{j\ge1}\), define

\[
 Y_n=U_1\oplus U_{n+1}.                               \tag{3.6}
\]

For every fixed cylinder event \(C\), \(Y_n\) is independent of \(C\) for
all sufficiently large \(n\): condition on the finitely many coordinates
of \(C\), and the fresh fair bit \(U_{n+1}\) masks \(U_1\).  Approximation
of an arbitrary event by cylinders gives

\[
 P(C\cap\{Y_n=a\})-P(C)P(Y_n=a)\longrightarrow0.     \tag{3.7}
\]

Despite (3.7), in the displayed chart

\[
 H_2(Y_n\mid\mathcal A_1)=1,qquad
 P(Y_n\ne Y_n^{(1)})={1\over2}                       \tag{3.8}
\]

for every \(n\).  Mixing-style marginal independence points in the wrong
direction from deletion recovery.

This stress is not chart-invariant.  Put

\[
 \xi_1=U_1,qquad \xi_{n+1}=Y_n\quad(n\ge1).           \tag{3.9}
\]

The map is an invertible triangular linear map over \(\mathbb F_2\), so the
\(\xi_j\) are again iid fair and generate the whole algebra.  Now
\(Y_n=\xi_{n+1}\), and for every fixed \(i\), \(Y_n\) is
\(\mathcal A_i^\xi\)-measurable for all sufficiently large \(n\).
Equation (3.8) therefore refutes a fixed-chart inference from marginal
mixing; it does not refute the existence of an adapted chart.

---

## 4. What mixing and fiberwise rearrangement actually prove

The finite Gaussian theorem gives existence but not density near a
prescribed chart.  A separate controlled coupling lemma gives the precise
finite-window Baire statement.

### 4.1 Polish space of charts

Fix one reference product chart and identify \(X\) with
\(\Omega=[0,1]^{\mathbb N}\).  Every other chart is represented by an
automorphism \(g\in\operatorname {Aut}(\Omega,\lambda^{\mathbb N})\), with

\[
 \xi_j^g=u_j\circ g,qquad
 \mathcal A_i^g=g^{-1}\mathcal C_i.                   \tag{4.1}
\]

Use the usual weak Polish group topology.  For a countable generating
Boolean algebra \((D_r)\), one compatible metric is

\[
 d(g,h)=\sum_{r\ge1}2^{-r-1}
 \bigl(\mu(gD_r\triangle hD_r)
       +\mu(g^{-1}D_r\triangle h^{-1}D_r)\bigr).       \tag{4.2}
\]

Every point of this space is still an isomorphism, so independence and
generation of the coordinate family are automatic.  This is why Baire is
safer than taking weak limits of graph couplings.

For a fixed finite labeled partition \(\mathcal Q\),

\[
 H(\mathcal Q\mid\mathcal A_i^g)
 =H(g\mathcal Q\mid\mathcal C_i).                     \tag{4.3}
\]

If labeled \(M\)-atom partitions \(\mathcal R,\mathcal S\) disagree with
probability \(\eta\), then (1.19) in both directions gives

\[
 |H(\mathcal R\mid\mathcal C_i)
   -H(\mathcal S\mid\mathcal C_i)|
 \le h_2(\eta)+\eta\log(M-1).                         \tag{4.4}
\]

The maps \(g\mapsto gQ_a\) are continuous in measure, so (4.3)--(4.4)
prove that

\[
 \{g:H(\mathcal Q\mid\mathcal A_i^g)<\varepsilon\}  \tag{4.5}
\]

is open.

### 4.2 Controlled atomwise maximal coupling

For finite labeled partitions \(\mathcal C=(C_c)\) and
\(\mathcal Q=(Q_a)\), discard the null atoms of \(\mathcal C\) and put

\[
 p_a=\mu(Q_a),\qquad p_a^c=\mu(Q_a\mid C_c),          \tag{4.6}
\]

and

\[
 \eta(\mathcal C,\mathcal Q)
 ={1\over2}\sum_{c,a}
   |\mu(C_c\cap Q_a)-\mu(C_c)\mu(Q_a)|
 =\sum_c\mu(C_c)\operatorname {TV}(p^c,p).            \tag{4.7}
\]

### Lemma 4.1 (controlled recoding)

Assume \(\mathcal C\) is a finite cylinder partition in the reference
product chart, and let \(I\subset\mathbb N\) be finite.  There are

* a reference-coordinate partition \(\mathcal W=(W_a)\), measurable in
  one coordinate \(u_k\) with \(k\notin I\) and with \(k\) outside the
  finite support of \(\mathcal C\), and
* an automorphism \(g\) preserving every \(C_c\),

such that

\[
 \mu\{g\mathcal Q\ne\mathcal W\}
 =\eta(\mathcal C,\mathcal Q).                        \tag{4.8}
\]

Consequently, for every \(i\in I\),

\[
 H(\mathcal Q\mid\mathcal A_i^g)
 \le h_2(\bar\eta)+\bar\eta\log(M-1),                \tag{4.9}
\]

where \(M\) is the number of positive atoms of \(\mathcal Q\) and
\(\bar\eta=\min\{\eta(\mathcal C,\mathcal Q),1-1/M\}\).

#### Proof

Partition the fresh uniform coordinate \(u_k\) into intervals of lengths
\(p_a\); call the resulting label \(W\).  It is independent of
\(\mathcal C\), and \(\mathcal W\in\mathcal C_i\) for every \(i\in I\).

For each \(c\), take a maximal coupling
\(\pi^c=(\pi^c_{a,b})\) of the distributions \(p^c\) and \(p\).  Inside
the atomless sets \(C_c\cap W_b\), allocate measurable pieces of masses
\(\mu(C_c)\pi^c_{a,b}\), and label their union over \(b\) by \(R=a\).
Then

\[
 \mu(R=a\mid C_c)=p_a^c,qquad
 \mu(R\ne W\mid C_c)=\operatorname {TV}(p^c,p).       \tag{4.10}
\]

The partitions \(\mathcal C\vee\mathcal Q\) and
\(\mathcal C\vee\mathcal R\) have the same atom measures.  Atomwise
isomorphisms give an automorphism \(g\) which preserves each \(C_c\) and
sends \(C_c\cap Q_a\) to \(C_c\cap R_a\).  Hence
\(g\mathcal Q=\mathcal R\), and (4.7), (4.10) give (4.8).

The predictor \(g^{-1}W\) is measurable in
\(g^{-1}\mathcal C_i=\mathcal A_i^g\), and its error for \(\mathcal Q\)
is (4.8).  Fano proves (4.9). \(\square\)

There is no requirement that the correction partition \(R\) itself omit
the coordinates in \(I\).  It only has to be close to the fresh label
\(W\).  This distinction is what permits exact preservation of the joint
law of \((\mathcal C,\mathcal Q)\).

There is a dual version which is stronger for weak-topology density: make
the target exactly fresh and allow the finite control label to move on the
small exceptional set.

### Lemma 4.1A (exact target, approximately preserved control)

Under the hypotheses of Lemma 4.1, one can instead choose an automorphism
\(g\) such that

\[
 g\mathcal Q=\mathcal W,
 \qquad
 \mu\{\mathcal C(gx)\ne\mathcal C(x)\}
 =\eta(\mathcal C,\mathcal Q).                        \tag{4.10a}
\]

In particular,

\[
 H(\mathcal Q\mid\mathcal A_i^g)=0\quad(i\in I).      \tag{4.10b}
\]

For every \(\mathcal C\)-measurable set \(D\),

\[
 \mu(gD\triangle D),\ \mu(g^{-1}D\triangle D)
 \le\eta(\mathcal C,\mathcal Q).                     \tag{4.10c}
\]

#### Proof

Keep the fresh partition \(\mathcal W\) from Lemma 4.1.  Conditional on
\(Q=a\), maximally couple the source control distribution
\(\mathcal L(\mathcal C\mid Q=a)\) to the unconditional control
distribution \(\mathcal L(\mathcal C)\).  The latter is also
\(\mathcal L(\mathcal C\mid W=a)\), because \(W\) is independent of
\(\mathcal C\).  Allocate the corresponding coupling masses inside the
atomless source pieces \(C_c\cap Q_a\) and target pieces
\(C_{c'}\cap W_a\), and map matched pieces isomorphically.  The disjoint
union of these maps is a measure-preserving automorphism, sends every
\(Q_a\) onto \(W_a\), and changes the control label with probability

\[
 \sum_a p_a\operatorname {TV}
   (\mathcal L(\mathcal C\mid Q=a),\mathcal L(\mathcal C))
 =\eta(\mathcal C,\mathcal Q).                        \tag{4.10d}
\]

Since \(W\in\mathcal C_i\), the identity
\(Q=g^{-1}W\) proves (4.10b).  Membership in a union of control atoms can
change only when the control label changes, proving the first bound in
(4.10c); change variables to get the inverse bound. \(\square\)

### 4.3 Density of finite good windows

### Theorem 4.2 (finite-window density, exact quantifiers)

Assume \(T\) is mixing.  Fix a finite partition \(\mathcal P\), a finite
coordinate set \(I\), integers \(L,M_0\ge0\), and \(\varepsilon>0\).  The
set

\[
 \mathcal G(\mathcal P,I,L,M_0,\varepsilon)
 =\bigcup_{N\ge M_0}
  \bigcap_{\substack{i\in I\\0\le r\le L}}
 \{g:H(T^{N+r}\mathcal P\mid\mathcal A_i^g)<\varepsilon\}              \tag{4.11}
\]

is open and dense in the Polish chart space.

#### Proof

Openness follows from (4.5), finite intersections, and the union over
\(N\).

For density, take a neighborhood \(\mathcal O\) of a chart \(g_0\).  Write
the sought chart uniquely as

\[
 g=k g_0,qquad k=gg_0^{-1}.                           \tag{4.11a}
\]

Thus \(k\) must lie in the identity neighborhood
\(\mathcal O g_0^{-1}\).  Transport the system by \(y=g_0x\): put

\[
 T'=g_0Tg_0^{-1},\qquad \mathcal P'=g_0\mathcal P.    \tag{4.11b}
\]

The chart algebra has the exact orientation

\[
 \mathcal A_i^{kg_0}=g_0^{-1}k^{-1}\mathcal C_i,
 \quad
 H_X(T^n\mathcal P\mid\mathcal A_i^{kg_0})
 =H_\Omega(T'^n\mathcal P'\mid k^{-1}\mathcal C_i).  \tag{4.11c}
\]

Conjugacy preserves mixing.  Hence it is enough, with \(T',\mathcal P'\)
renamed \(T,\mathcal P\), to work near the identity and construct \(k\);
the original chart is then \(g=kg_0\).  The identity neighborhood is
tested by finitely many measurable sets.  Approximate those sets in measure by
sets from a finite cylinder algebra, and let \(\mathcal C\) be the join of
the resulting finite cylinder partitions.  If an automorphism changes the
\(\mathcal C\)-label on a set of measure at most \(\theta\), then

\[
 \mu(kD\triangle D)\le2\mu(D\triangle D')+\theta     \tag{4.12}
\]

for each tested set \(D\) and its \(\mathcal C\)-measurable approximation
\(D'\), and the same bound holds for \(k^{-1}\).  Choose the
approximations closely enough that a sufficiently small \(\theta\) puts
such an automorphism in the original neighborhood.

Put

\[
 \mathcal R=\bigvee_{r=0}^L T^r\mathcal P,qquad
 \mathcal Q_N=T^N\mathcal R
              =\bigvee_{r=0}^L T^{N+r}\mathcal P.     \tag{4.13}
\]

Mixing of the two fixed finite partitions \(\mathcal C\) and
\(\mathcal R\) gives, entry by entry and hence in total variation,

\[
 \eta(\mathcal C,\mathcal Q_N)\longrightarrow0.       \tag{4.14}
\]

Choose \(N\ge M_0\) so large that
\(\eta(\mathcal C,\mathcal Q_N)\) is below the allowed control-movement
\(\theta\).  Apply Lemma 4.1A, calling its automorphism \(k\).  By
(4.10c)--(4.12), \(k\) lies
in the chosen neighborhood, and in fact

\[
 H(\mathcal Q_N\mid\mathcal A_i^k)=0
 \quad(i\in I).                                      \tag{4.15}
\]

Every \(T^{N+r}\mathcal P\) is a coarsening of \(\mathcal Q_N\), so its
conditional entropy is at most the left side of (4.15).  This proves
(4.11) in the transported system; (4.11c) proves it for the original chart
\(g=kg_0\). \(\square\)

Only ordinary twofold mixing is used in (4.14).  The length \(L\) is fixed
before \(N\) is selected, so \(\mathcal R\) is one fixed finite partition.
Letting \(L=L(N)\) inside the mixing limit would be an unproved uniformity
claim.

### 4.4 The residual conclusion and its limit

Let \((\mathcal P_a)_{a\ge1}\) be the countable dense family from Section
1.4 and let \(I_s=\{1,\ldots,s\}\).  By Theorem 4.2 and Baire, the set

\[
 \mathcal G_*=\bigcap_{a,s,m,L,M_0\ge1}
 \mathcal G(\mathcal P_a,I_s,L,M_0,1/m)               \tag{4.16}
\]

is residual.  Every chart in \(\mathcal G_*\) has the fully quantified
property

\[
 \begin{aligned}
 &\forall i,a,m,L,M_0\ \exists N\ge M_0\
   \forall r\in\{0,\ldots,L\}:\\
 &\hspace{35mm}
 H(T^{N+r}\mathcal P_a\mid\mathcal A_i)<1/m.          \tag{4.17}
 \end{aligned}
\]

In particular, there are arbitrarily late good intervals of every fixed
finite length.  This does not imply convergence.  A scalar sequence which
is zero on successively longer intervals and equals one at one point
between them satisfies the analogue of (4.17) and has no limit.

The target eventual set at accuracy \(1/m\) is

\[
 \bigcup_N\bigcap_{n\ge N}
 \{g:H(T^n\mathcal P_a\mid\mathcal A_i^g)<1/m\}.       \tag{4.18}
\]

Theorem 4.2 proves density after replacing the infinite intersection in
(4.18) by every fixed finite interval.  There is no monotonicity in
\(n\mapsto H(T^n\mathcal P\mid\mathcal A_i)\), and Baire does not exchange
these quantifiers.  Density, nonemptiness, or residuality of (4.18) is not
proved here.

---

## 5. Why finite charts do not compactify to one chart

The chart tailored to a finite join in Section 2 or 4 changes when the join
changes.  Weak compactness of laws does not retain the properties needed
for a chart.

### Proposition 5.1 (graph and generation are not weakly closed)

Let \(\Omega=[0,1]^{\mathbb Z}\) with product measure and let \(S\) be the
Bernoulli shift.  Every \(h_m=S^m\) is a measure-space automorphism and
hence a full product chart.  Its graph coupling is

\[
 \gamma_m=(\operatorname {id},h_m)_*\mu.              \tag{5.1}
\]

Since the Bernoulli shift is mixing,

\[
 \gamma_m\Longrightarrow\mu\otimes\mu.               \tag{5.2}
\]

The second marginal in the limit still carries iid product coordinates,
but it is independent of the first marginal.  It is not a measurable
function of the source, its coupling is not supported on a graph, and its
coordinates do not generate the source algebra.  Thus deterministic chart
structure and generation are not closed under the compactness used in
(5.2).

Equivalently, the centered coordinate indicators of the shifted charts
converge weakly in \(L^2\) to zero even though every shifted coordinate
family generates.  Weak function limits do not preserve their nonlinear
laws or generation.

Working inside the Polish automorphism group avoids this collapse at each
Baire point, but the group is not compact.  Therefore one cannot combine
the finite-window density theorem with Prokhorov compactness and silently
retain a chart.

---

## 6. Zero entropy, future recovery, and nonsummable error

The zero-entropy class gives the sharpest rate audit.  It is not a no-go for
(SC), but it forbids the most tempting diagonal strengthening.

### 6.1 Every future half-line is full

Let \(\mathcal P\) be a finite generating partition and assume
\(h_\mu(T)=0\).  The entropy-rate identity for the inverse orientation gives

\[
 H\left(\mathcal P\mid\bigvee_{k\ge1}T^k\mathcal P\right)=0.            \tag{6.1}
\]

After translating (6.1), each name coordinate is measurable from all
strictly later coordinates.  Recursing backwards and using generation
gives

\[
 \bigvee_{n\ge N}T^n\mathcal P=\mathcal B
 \quad\hbox{for every }N\in\mathbb Z.                 \tag{6.2}
\]

The corresponding past statement follows by reversing time.

### 6.2 Summable conditional entropy makes the algebra full

### Proposition 6.1 (entropy summability obstruction)

Let \(\mathcal A\subseteq\mathcal B\).  Under (6.2), if

\[
 \sum_{n\ge0}H(T^n\mathcal P\mid\mathcal A)<\infty,   \tag{6.3}
\]

then \(\mathcal A=\mathcal B\) modulo null sets.

#### Proof

Fix a labeled \(M\)-atom partition \(\mathcal R\) and \(N\).  Put

\[
 \mathcal F_{N,K}=\bigvee_{n=N}^K T^n\mathcal P.      \tag{6.3a}
\]

By (6.2), \(\mathcal F_{N,K}\uparrow\mathcal B\).  The martingale
classifiers of the atoms of \(\mathcal R\) give an
\(\mathcal F_{N,K}\)-measurable labeled partition \(\mathcal R_K\) with
label mismatch \(\eta_K\to0\).  Therefore (1.19) and the conditional chain
rule give

\[
 \begin{aligned}
 H(\mathcal R\mid\mathcal A)
 &\le H(\mathcal R_K\mid\mathcal A)
       +h_2(\eta_K)+\eta_K\log(M-1)\\
 &\le H(\mathcal F_{N,K}\mid\mathcal A)
       +h_2(\eta_K)+\eta_K\log(M-1)\\
 &\le\sum_{n=N}^K H(T^n\mathcal P\mid\mathcal A)
       +h_2(\eta_K)+\eta_K\log(M-1).                 \tag{6.4}
 \end{aligned}
\]

Let \(K\to\infty\).  The tail of the convergent series then tends to zero
as \(N\to\infty\), so
\(H(\mathcal R\mid\mathcal A)=0\) for every finite \(\mathcal R\).
Thus every measurable set is \(\mathcal A\)-measurable. \(\square\)

For a product deletion algebra \(\mathcal A_i\), the coordinate \(\xi_i\)
is independent of \(\mathcal A_i\) and nontrivial, so
\(\mathcal A_i\ne\mathcal B\).  Hence any chart satisfying (SC) in this
zero-entropy setting must obey

\[
 \sum_{n\ge0}H(T^n\mathcal P\mid\mathcal A_i)=\infty
 \quad\hbox{for every }i.                             \tag{6.5}
\]

Vanishing is possible only at a nonsummable rate.

### 6.3 The stronger heat-bath summability audit

Let \(\rho_\mathcal A\) be the relatively independent self-coupling over
\(\mathcal A\), and let

\[
 r_n=\rho_\mathcal A
 \{\mathcal P(T^{-n}x)\ne\mathcal P(T^{-n}y)\}.      \tag{6.6}
\]

This is the genuine conditional-resampling mismatch from (2.13).

### Proposition 6.2 (resampling summability obstruction)

Under (6.2), if \(\sum_{n\ge0}r_n<\infty\), then
\(\mathcal A=\mathcal B\).

#### Proof

Borel--Cantelli under the fixed coupling \(\rho_\mathcal A\) says that for
almost every pair \((x,y)\), there is an \(N=N(x,y)\) such that

\[
 \mathcal P(T^{-n}x)=\mathcal P(T^{-n}y)\quad(n\ge N). \tag{6.7}
\]

For each fixed \(N\), the future name in (6.2) separates points modulo the
measure algebra.  More explicitly, standardness and countable generation
give a conull Borel set on which the future-name map is injective.  Both
marginals of \(\rho_\mathcal A\) are \(\mu\), so the pair lies in the
square of that conull set almost surely.  Hence the event in (6.7) with a
fixed \(N\) is contained in the diagonal modulo \(\rho_\mathcal A\).
Taking the countable union over \(N\) shows that
\(\rho_\mathcal A\) is the diagonal coupling.  The Markov operator of the
relatively independent coupling is \(E_\mathcal A\), so a diagonal
coupling means \(E_\mathcal A=I\), equivalently
\(\mathcal A=\mathcal B\). \(\square\)

Thus even summable genuine resampling influence is impossible for one
proper deletion complement.  A construction which chooses stage errors
\(2^{-k}\), embeds all later orbit names at stage \(k\), and invokes
Borel--Cantelli has already forced the deletion algebra to be full.

### 6.4 Rank-one and nonstandard-filtration stress

Nontrivial mixing rank-one transformations provide zero-entropy finite-name
stresses with arbitrarily delayed tower scales.  Equations (6.2), (6.5),
and Proposition 6.2 apply to every proposed product chart; no tower rate can
be inserted after seeing the requested accuracy.  This does not show that
all nonsummable deletion schemes fail.

The filtration analogy has the same finite/infinite fault line.  In a
split-word filtration with word lengths
\(\ell_{n-1}=r_n\ell_n\), every finite step has an explicit independent
uniform selector, and the tail intersection is trivial, but the exact
nonstandardness regime is

\[
 \sum_{n\le0}{\log r_n\over\ell_n}<\infty.             \tag{6.8}
\]

Thus named local innovations need not generate one compatible product-type
filtration.

For an alternating chain of strong Tsirelson bricks, let \(\alpha_k\) bound
the overlap of the two endpoint kernels in brick \(k\).  Immersion of two
copies propagates disagreement through the shared endpoints and gives the
finite ledger

\[
 P(O'_0\ne O''_0)
 \ge {1\over2}\prod_{k=n}^{-1}(1-\alpha_k).           \tag{6.9}
\]

If \(\sum_{k\le-1}\alpha_k<\infty\), the lower bound stays positive as
\(n\to-\infty\), even though each isolated finite brick admits its own
finite presentation.  Equations (6.8)--(6.9) are concrete warnings that
finite product presentations need not assemble into one product-type
filtration.  They are not stationary off-diagonal counterexamples and do
not disprove (SC).  Importing their inhomogeneous scale schedule into one
mixing \(\mathbb Z\)-automorphism would itself require new structure.

---

## 7. Positive models and the exact surviving input

### 7.1 Bernoulli shifts have the desired chart

Let \(T\) be the shift on \(([0,1]^{\mathbb Z},\lambda^{\mathbb Z})\), and
enumerate the site coordinates as a countable product chart.  Deleting
coordinate \(i\) deletes one fixed site \(k_i\).  Under conjugation by
\(T^n\), the deleted site moves to infinity.  Every finite cylinder
function is eventually fixed by the translated deletion expectation, so

\[
 U^{-n}E_{\mathcal A_i}U^n\to I\quad\hbox{strongly}.   \tag{7.1}
\]

The intersection of the deletion algebras is trivial by Lemma 1.1.  Thus
(SC) holds and Theorem 1.2 recovers all-order mixing.  The fair binary
Bernoulli shift has the identical proof, with the usual trivial tail audit.

This example shows what a complete mechanism looks like: one fixed
coordinate system, every fixed deletion is transported away at all large
times, and all deletions together erase every nonconstant function.

### 7.2 What a general construction would have to prove

For an arbitrary mixing \(T\), a complete product-chart route must produce
one isomorphism \(h\), fixed before the limit, such that

\[
 \forall i\ \forall f\in L^2:
 \quad\|f-E_{T^{-n}\mathcal A_i^h}f\|_2\to0,          \tag{7.2}
\]

and must retain

\[
 \sigma(\xi_i^h:i\ge1)=\mathcal B,qquad
 \bigcap_i\mathcal A_i^h\text{ trivial}.             \tag{7.3}
\]

The second line is automatic for a genuine product chart, but is not
closed under a weak limit.  The first line is ordinary convergence for
each fixed conditional expectation, not convergence along a chart- or
horizon-dependent subsequence.

Once (7.2)--(7.3) hold, no further entropy, centralizer, rank, or
multiplicativity assumption is needed: Section 1 closes every signed finite
order.  Conversely, twofold mixing is used in this report only to obtain
the controlled finite-window independence (4.14).  It supplies no uniform
estimate for the infinite block
\(\bigvee_{r\ge0}T^{N+r}\mathcal P\).

For a finite zero-entropy generator that infinite block is already
\(\mathcal B\), so an exact fiberwise encoding of the entire block inside
one \(\mathcal A_i\) would make \(\mathcal A_i=\mathcal B\).  A successful
chart, if it exists, must instead approximate individual future names with
nonsummable errors.  Neither finite Gaussian recoding, maximal coupling in
fixed control fibers, Baire category, nor compactness supplies that
compatible slow schedule.

### 7.3 Exact first gap and sufficient closing statement

The finite statement actually proved is

\[
 \begin{array}{c}
 \text{for every finite horizon and finite control,}\
 \text{there is a nearby generating product chart with small deletion;}\\[1mm]
 \text{one residual chart has arbitrarily long such finite windows.}
 \end{array}                                           \tag{7.4}
\]

The missing statement is

\[
 \begin{array}{c}
 \text{there is one generating product chart for which every fixed}\
 \text{deletion approximates every observable at every sufficiently}\
 \text{late time.}
 \end{array}                                           \tag{7.5}
\]

Statement (7.5) is not a routine compactness completion of (7.4).  By
Theorem 1.2 it is itself a sufficient theorem for all finite mixing orders.
No weaker intermediate assertion in this report is presented as that
proof.

---

## 8. Audit checklist

A claimed completion of this route must verify all of the following.

1. The coordinates are genuinely independent and generate
   \(\mathcal B\); they are not merely iid in a limiting external marginal.
2. One chart is fixed before \(n\to\infty\).  A chart for each horizon or a
   subsequence of good windows does not suffice.
3. The orientation is
   \(H(T^n\mathcal P\mid\mathcal A_i)\), equivalently
   \(U^{-n}E_iU^n\to I\).
4. Conditional deletion entropy or heat-bath mismatch is computed.
   Marginal independence of \(T^n\mathcal P\) from a coordinate is not a
   substitute.
5. The limit is ordinary for every sufficiently large \(n\), not Cesaro,
   density-one, liminf, or arbitrarily long intervals.
6. The common fixed algebra is computed as
   \(L^2(\bigcap_i\mathcal A_i)=\mathbb C1\).
7. In zero entropy, no summable error schedule is used; Propositions 6.1
   and 6.2 would make a deletion complement full.
8. For arbitrary signed rows, order roles on a subsequence, anchor at the
   largest time, and use the same resampled source for all remote roles.
9. Extend a countable partition test to all finite observables via (1.19),
   rather than taking an uncountable Baire intersection.

The companion script `verify_r635_simultaneous_complements.py` checks the
finite parity, robust pair-parity majority, heat-bath/Bayes inequalities,
maximal-coupling ledger, and triangular rechart identities used above.
