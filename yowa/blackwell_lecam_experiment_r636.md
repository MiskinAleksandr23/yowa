# R-636 — Blackwell--Le Cam experiments, literal translates, and the tail upper bound

**Status.** Completed/registered independent investigation. The
binary-experiment, tail-comparison, translation-tensor, and adversarial-model
audits are complete and were independently audited and accepted after
precision patches. No unrestricted order descent or counterexample is
claimed. The finite checks are in `verify_r636_blackwell_lecam.py`.

## 0. Outcome

Let \(T\) be an invertible probability-preserving transformation which first
fails ordinary multiple mixing at the finite order \(r=s+1\geq3\). Starting
from fixed finite observables and an arbitrary signed pairwise-separated bad
row, choose the earliest role as a binary secret \(S\), and let the other
\(s\) roles be the shares \(X_m=(X_{m,1},\ldots,X_{m,s})\). If

\[
 Q^m_{\theta,I}={\cal L}(X_{m,I}\mid S=\theta),
 \qquad \theta\in\{0,1\},\ I\subseteq[s],                 \tag{0.1}
\]

then the exact experiment ledger is

\[
 \liminf_m d_{\rm TV}(Q^m_{0,[s]},Q^m_{1,[s]})>0,
 \qquad
 \max_{I\subsetneq[s]}d_{\rm TV}(Q^m_{0,I},Q^m_{1,I})\longrightarrow0.
                                                                    \tag{0.2}
\]

For the deficiency convention

\[
 \delta({\cal E},{\cal F})
 =\inf_K\sup_\theta d_{\rm TV}(K P_\theta,Q_\theta),       \tag{0.3}
\]

and the one-point uninformative experiment \({\cal U}\), one has exactly

\[
 \delta({\cal E},{\cal U})=0,
 \qquad
 \delta({\cal U},{\cal E})={1\over2}d_{\rm TV}(P_0,P_1).
                                                                    \tag{0.4}
\]

Thus every proper coalition converges to the trivial experiment in Le Cam
distance, while the full coalition has a fixed equal-prior binary-decision
advantage. This formulation by itself is not progress: hard XOR, noisy
parity, and quasigroup secret sharing realize (0.2) exactly.

There is, however, a concrete comparison theorem peculiar to a literal
one-source row. Let

\[
 {\cal F}_N^+=\sigma(Z_j:j\geq N),\qquad
 {\cal T}_+=\bigcap_N{\cal F}_N^+,                         \tag{0.5}
\]

for a fixed finite generator/name containing the readers, and let
\(N_m=\min_{1\leq j\leq s}n_j(m)=n_1(m)\to\infty\) be the first remote
time. Write
\({\cal E}({\cal A})\) for the experiment obtained by observing a
sigma-field \({\cal A}\) conditional on \(S\). Then

\[
 \delta\bigl({\cal E}({\cal T}_+),{\cal E}(X_m)\bigr)
 \leq {E|P(S=1\mid{\cal F}_{N_m}^+)
             -P(S=1\mid{\cal T}_+)|
          \over2\min\{P(S=1),P(S=0)\}}
 \longrightarrow0.                                      \tag{0.6}
\]

Consequently every finite-alphabet cluster experiment of the full moving
coalitions is an **exact Blackwell garbling of one fixed future-tail
experiment**. Equivalently, under the actual secret prior, every cluster
law of the coalition posteriors is below the tail posterior in convex
order. This compares all bounded decision problems at once, rather than
retaining only one TV or mutual-information number.

The conclusion still does not descend the mixing order. On the
Pinsker-localized zero-entropy factor in which a least-order obstruction can
live, the future tail of a finite generator is the whole probability
algebra. The Blackwell upper bound in (0.6) is then tautologically the full
source experiment. More generally it can be diffuse, mixing, and of
unbounded finite-window complexity. Turning it into a fixed proper-role or
fixed-window experiment requires a compact/finite sufficient simulator;
that assertion is false even for transformations already mixing of all
orders.

Literal common translations give a second exact result, with a different
quantifier order. Fix \(m\), a finite \(k\), and the complete row variable
\(V_m=(S,X_m)\). Twofold mixing permits translations
\(a_1,\ldots,a_k\), chosen only after \(m\) and \(k\) are fixed, such that

\[
 \operatorname {TC}(V_m\circ T^{a_1},\ldots,V_m\circ T^{a_k})
 \leq\Gamma                                             \tag{0.7}
\]

for any prescribed \(\Gamma>0\). Hence their Bayesian joint law is within
\(\sqrt{\Gamma/2}\) in total variation of \(k\) independent row copies
(with nats in (0.7)), and every bounded Bayes risk differs by at most that
amount. If \(S^k\) is the vector of translated secrets and \(X_I^k\) the
corresponding coalition shares, then

\[
 \begin{aligned}
 I(S^k;X_{[s]}^k)&\geq kI(S;X_{[s]})-\Gamma,\\
 I(S^k;X_I^k)&\leq kI(S;X_I)+\Gamma\quad(I\subsetneq[s]).
 \end{aligned}                                           \tag{0.8}
\]

Every translated secret is different. This is not a tensor power about
one common secret. Repetitions about one anchor are necessarily redundant:
for arbitrary bouquets \(B_1,\ldots,B_k\),

\[
 \operatorname {TC}(B_1,\ldots,B_k)
 \geq\sum_j I(S;B_j)-H(S).                              \tag{0.9}
\]

Thus literal translation supplies either nearly independent experiments
about different parameters, or dependent experiments about one parameter.
It supplies neither conditional-iid replicas of the bad experiment nor a
fixed lower-order reader.

Blackwell joins, common randomization, overlapping windows, and posterior
martingales do not repair this. The joint coalition is not determined by
the Blackwell classes of its proper projections: a parameter-dependent
conditional copula can make every proper experiment trivial and the joint
experiment perfect. Even a secret-independent common random seed permits
this. An overlapping-window chain gives a Blackwell composition only when
an additional conditional-sufficiency identity holds. In a primitive
noisy recurrence, where a genuine composition is available, \(k\) local
BSC biases compose as \(\rho^k\), so decision advantage decays rather than
descending with a fixed size.

The exact surviving endpoint is therefore

\[
 \boxed{
 \begin{array}{c}
 \text{least-order full-coalition experiment}\\
 \Downarrow\\
 \text{one fixed tail experiment which Blackwell-dominates every cluster}\\
 \Downarrow\\
 \text{a diffuse tail simulator whose far-shift normalizations escape every}\\
 \text{\(L^1\)-precompact template, with no forced fixed finite-window reader.}
 \end{array}}
                                                               \tag{0.10}
\]

All row limits below are ordinary subsequential limits. No Cesaro average,
density-one replacement, positive-time assumption on the original row, or
moving observable is inserted into the definition of mixing.

---

## 1. Least-order input and the exact binary experiments

### 1.1 Arbitrary signed rows

Assume \(T\) mixes at every order below \(r\), but not at order \(r\).
There are fixed measurable sets \(A_0,\ldots,A_{r-1}\), signed integer
rows \(a_i(m)\), and, after an ordinary scalar subsequence, a number
\(\rho\ne0\) such that

\[
 \operatorname {sep}(a(m))
 :=\min_{i\ne j}|a_i(m)-a_j(m)|\longrightarrow\infty,       \tag{1.1}
\]

and

\[
 \mu\!\left(\bigcap_{i<r}T^{-a_i(m)}A_i\right)
 -\prod_{i<r}\mu(A_i)\longrightarrow\rho.                 \tag{1.2}
\]

There are only \(r!\) temporal order types. Pass to a subsequence with one
order type, carry the role sets with the permutation, and subtract the
earliest time. Relabeling gives

\[
 0=n_0(m)<n_1(m)<\cdots<n_s(m),
 \qquad n_{j+1}(m)-n_j(m)\longrightarrow\infty.            \tag{1.3}
\]

This is only common translation and a finite subsequence. It handles the
original negative and interlaced entries without assuming one-sided
mixing.

Put

\[
 p_i=\mu(A_i),\quad p=p_0,\quad
 S={\bf1}_{A_0},\quad
 X_{m,j}={\bf1}_{A_j}\circ T^{n_j(m)},\quad 1\leq j\leq s. \tag{1.4}
\]

The defect forces \(0<p_i<1\) for every role. With

\[
 B_m=\{X_{m,1}=\cdots=X_{m,s}=1\},                       \tag{1.5}
\]

lower-order mixing gives

\[
 P(B_m)\longrightarrow\prod_{j=1}^s p_j.                 \tag{1.6}
\]

Consequently

\[
 c_m:=P(S=1,B_m)-pP(B_m)\longrightarrow\rho.             \tag{1.7}
\]

The same conclusion follows from fixed finite-valued readers. Bundle all
their level sets into fixed finite alphabets, pass to a finite-simplex
subsequence, and choose a binary anchor event on which a nonzero rectangular
coefficient remains. Nothing below requires the shares themselves to be
binary; finiteness is enough. The binary notation makes all constants
visible.

### 1.2 Full and proper-coalition experiments

For \(I\subseteq[s]\), let

\[
 {\cal X}_I=\{0,1\}^{I},\qquad
 Q^m_{\theta,I}={\cal L}(X_{m,I}\mid S=\theta),           \tag{1.8}
\]

and define

\[
 {\cal E}_{m,I}=({\cal X}_I,(Q^m_{0,I},Q^m_{1,I})).       \tag{1.9}
\]

The full experiment is \({\cal E}_m={\cal E}_{m,[s]}\). The parameter
prior is not part of the Blackwell experiment; the actual value \(p\) is
used to connect the conditional laws to the source. For equal-prior
classification we later put prior \((1/2,1/2)\).

For every share event \(C\in\sigma(X_{m,I})\), the exact covariance identity
is

\[
 P(S=1,C)-pP(C)
 =p(1-p)\,[Q^m_{1,I}(C)-Q^m_{0,I}(C)].                  \tag{1.10}
\]

Taking a supremum gives

\[
 d_{\rm TV}(Q^m_{0,I},Q^m_{1,I})
 ={1\over p(1-p)}
 \sup_{C\in\sigma(X_{m,I})}|P(S=1,C)-pP(C)|.            \tag{1.11}
\]

In particular, (1.7) yields

\[
 \liminf_m d_{\rm TV}(Q^m_{0,[s]},Q^m_{1,[s]})
 \geq {|\rho|\over p(1-p)}>0.                           \tag{1.12}
\]

If \(I\subsetneq[s]\), every atom of \((S,X_{m,I})\) is a fixed product
test involving at most \(|I|+1\leq r-1\) pairwise-separated roles. Hence
lower-order mixing, one atom at a time on the fixed finite alphabet, gives

\[
 d_{\rm TV}(Q^m_{0,I},Q^m_{1,I})\longrightarrow0.        \tag{1.13}
\]

There are only finitely many \(I\), so the maximum over all proper
coalitions tends to zero. Equations (1.12)--(1.13) are ordinary limits on
the retained bad subsequence, not averaged statements.

### 1.3 Posterior and joint-product identities

Let \(Y\) be any observation about \(S\sim\operatorname {Bernoulli}(p)\),
let \(Q_\theta={\cal L}(Y\mid S=\theta)\), let

\[
 M=pQ_1+(1-p)Q_0,\qquad Z=P(S=1\mid Y),                  \tag{1.14}
\]

and use \(d_{\rm TV}(P,Q)=\sup_A|P(A)-Q(A)|\). Then

\[
 {dQ_1\over dM}={Z\over p},\qquad
 {dQ_0\over dM}={1-Z\over1-p},                          \tag{1.15}
\]

and therefore

\[
 \begin{aligned}
 d_{\rm TV}(Q_0,Q_1)
   &={E_M|Z-p|\over2p(1-p)},\\
 d_{\rm TV}(P_{S,Y},P_S\otimes P_Y)
   &=E_M|Z-p|\\
   &=2p(1-p)d_{\rm TV}(Q_0,Q_1).
 \end{aligned}                                           \tag{1.16}
\]

Thus (1.12) also gives

\[
 \liminf_m E|P(S=1\mid X_m)-p|\geq2|\rho|,              \tag{1.17}
\]

while every proper-coalition posterior converges to \(p\) in \(L^1\).

---

## 2. Deficiency, Bayes risk, and the trivial experiment

### 2.1 Conventions and an exact radius formula

For experiments

\[
 {\cal E}=(\mathsf X,(P_\theta)_{\theta\in\Theta}),\qquad
 {\cal F}=(\mathsf Y,(Q_\theta)_{\theta\in\Theta}),       \tag{2.1}
\]

define the directed deficiency as in (0.3), the infimum ranging over
Markov kernels \(K:\mathsf X\leadsto\mathsf Y\), and put

\[
 \Delta({\cal E},{\cal F})
 =\max\{\delta({\cal E},{\cal F}),
         \delta({\cal F},{\cal E})\}.                    \tag{2.2}
\]

The direction matters. Discarding data always gives
\(\delta({\cal E},{\cal U})=0\); saying merely "deficiency from the trivial
experiment" without specifying the direction can be vacuous.

### Lemma 2.1 (binary distance from no information)

For a binary experiment \({\cal E}=(P_0,P_1)\),

\[
 \delta({\cal U},{\cal E})
 =\inf_R\max_{\theta=0,1}d_{\rm TV}(R,P_\theta)
 ={1\over2}d_{\rm TV}(P_0,P_1).                          \tag{2.3}
\]

Hence \(\Delta({\cal U},{\cal E})=d_{\rm TV}(P_0,P_1)/2\).

#### Proof

The triangle inequality gives

\[
 d_{\rm TV}(P_0,P_1)
 \leq d_{\rm TV}(P_0,R)+d_{\rm TV}(R,P_1),              \tag{2.4}
\]

so the maximum is at least half the left side. The midpoint
\(R=(P_0+P_1)/2\) has distance exactly half from each state. \(\square\)

### 2.2 Exact equal-prior decision advantage

For equal prior and binary \(0\)-\(1\) loss, the Bayes error is

\[
 R^*({\cal E})={1-d_{\rm TV}(P_0,P_1)\over2}.            \tag{2.5}
\]

The trivial error is \(1/2\), so its loss relative to \({\cal E}\) is
exactly the Le Cam distance in Lemma 2.1. Combining with Section 1 gives

\[
 \begin{aligned}
 \liminf_m\bigl[R^*({\cal U})-R^*({\cal E}_m)\bigr]
  &\geq {|\rho|\over2p(1-p)},\\
 \max_{I\subsetneq[s]}\Delta({\cal E}_{m,I},{\cal U})
  &\longrightarrow0.
 \end{aligned}                                           \tag{2.6}
\]

More generally, if losses take values in \([0,1]\), a deficiency bound
\(\delta({\cal E},{\cal F})\leq\epsilon\) implies

\[
 R_\pi^*({\cal E},L)\leq R_\pi^*({\cal F},L)+\epsilon   \tag{2.7}
\]

for every prior and decision problem: simulate \({\cal F}\) from
\({\cal E}\), use its optimal rule, and apply the TV expectation bound.

### 2.3 Exact projection garblings

If \(I\subseteq J\subseteq[s]\), coordinate projection is a fixed Markov
kernel and

\[
 \delta({\cal E}_{m,J},{\cal E}_{m,I})=0.                \tag{2.8}
\]

This is the only automatic finite-coalition monotonicity. It points from
the larger coalition to the smaller one. Neither deficiency nor Bayes
risk has a reverse monotonicity capable of transferring the full advantage
to a proper \(I\).

---

## 3. Posterior convex order and minimal sufficiency

### 3.1 Canonical posterior experiments

Fix the actual prior \(p\in(0,1)\). Every binary experiment is
Blackwell-equivalent to its posterior statistic

\[
 Z=P(S=1\mid Y).                                         \tag{3.1}
\]

Indeed \(Y\mapsto Z\) is deterministic. Conversely, disintegrate the
mixture law of \(Y\) conditional on \(Z\). Formula (1.15) shows that this
conditional reconstruction kernel is the same under both parameter
states, so it reconstructs \(Y\) from \(Z\) without knowing the state.
Thus \(Z\), or equivalently the likelihood ratio, is a minimal sufficient
statistic for the binary experiment.

If \({\cal A}\subseteq{\cal B}\) are observation sigma-fields and
\(Z_{\cal A}=P(S=1\mid{\cal A})\), then

\[
 Z_{\cal A}=E(Z_{\cal B}\mid{\cal A}).                   \tag{3.2}
\]

Consequently

\[
 {\cal L}(Z_{\cal A})\preceq_{\rm cx}{\cal L}(Z_{\cal B}), \tag{3.3}
\]

where \(\preceq_{\rm cx}\) is convex order. Conversely, for binary
experiments Blackwell domination is characterized by this posterior convex
order (equivalently, by a martingale coupling of the posteriors).

For a finite action set and loss \(L\), the posterior Bayes envelope

\[
 g_L(z)=\min_a\{(1-z)L(0,a)+zL(1,a)\}                    \tag{3.4}
\]

is concave and the Bayes risk is \(E g_L(Z)\). Thus (3.3) is precisely the
simultaneous comparison of all binary decision risks.

### 3.2 The convex-order ledger does not descend

For every proper coalition in the least-order row,

\[
 {\cal L}(Z_{m,I})\Longrightarrow\delta_p,qquad
 E|Z_{m,I}-p|\longrightarrow0.                           \tag{3.5}
\]

The full posterior laws retain a nonzero spread by (1.17). This is fully
compatible with convex order: \(\delta_p\) is the least mean-\(p\) element,
below every other posterior law. The order contains no principle saying
that a spread at a sigma-field join must already occur at one component.

Hard XOR is the endpoint: all proper posteriors equal \(p\) identically and
the full posterior is supported on \(\{0,1\}\). Soft parity gives an
interior posterior spread. Thus posterior martingales faithfully encode
the synergy but do not decompose it.

---

## 4. Blackwell joins, tensor products, and parameter-dependent copulas

### 4.1 Sigma-field join is not Blackwell join

Suppose \(Y_1,\ldots,Y_s\) are observations about one binary parameter.
The actual joint channel

\[
 Q_\theta(dy_1\cdots dy_s)                             \tag{4.1}
\]

contains more information than the list of marginal experiment classes
\((Q_{\theta,i})_i\): it also contains the conditional copula, which may
depend on \(\theta\). In particular, if every marginal experiment is
Blackwell-equivalent to \({\cal U}\), their least Blackwell upper bound is
still \({\cal U}\), while the actual joint experiment can be perfect.

For hard binary sharing, take \(U_1,\ldots,U_{s-1}\) iid fair and independent
of \(S\), and put

\[
 Y_i=U_i\ (i<s),\qquad
 Y_s=S\oplus U_1\oplus\cdots\oplus U_{s-1}.              \tag{4.2}
\]

Every proper subtuple is independent of \(S\), but the full tuple determines
\(S\). Notice that the construction even uses a common random seed
\(U=(U_1,\ldots,U_{s-1})\) independent of the secret. Therefore
"secret-independent common randomization" does not rule out synergy. One
would need the much stronger assertion that the joint channel is obtained
from already-generated marginal channels by a parameter-independent
post-processing kernel.

### 4.2 A quantitative tensor-garbling obstruction

Let \({\cal E}_i=(P_{0,i},P_{1,i})\) be the individual-share experiments
about the **same** parameter, and let

\[
 {\cal E}_{\otimes}=\left(\bigotimes_iP_{0,i},
                           \bigotimes_iP_{1,i}\right)      \tag{4.3}
\]

be their conditionally independent tensor product. Let
\({\cal E}_{\rm joint}=(Q_0,Q_1)\) be their actual joint channel. Put

\[
 d_\otimes=d_{\rm TV}\!\left(\bigotimes_iP_{0,i},
                               \bigotimes_iP_{1,i}\right),
 \qquad d_J=d_{\rm TV}(Q_0,Q_1).                         \tag{4.4}
\]

### Lemma 4.1 (copula deficiency lower bound)

\[
 \delta({\cal E}_{\otimes},{\cal E}_{\rm joint})
 \geq {1\over2}(d_J-d_\otimes)_+.                       \tag{4.5}
\]

Moreover \(d_\otimes\leq\sum_i d_{\rm TV}(P_{0,i},P_{1,i})\).

#### Proof

If a kernel \(K\) simulates each \(Q_\theta\) within \(\epsilon\), then TV
contraction and the triangle inequality give

\[
 d_J\leq d_{\rm TV}(KP_{0,\otimes},KP_{1,\otimes})+2\epsilon
 \leq d_\otimes+2\epsilon.                              \tag{4.6}
\]

Take the infimum. The product bound follows by replacing one tensor factor
at a time. \(\square\)

Applied to the least-order row, the individual proper experiments tend to
trivial while \(d_J\) stays positive. Hence no asymptotic
parameter-independent garbling from the tensor of the proper experiments
can produce the full coalition. For hard XOR, \(d_\otimes=0,d_J=1\), and
the lower bound \(1/2\) is exact by Lemma 2.1.

### 4.3 Meet and common data

A deterministic common statistic of several observations produces an
experiment below each of them, hence below any Blackwell meet. In the
proper-coalition limit each such experiment is trivial. The full
likelihood/posterior is not a common statistic of the individual shares;
it is a function of their joint coupling.

Hard sharing has deterministic common data only across the complete cut:
the secret itself is recovered from all shares. In a full-support noisy
parity law, even that deterministic common part is trivial although the
Blackwell advantage is positive. Thus Gacs--Korner-style common
information is too rigid, while Wyner/Shannon common information counts the
same full synergy without selecting a proper reader.

---

## 5. A one-source theorem: the fixed tail experiment dominates every cluster

This section is the main positive comparison result of the experiment
route. It uses literal containment of every late coalition in the remote
future of the same source. An arbitrary catalogue of unrelated
proper-product experiments has no such decreasing sigma-fields.

### 5.1 Approximate sufficiency for nested sigma-fields

Let \(S\sim\operatorname {Bernoulli}(p)\) on a standard probability space.
For a countably generated sigma-field \({\cal A}\), let
\({\cal E}({\cal A})\) be its conditional experiment and put

\[
 Z_{\cal A}=P(S=1\mid{\cal A}).                         \tag{5.1}
\]

### Lemma 5.1 (posterior difference controls reverse deficiency)

If \({\cal A}\subseteq{\cal B}\), then

\[
 \delta({\cal E}({\cal B}),{\cal E}({\cal A}))=0          \tag{5.2}
\]

and

\[
 \delta({\cal E}({\cal A}),{\cal E}({\cal B}))
 \leq {E|Z_{\cal B}-Z_{\cal A}|
          \over2\min\{p,1-p\}}.                         \tag{5.3}
\]

#### Proof

Projection proves (5.2). To simulate \({\cal B}\) from \({\cal A}\), use
the regular conditional distribution of the \({\cal B}\)-observation given
\({\cal A}\) under the unconditional mixture law. Relative to the
unconditional \({\cal B}\)-law, the true state-one density is
\(Z_{\cal B}/p\), while the simulated density is \(Z_{\cal A}/p\). Their
TV distance is

\[
 {E|Z_{\cal B}-Z_{\cal A}|\over2p}.                     \tag{5.4}
\]

For state zero it is the same numerator divided by \(2(1-p)\). Taking the
larger value proves (5.3). \(\square\)

This is a quantified approximate-sufficiency statement, not merely
monotonicity of one divergence. The factor \(1/2\) is tied to the convention
\(d_{\rm TV}=\frac12\|P-Q\|_1\); no state prior is built into deficiency.
The actual source prior enters only through the two conditional-density
normalizations in (5.4).

### 5.2 Reverse martingale convergence in deficiency

Let \({\cal F}_N\downarrow{\cal T}=\cap_N{\cal F}_N\). Reverse martingale
convergence gives

\[
 Z_{{\cal F}_N}\longrightarrow Z_{\cal T}\quad\hbox{in }L^1.       \tag{5.5}
\]

Lemma 5.1 therefore yields

\[
 \Delta({\cal E}({\cal F}_N),{\cal E}({\cal T}))
 \leq {E|Z_{{\cal F}_N}-Z_{\cal T}|
          \over2\min\{p,1-p\}}
 \longrightarrow0.                                      \tag{5.6}
\]

The direction from \({\cal F}_N\) to \({\cal T}\) is exactly zero; the
displayed bound is for the reverse direction.

### Theorem 5.2 (tail Blackwell upper bound for a literal bad row)

Use a fixed finite generator/name \(Z\) of the localized source which
contains all role readers. In the ordered one-source setup (1.3), put

\[
 {\cal G}_m=\sigma(X_m),\qquad N_m=n_1(m),\qquad
 {\cal F}_N^+=\sigma(Z_j:j\geq N),\qquad
 {\cal T}_+=\bigcap_N{\cal F}_N^+.                      \tag{5.7}
\]

The choice of the earliest role as secret is essential here: it makes
\({\cal G}_m\subseteq{\cal F}_{N_m}^+\) with \(N_m\to\infty\). Then

\[
 \delta({\cal E}({\cal T}_+),{\cal E}({\cal G}_m))
 \leq \epsilon_{N_m}:=
 {E|Z_{{\cal F}_{N_m}^+}-Z_{{\cal T}_+}|
          \over2\min\{p,1-p\}}
 \longrightarrow0.                                      \tag{5.8}
\]

For every loss in \([0,1]\), every prior on the two experiment states, and
every action space for which the Bayes infimum is defined,

\[
 R^*({\cal E}({\cal T}_+))
 \leq R^*({\cal E}_m)+\epsilon_{N_m}.                    \tag{5.9}
\]

For every continuous convex \(\varphi:[0,1]\to\mathbb R\),

\[
 E\varphi(Z_{{\cal G}_m})
 \leq E\varphi(Z_{{\cal F}_{N_m}^+})
 \longrightarrow E\varphi(Z_{{\cal T}_+}).             \tag{5.10}
\]

#### Proof

The finite coalition is a deterministic projection of the
\({\cal F}_{N_m}^+\)-observation. Compose that projection with the
simulation kernel in Lemma 5.1 to get (5.8). Equation (5.9) is (2.7).
The first inequality in (5.10) is conditional Jensen using (3.2), and the
limit follows from \(L^1\) convergence and boundedness. \(\square\)

### Corollary 5.3 (every cluster experiment is an exact tail garbling)

The share alphabet is fixed and finite. Pass to any subsequence on which

\[
 Q^m_{\theta,[s]}\longrightarrow Q^*_{\theta}\quad
 \hbox{in total variation},\qquad\theta=0,1.             \tag{5.11}
\]

Let \({\cal E}_*=(Q^*_0,Q^*_1)\). Then

\[
 \delta({\cal E}({\cal T}_+),{\cal E}_*)=0.              \tag{5.12}
\]

Thus there is a single Markov kernel
\(K_*:{\cal T}_+\leadsto{\cal X}_{[s]}\) which exactly produces both
limiting conditional laws.

#### Proof

The triangle inequality for directed deficiency, (5.8), and (5.11) give
\(\delta({\cal E}({\cal T}_+),{\cal E}_*)=0\). To verify that zero
infimum produces an exact kernel, write a kernel to the finite alphabet as
finitely many functions \(0\leq k_x\leq1\), \(\sum_xk_x=1\), in
\(L^\infty\) of the tail factor. The feasible set is weak-star compact,
and the finitely many integrals against the two state densities are
weak-star continuous. A minimizing subnet supplies \(K_*\). In particular,
the limiting garbling kernel is parameter-independent: the same \(K_*\)
maps both tail state laws to \(Q^*_0,Q^*_1\). \(\square\)

### 5.3 Earliest, latest, and every anchor role

Combining (1.12) with TV contraction under \(K_*\) gives

\[
 d_{\rm TV}({\cal E}({\cal T}_+)_0,
             {\cal E}({\cal T}_+)_1)
 \geq {|\rho|\over p(1-p)}.                           \tag{5.13}
\]

If the cluster perfectly distinguishes the secret, then the tail
experiment is also perfect; equivalently \(S\) is tail measurable. If the
future tail is trivial, (5.12) forces every cluster experiment to be
trivial.

The same construction can be rooted at every role. For the latest role,
common translation makes it time zero and puts the complement in

\[
 {\cal F}_N^-=\sigma(Z_j:j\leq-N),\qquad
 {\cal T}_-=\bigcap_N{\cal F}_N^-.                       \tag{5.14}
\]

For an interior role, the complement lies in the remote bilateral exterior

\[
 {\cal F}^{\rm ext}_N=\sigma(Z_j:|j|\geq N),\qquad
 {\cal T}_{\rm ext}=\bigcap_N{\cal F}^{\rm ext}_N.        \tag{5.15}
\]

Choose the anchor binary event \(A_i\) and repeat (1.10). Since the same
top covariance can be read with any role singled out, the corresponding
full conditional experiment has a nonzero limiting separation, while each
proper complementary coalition is trivial. The forward, backward, or
exterior tail experiment exactly Blackwell-dominates its cluster.

These finitely many factorizations impose no automatic compatibility which
selects one common finite reader. The parameters are different secrets
\({\bf1}_{A_i}\), the tail kernels are typed, and a quasigroup sharing law
has simultaneous perfect factorizations for every anchor while every
proper face remains product. Even if one uses the common exterior tail for
all roles, its full algebra can store the complete tuple and apply a
different kernel for each parameter. Blackwell theory does not identify
the kernels or force their sufficient statistics to intersect.

On the Pinsker-localized zero-entropy factor, a finite generating name
satisfies

\[
 {\cal T}_+={\cal T}_-={\cal T}_{\rm ext}={\cal B}\quad\bmod\mu.    \tag{5.16}
\]

Thus all simultaneous factorizations in this intended endpoint can be the
tautology that the whole source simulates its finite observations. This is
why Corollary 5.3 is recorded as a concrete comparison lemma, not as an
order descent.

### Lemma 5.4 (persistent simulators must escape compact templates)

Let \(b_m\to+\infty\). Suppose a finite-output randomized statistic has
kernel coordinates

\[
 k_{m,x}=h_{m,x}\circ T^{b_m},\qquad 0\leq h_{m,x}\leq1,    \tag{5.17}
\]

and, for every output \(x\), the family \({h_{m,x}:m\geq1}\) is
precompact in \(L^1(\mu)\). If \(T\) is twofold mixing, the conditional
output laws given \(S=0\) and \(S=1\) satisfy

\[
 d_{\rm TV}(Q^m_0,Q^m_1)\longrightarrow0.                \tag{5.18}
\]

#### Proof

For any subsequence, precompactness gives a further subsequence on which
\(h_{m,x}\to h_x\) in \(L^1\) for every one of the finitely many \(x\).
Twofold mixing and the \(L^1\) error imply

\[
 E[(S-p)k_{m,x}]\longrightarrow0.                        \tag{5.19}
\]

Formula (1.10), summed over the finite output alphabet, gives (5.18) on
that subsequence. Since every subsequence has such a further subsequence,
the full limit follows. \(\square\)

Therefore the family of far-shift normalizations of any tail kernel which
simulates a nontrivial cluster must be nonprecompact. This is a real
obstruction to the desired freezing step, not a defect of the choice of
posterior statistic.

---

## 6. Fix one row, then translate it: exact tensor and risk ledgers

There are two different tensor operations in this problem. Section 4.2
tensorized the share channels about one common secret. Here we translate
the entire physical row, so each copy has a different translated secret.

Fix \(m\) once and set

\[
 V=V_m=(S,X_m),\qquad V_a=V\circ T^a.                   \tag{6.1}
\]

The finite observable \(V\) is now fixed. This order of choices is
essential.

### Lemma 6.1 (adaptive placement with an exact TC budget)

Assume \(T\) is twofold mixing. Given a finite \(k\), positive numbers
\(\gamma_2,\ldots,\gamma_k\), and arbitrary prescribed lower gaps, there
are translations \(a_1<\cdots<a_k\) satisfying those gaps and

\[
 I(V_{a_j};V_{a_1},\ldots,V_{a_{j-1}})\leq\gamma_j
 \quad(2\leq j\leq k).                                  \tag{6.2}
\]

Consequently

\[
 \operatorname {TC}(V_{a_1},\ldots,V_{a_k})
 =\sum_{j=2}^k I(V_{a_j};V_{a_1},\ldots,V_{a_{j-1}})
 \leq\Gamma:=\sum_{j=2}^k\gamma_j.                      \tag{6.3}
\]

#### Proof

After \(a_1,\ldots,a_{j-1}\) have been fixed, their tuple is one fixed
finite-valued observable \(W_j\). Twofold mixing gives

\[
 {\cal L}(W_j,V\circ T^a)
 \longrightarrow {\cal L}(W_j)\otimes{\cal L}(V)
 \quad(a\to\infty)                                      \tag{6.4}
\]

in TV, atom by atom. On a fixed finite alphabet, mutual information tends
to zero with this TV distance. Choose \(a_j\) beyond the requested gap and
the threshold for \(\gamma_j\). The TC chain rule proves (6.3). \(\square\)

The lemma also allows a summable infinite budget by recursion, but every
finite statement below freezes a prefix before using it.

### 6.2 Total variation and all Bayesian decision risks

Let

\[
 P_k={\cal L}(V_{a_1},\ldots,V_{a_k}),\qquad
 Q_k={\cal L}(V)^{\otimes k}.                            \tag{6.5}
\]

With information in nats, Pinsker gives

\[
 d_{\rm TV}(P_k,Q_k)\leq\sqrt{\Gamma/2}.                 \tag{6.6}
\]

If \(\ell(s^k,a)\in[0,1]\) is any loss and decisions use the translated
share vector, then

\[
 |R^*_{P_k}(\ell)-R^*_{Q_k}(\ell)|\leq\sqrt{\Gamma/2}.    \tag{6.7}
\]

This follows by applying the TV expectation bound to every decision rule
and then taking infima. It compares the complete Bayesian joint laws,
including their slightly dependent secret priors, without conditioning on
rare parameter strings.

For normalized additive bit loss,

\[
 \ell(s^k,\widehat s^k)={1\over k}\sum_{j=1}^k
 {\bf1}_{\{s_j\ne\widehat s_j\}},                       \tag{6.8}
\]

the product-law optimum is the one-row Bayes error. Thus free translations
replicate the same average advantage for different secrets; they do not
improve a decision about one fixed \(S\).

### 6.3 Sup-state Le Cam tensor comparison and its exponential constant

One may instead condition on every vector parameter
\(\theta=(\theta_1,\ldots,\theta_k)\). Let
\({\cal E}^{[k]}_{\rm phys}\) be the actual translated experiment
\({\cal L}(X_{a_1},\ldots,X_{a_k}\mid S^k=\theta)\), and let
\({\cal E}_m^{\otimes k}\) be the product experiment. Put

\[
 \alpha=\min\{p,1-p\},\qquad
 \varepsilon=d_{\rm TV}(P_k,Q_k).                       \tag{6.9}
\]

If \(\varepsilon<\alpha^k\), direct conditioning of the two joint laws
gives the safe bound

\[
 \Delta({\cal E}^{[k]}_{\rm phys},{\cal E}_m^{\otimes k})
 \leq {2\varepsilon\over\alpha^k-\varepsilon}.           \tag{6.10}
\]

Indeed every product-prior atom has mass at least \(\alpha^k\), its actual
mass is at least \(\alpha^k-\varepsilon\), and normalizing the corresponding
joint-law slices costs at most the displayed amount. The exponential
\(\alpha^{-k}\) is not an artifact: ordinary TV closeness of Bayesian joint
laws does not uniformly control conditionals on exponentially rare secret
strings. Equation (6.7), rather than (6.10), is the stable comparison for
large \(k\).

### 6.4 Mutual information ledger

Write \(S_j=S\circ T^{a_j}\), \(X_j=X_m\circ T^{a_j}\), and
\(X_I^k=(X_{j,I})_{j\leq k}\). Data processing gives

\[
 \operatorname {TC}((S_j,X_{j,I})_{j\leq k})\leq\Gamma.   \tag{6.11}
\]

The entropy identities then give, exactly,

\[
 \begin{aligned}
 I(S^k;X_{[s]}^k)&\geq\sum_{j=1}^k I(S_j;X_j)-\Gamma
                   =kI(S;X_m)-\Gamma,\\
 I(S^k;X_I^k)&\leq\sum_{j=1}^kI(S_j;X_{j,I})+\Gamma
                   =kI(S;X_{m,I})+\Gamma.
 \end{aligned}                                           \tag{6.12}
\]

For the first inequality, use
\(H(S^k)\geq\sum_jH(S_j)-\Gamma\) and
\(H(S^k\mid X^k)\leq\sum_jH(S_j\mid X_j)\). For the second, use
\(H(S^k)\leq\sum_jH(S_j)\), \(H(X_I^k)\leq\sum_jH(X_{j,I})\), and
\(H(S^k,X_I^k)\geq\sum_jH(S_j,X_{j,I})-\Gamma\).

For large \(m\), the first line is linear with a positive slope and every
proper-coalition slope tends to zero. This is vector secret sharing on a
sparse selected translation set, not a lower-order correlation.

### 6.5 Conditional mutual information across role cuts

Let \(A,B,C\) be disjoint role sets and write \(W_{j,D}\) for the roles in
\(D\) in translated row \(j\). Define

\[
 \operatorname {TC}_D
 =\sum_{j=1}^kH(W_{j,D})-H(W_{1,D},\ldots,W_{k,D}).        \tag{6.13}
\]

Every \(\operatorname {TC}_D\) lies in \([0,\Gamma]\) by data processing.
Expanding four entropies gives the exact comparison

\[
 \begin{aligned}
 I(W_A^k;W_B^k\mid W_C^k)
  ={}&\sum_{j=1}^k I(W_{j,A};W_{j,B}\mid W_{j,C})\\
    &-\operatorname {TC}_{A\cup C}
     -\operatorname {TC}_{B\cup C}
     +\operatorname {TC}_{C}
     +\operatorname {TC}_{A\cup B\cup C}.
 \end{aligned}                                           \tag{6.14}
\]

Hence

\[
 \left|I(W_A^k;W_B^k\mid W_C^k)
       -k I(W_A;W_B\mid W_C)\right|\leq2\Gamma.          \tag{6.15}
\]

For a limiting proper-product row law \(\eta\ne\pi\), where
\(\pi=\bigotimes_i\pi_i\), put \(d=D(\eta\Vert\pi)\). If \(A,B,C\)
partition all roles with \(A,B\ne\varnothing\), the proper marginals make

\[
 I_\eta(W_A;W_B\mid W_C)=d.                              \tag{6.16}
\]

Indeed every proper-set entropy is the sum of one-role entropies, and the
only unsummed term is \(H(\eta)\). Thus (6.15) makes every complete role cut
carry \(kd+O(\Gamma)\) information. If the union of the cut is proper, its
one-row CMI tends to zero. Again the information remains a complete-cut
quantity.

### 6.6 Quantifier audit

The valid order is

\[
 \boxed{m\text{ fixed}\ \longrightarrow\ k,\Gamma\text{ fixed}
 \ \longrightarrow\ a_1,\ldots,a_k\text{ selected}.}     \tag{6.17}
\]

At the \(j\)-th placement, the past tuple is already fixed before the new
translation tends to infinity. None of the following exchanges is valid
under qualitative mixing:

* choose translations first and then let the internal shape \(m\) move;
* invoke a threshold uniform over all row shapes \(m\);
* let a newly built block \(V_m\) and its separating translation move on
  the same uncontrolled diagonal;
* use (6.10) uniformly as \(k\to\infty\).

A triangular construction may choose a finite \(k_m\) after each \(m\) and
then place its translations. It creates a moving vector decision problem,
not one fixed lower-order observable to which ordinary mixing applies.

---

## 7. Same-anchor repetitions and the redundancy identity

To amplify evidence about one secret \(S\), one needs coalitions
\(B_1,\ldots,B_k\) all sharing that anchor. They are not free common
translations of the complete row: common translation also moves the
anchor. In one source they may be obtained from several different bad
shapes rooted at the same time, but then their conditional dependence is
uncontrolled.

### Lemma 7.1 (exact common-secret total-correlation ledger)

For arbitrary finite \(S,B_1,\ldots,B_k\),

\[
 \operatorname {TC}(B_1,\ldots,B_k)
 -\operatorname {TC}(B_1,\ldots,B_k\mid S)
 =\sum_{j=1}^k I(S;B_j)-I(S;B_1,\ldots,B_k).             \tag{7.1}
\]

Therefore

\[
 \operatorname {TC}(B_1,\ldots,B_k)
 \geq\sum_{j=1}^k I(S;B_j)-H(S).                        \tag{7.2}
\]

#### Proof

Expand both total correlations into (conditional) entropies; all
\(H(B_j)\) terms cancel to give (7.1). Conditional TC is nonnegative and
\(I(S;B_1,\ldots,B_k)\leq H(S)\), proving (7.2). \(\square\)

If every bouquet has \(I(S;B_j)\geq d_0>0\), their unconditional redundancy
is at least \(kd_0-H(S)\). They cannot approach independent replicas in
the sense of Section 6. The identity allows two sharp extremes:

* all bouquets may reuse exactly the same posterior statistic, so the
  decision risk stops improving after the first;
* conditionally independent noisy replicas may harden the posterior, but
  their unconditional dependence through \(S\) still grows and their
  physical realization needs fresh same-anchor shares not supplied by
  common translations.

Neither extreme selects a proper physical role.

---

## 8. Overlapping translated windows and Blackwell composition

### 8.1 The exact sufficiency criterion

Let \({\cal G}\) be the observation in one window and let \({\cal H}\) be
the newly added part of an overlapping window, both about the same secret
\(S\). Projection always gives

\[
 {\cal E}({\cal G}\vee{\cal H})\succeq_B
 {\cal E}({\cal G}).                                      \tag{8.1}
\]

The reverse exact garbling holds if and only if \({\cal G}\) is sufficient
for \(S\) relative to the larger observation, equivalently

\[
 P(S=1\mid{\cal G}\vee{\cal H})=P(S=1\mid{\cal G})
 \quad\text{a.s.},                                      \tag{8.2}
\]

or

\[
 S\ \perp\!\!\!\perp\ {\cal H}\mid{\cal G}.           \tag{8.3}
\]

Lemma 5.1 gives the approximate version with the \(L^1\) posterior
difference. Literal overlap of physical coordinates proves neither (8.2)
nor (8.3). The added cells can carry a top interaction which is invisible
to each overlap face separately.

For a fixed finite row shape \(F_m\), overlapping common translations have
differences in the finite set \(F_m-F_m\). Mixing cannot be invoked on
those fixed differences. A chain of overlaps may make its endpoints
escape, but every intermediate conditional kernel is a new assertion;
stationarity and equality of the shared coordinates do not make the chain
Markov with respect to the secret.

### 8.2 A homogeneous one-source overlapping experiment

There is a sharp finite-state example using the same homogeneous observable
at every site. Let \(G\) be a finite abelian group, let

\[
 F=\{0=s_0<s_1<\cdots<s_{r-1}=D\},                     \tag{8.4}
\]

let \((\xi_t)\) be iid full-support noise, and define

\[
 X_{t+D}=\xi_t-\sum_{j=0}^{r-2}X_{t+s_j}.                \tag{8.5}
\]

The \(D\)-symbol register is a primitive finite-state Markov chain with
uniform stationary law. Indeed, from every register every possible
appended symbol has positive probability, the de Bruijn transition graph
is strongly connected, and the zero register has a self-loop. Summing the
transition probabilities over the missing predecessor symbol gives one,
so the uniform register law is stationary. The two-sided output shift
therefore mixes at all finite orders.

At every translate of \(F\), the row law is

\[
 P(x_0,\ldots,x_{r-1})
 =|G|^{-(r-1)}\vartheta\!\left(\sum_i x_i\right),        \tag{8.6}
\]

and every proper marginal is uniform product. Thus the literal translates
are overlapping copies of one pure full-coalition experiment made from the
single observable \(X_0\circ T^t=X_t\).

For \(G=\mathbb Z/2\mathbb Z\), write bits and let

\[
 \rho=E(-1)^{\xi_t}.                                    \tag{8.7}
\]

The parity of all shares is sufficient.  When \(\rho\ne0\), it is minimal
sufficient up to Blackwell equivalence and the induced binary experiment is
a BSC of bias \(|\rho|\); when \(\rho=0\), the experiment is trivial:

\[
 d_{\rm TV}(Q_0,Q_1)=|\rho|,qquad
 R^*={1-|\rho|\over2}.                                  \tag{8.8}
\]

Whenever an algebraic overlap chain cancels its internal symbols and uses
\(k\) distinct local constraints, the endpoint error is the sum of the
\(k\) independent noises. Its character bias is

\[
 |\rho|^k.                                               \tag{8.9}
\]

For the explicit shape \(F=\{0,1,2\}\), XORing the constraints at \(t\)
and \(t+1\) gives

\[
 X_t\oplus X_{t+3}=\xi_t\oplus\xi_{t+1},                \tag{8.10}
\]

so the endpoint experiment is exactly a BSC of bias \(|\rho|^2\). More
generally there is an exact Blackwell garbling

\[
 \operatorname {BSC}(|\rho|)\succeq_B
 \operatorname {BSC}(|\rho|^k)                         \tag{8.11}
\]

obtained by adding a BSC noise of bias \(|\rho|^{k-1}\). Thus even a valid
overlap composition makes deficiency from the trivial experiment decrease
to zero. It does not retain a fixed endpoint advantage.

At the hard endpoint \(|\rho|=1\), (8.5) is a deterministic finite-register
recurrence and its invariant system is finite/nonmixing. With full-support
noise it is all-orders mixing but has only the one fixed shape \(F\); along
every genuinely separated escaping row its experiments converge to
triviality. Sending \(D\to\infty\) changes the source.

---

## 9. Stress models

### 9.1 Hard XOR and finite quasigroup sharing

Let \(G\) be a finite group, take \(Y_1,\ldots,Y_s\) iid uniform, and set

\[
 X=Y_1\cdots Y_s.                                       \tag{9.1}
\]

Every proper role marginal is uniform product, while all shares determine
\(X\). For a balanced binary function of \(X\), the full binary experiment
is perfect and every proper experiment is trivial. This saturates

\[
 \Delta({\cal E}_{\rm full},{\cal U})={1\over2},\qquad
 \Delta({\cal E}_I,{\cal U})=0.                         \tag{9.2}
\]

Latin-quasigroup sharing has the same masking property without associativity
or a Fourier group law. It defeats any proposed descent based solely on
proper privacy, full Bayes advantage, likelihood sufficiency, Shannon
information, posterior convex order, or common secret-independent
randomization.

Imposed independently at every time on an \(r\)-role process, this is a
Bernoulli stationary catalogue. It is not an off-diagonal cluster of
powers of one scalar source: the roles are separate same-time coordinates.
Imposed as a hard relation at every translate of one one-dimensional shape,
it is a deterministic finite recurrence and is nonmixing. Thus it is a
valid abstract/overlap stress, not a counterexample to Rokhlin's problem.

### 9.2 Soft noisy parity

For fair signs \(S,Y_1,\ldots,Y_s\), define

\[
 P_\rho(s,y)=2^{-(s+1)}
 \left(1+\rho s\prod_{j=1}^s y_j\right),\qquad |\rho|\leq1. \tag{9.3}
\]

Every proper marginal is product. The full likelihood depends only on
\(C=\prod_jY_j\), so \(C\) is minimal sufficient and

\[
 d_{\rm TV}(Q_{+},Q_{-})=|\rho|,qquad
 \Delta({\cal E}_{\rm full},{\cal U})={|\rho|\over2}.     \tag{9.4}
\]

All proper posteriors equal \(1/2\). For \(0<|\rho|<1\), the joint law has
full support and there is no nonconstant deterministic common datum between
the secret and the shares. This separates Blackwell information from hard
decoding and from deterministic common information.

### 9.3 Primitive noisy recurrences

The model (8.5) is a literal one-source, stationary, overlapping realization
of (9.3) at one fixed shape. It proves that stationarity, exact translated
reuse of one likelihood table, a primitive Markov structure, and even exact
Blackwell composition are compatible with pure full-coalition information.
Its all-orders mixing proves at the same time that no persistent escaping
row is present.

### 9.4 Zero-entropy delayed codes and rank-one names

For a finite generator \(Z\) of an invertible zero-entropy system,

\[
 H(Z_0\mid Z_1,Z_2,\ldots)=0.                         \tag{9.5}
\]

Shifting and recursively decoding shows that every remote future half-line
generates the whole factor. Hence the tail experiment about any fixed
finite secret can be perfect. Nontrivial mixing zero-entropy systems,
including mixing rank-one systems, are therefore exact one-source stresses
against

\[
 \text{nontrivial tail experiment}\Longrightarrow
 \text{nonmixing or a compact finite reader}.             \tag{9.6}
\]

Finite decoder windows exist after each cutoff, but their endpoint and rule
can escape beyond any prescribed schedule. Lemma 5.4 explains the
necessity: a persistent far-future simulator cannot have a precompact
normalized kernel family. Cutting-and-stacking/rank-one constructions can
delay the next informative scale while retaining mixing and zero entropy.

One can use such delayed decoders to approximate a finite XOR sharing table
on disjoint remote intervals inside a transformation already mixing of all
orders. The decoder functions and their supports move with the requested
accuracy and scale. This is not a fixed-observable off-diagonal bad row,
but it shows that replacing the tail kernel by a fixed finite statistic is
not a consequence of mixing plus zero entropy.

### 9.5 Superlacunary rows

An arbitrary escaping row sequence may be thinned so that successive
shapes are superlacunary. In Theorem 5.2 this only makes
\(N_m\to\infty\) faster; it improves containment in the tail but supplies
no finite tail simulator. It also removes most exact overlap differences,
so an overlapping-window composition becomes less rather than more
available.

For every fixed \(m\), Section 6 may still place many common translations
after all mixing thresholds for that fixed shape. There is no threshold
uniform in \(m\). Finite LFSR, CRT, or block-code stages can realize any
prescribed finite catalogue by enlarging a register or changing a code;
their projective limit may be periodic, nonmixing, or lose the defect.
None is one fixed mixing source with a uniform defect along an infinite
superlacunary catalogue.

### 9.6 Nonstandard filtrations

The decreasing future filtration viewpoint agrees with, rather than
eliminates, the tail experiment. A nonconstant binary secret measurable at
every remote level remains separated under couplings whose two remote
sigma-fields are independent; if \(P(S=1)=p\), the two copies disagree with
probability \(2p(1-p)\). This is a non-I-cosiness obstruction, not a route
to standardness.

Split-word and brick filtrations show in the other direction that trivial
tail intersection does not by itself give the coupling regularity needed
for standardness. Product-type iid secret-sharing tuples can have
instantaneous pure synergy and a standard filtration because the secret is
not stored in every remote level. These examples separate filtration
memory from one-time Blackwell synergy.

No known nonstandard-filtration model in this audit realizes the required
fixed-observable, pairwise-separated, off-diagonal row of one mixing
\(\mathbb Z\)-source. It stresses the tail conclusion, not the original
hypothesis.

---

## 10. Off-diagonal realizability audit

The experiment properties fall into three levels which must not be
confused.

| model/property | stationary catalogue | literal translates in one source | escaping off-diagonal limit of fixed observables |
|---|---:|---:|---:|
| iid XOR/quasigroup role tuples | yes | only as same-time typed roles | no |
| hard relation at every translate of one shape | yes | yes | no: finite recurrence is nonmixing |
| full-support noisy recurrence | yes | yes, one fixed shape | no: it is all-orders mixing |
| finite LFSR/CRT/code catalogue | finite stage | source/register changes with stage | no fixed-source passage |
| zero-entropy delayed decoder | yes | yes, with moving windows/readers | no fixed observables |
| mixing rank-one/horocycle-type name | yes | yes | no known bad row |
| hypothetical least-order source | yes | yes, all common translates and overlaps | exactly the unresolved target |

An abstract law with every proper experiment trivial and the full experiment
nontrivial therefore cannot be advertised as an off-diagonal countermodel.
To have genuine graph origin it must satisfy, simultaneously:

1. one fixed probability source and one fixed finite list of role readers;
2. an infinite sequence of arbitrary signed pairwise-separated exponent
   tuples;
3. consistency of every overlap and every common translate as literal
   evaluations on the same path;
4. lower-order product convergence for every fixed proper test; and
5. a uniform nonzero full decision advantage along the ordinary row.

Theorems 5.2 and 6.1 are consequences of these requirements which an
unrelated catalogue need not satisfy. The known stresses either fail item
2, change the source/readers, or become nonmixing. None presently realizes
an abstract XOR/noisy-parity cluster as the escaping off-diagonal limit of
one fixed mixing source.

### 10.1 What literal origin adds beyond a stationary catalogue

At the experiment level, literal origin supplies exactly the following
audited additions:

* common shifts give identical experiments, not independent replicas;
* all late earliest-rooted observations lie in one decreasing future
  filtration, producing the parameter-independent tail garbling in
  Corollary 5.3;
* all role-rootings have compatible physical overlap equalities, but their
  parameters and typed tail kernels differ;
* after a row is frozen, remote common translations can be selected with an
  arbitrarily small TC budget;
* overlapping translations share literal symbols, but have no automatic
  conditional-sufficiency or Markov identity.

These properties are more than diagonal stationarity of an abstract
joining. They are nevertheless shared by the finite noisy recurrence at a
fixed shape, except for the infinite escaping catalogue. The unresolved
distinction is cross-scale constancy of the same source and same readers,
not another one-row decision invariant.

---

## 11. Exact theorem-strength classification

### 11.1 Unconditional lemmas proved here

From a least failed order and fixed finite observables, along arbitrary
signed pairwise-separated rows:

1. the full/proper experiment dichotomy (1.12)--(1.13), with exact TV,
   posterior, deficiency, and Bayes-risk constants;
2. exact projection garblings and posterior convex-order monotonicity;
3. the nested-sigma-field deficiency bound (5.3);
4. the one-source tail upper bound (5.8) for every decision problem;
5. exact Blackwell realization of every finite cluster experiment as a
   parameter-independent garbling of the fixed tail experiment, Corollary
   5.3;
6. the forward/backward/exterior anchoring audit and its lack of a common
   finite sufficient factor;
7. the precompact-simulator obstruction, Lemma 5.4;
8. after fixing one physical row, arbitrary finite translation tensorization
   with TC, TV, Bayes-risk, mutual-information, and CMI ledgers
   (6.3)--(6.15);
9. the exact common-secret redundancy identity (7.1); and
10. the exact conditional-sufficiency criterion for overlap composition and
    the \(\rho\mapsto\rho^k\) noisy-recurrence stress.

These are concrete comparison statements. None is labeled an order
descent.

### 11.2 False candidate lemmas

The following are false under the displayed intermediate hypotheses:

* full decision advantage forces one proper coalition advantage (XOR);
* the actual joint experiment is the Blackwell join or conditionally
  independent tensor of its marginals (parameter-dependent copula);
* a common random seed independent of the secret rules out synergy (4.2);
* literal overlap alone gives a Markov/Blackwell composition (8.2 is an
  extra identity);
* repeated valid compositions retain a fixed advantage (noisy recurrence
  gives \(\rho^k\));
* simultaneous tail factorizations for all anchor roles have a nontrivial
  common finite quotient (quasigroup sharing);
* the tail-to-cluster simulations admit a uniformly controlled physical
  finite-window reader, or an \(L^1\)-precompact family of such kernels
  (mixing zero-entropy delayed codes);
* superlacunarity supplies a uniform tensor or decoder threshold.

### 11.3 The first missing origin-sensitive statement

After Corollary 5.3, a successful theorem would have to say that the tail
kernel \(K_*\) which simulates a nontrivial full cluster has a nontrivial
fixed lower-complexity quotient. One sufficient form would be:

> **Compact tail-sufficiency assertion.** For every least-order
> off-diagonal cluster, some nontrivial binary garbling of its fixed tail
> upper experiment admits simulators whose normalized kernel coordinates
> are L1-precompact and are supported on a uniformly bounded number of
> physical role clusters.

Lemma 5.4 would turn this into a twofold/lower-order contradiction. But
the assertion is not a general theorem about mixing zero-entropy sources;
it must distinguish the particular tail kernel forced by an infinite bad
off-diagonal catalogue. Proving that distinction is an origin-sensitive
least-order induction step, not a routine consequence of Blackwell theory.

An alternative would be a **parameter-independent overlap-gluing
assertion** producing (8.2) along a bounded chain while retaining a fixed
amount of posterior spread. XOR disproves it for abstract experiments,
and primitive noisy recurrences show that even valid gluing may contract the
spread. A uniform noncontracting version peculiar to an infinite escaping
one-source catalogue is likewise theorem-strength.

The statistical-decision mechanism therefore reaches a precise fixed
object—the tail upper experiment—and a precise obstruction—noncompact
simulation. Standard Blackwell order, deficiency, tensorization, common
information, and Bayesian risk comparison do not by themselves cross that
obstruction.
