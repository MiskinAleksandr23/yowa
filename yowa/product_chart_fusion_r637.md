# R-637 — Product-chart fusion and the self-fitting interval wall

**Status.**  Completed/registered and independently audited.  There is a fully
quantified sufficient fusion certificate below: summably small chart moves,
growing finite cylinder controls, and exactly concatenated time intervals
produce a Cauchy sequence whose limit is still an invertible generating
product chart, with an explicit Fano bound on every deletion error.  Ordinary
twofold mixing does not by itself supply the certificate.  It supplies a
finite eventual threshold after the window length and the current protected
control have been fixed.  A conservative construction which certifies a
no-gap stage only by that eventual threshold has its start fixed by the
preceding endpoint, producing the self-fitting inequality below.  Isolated
legal starts before the eventual threshold are not excluded.

There is also a second, independent obstruction to the most natural fusion.
If an old block is frozen as a cylinder code and a consecutive new block is
sent to a fresh coordinate while the old code is protected, the control must
move by at least the total-variation dependence of the two blocks.  For a
nontrivial finite zero-entropy generator, a long immediate past and the next
symbol have dependence bounded away from zero.  Thus monotone protected-code,
nested-head, and shrinking-support versions cannot have moves tending to
zero.  A viable construction would have to move old and new predictors
jointly while preserving only their individual deletion estimates.  No such
relative repair lemma follows from Lemma 4.1A of R-635.

No single chart satisfying the eventual-tail property is constructed here,
and no implication from twofold to multiple mixing is claimed.

---

## 0. Verdict

Identify the nonatomic standard probability space with

\[
 \Omega=[0,1]^{\mathbb N},\qquad
 \mathcal C_i=\sigma(u_j:j\ne i),                    \tag{0.1}
\]

and represent a product chart by
\(g\in G:=\operatorname {Aut}(\Omega,\lambda^{\mathbb N})\).  For a
finite partition \(\mathcal P\), put

\[
 e_{\mathcal P,i}(n;g)
   :=H(gT^n\mathcal P\mid\mathcal C_i)
    =H(T^n\mathcal P\mid g^{-1}\mathcal C_i).        \tag{0.2}
\]

The audit has five exact conclusions.

1.  A protected-cylinder fusion really would close the problem.  Suppose
    consecutive intervals \(J_s=[a_s,b_s]\), partial charts \(g_s\),
    fresh cylinder partitions \(\mathcal W_s\), and control-movement
    budgets \(\delta_s\) satisfy the certificate in Theorem 2.1.  If
    \(q_s=\sum_{t>s}\delta_t\), then the limiting product chart obeys

    \[
      e_{\mathcal P_r,i}(n;g_\infty)
      \le F_{M_r}(q_s)
      \quad(r,i\le s,\ n\in J_s),                   \tag{0.3}
    \]

    where \(F_M\) is the Fano modulus in (1.4).  Since the intervals have
    no gaps and \(q_s\to0\), this proves the desired eventual-tail limit on
    a dense family and hence on every finite partition.  Completeness of the
    two-sided automorphism metric, rather than compactness of graph laws,
    keeps the limit invertible and generating.

2.  Lemma 4.1A of R-635 realizes one proposed stage precisely when

    \[
      \eta\left(\mathcal D_s,
       g_{s-1}\!\bigvee_{\substack{r\le s\\0\le j\le L_s}}
                  T^{a_s+j}\mathcal P_r\right)
      \le\delta_s.                                  \tag{0.4}
    \]

    Here \(\mathcal D_s\) is the current finite cylinder control.  For a
    fixed \(L\), mixing gives a finite eventual threshold
    \(\tau_s(L;g_{s-1},\mathcal D_s,\delta_s)\).  The exact no-gap legality
    condition is (0.4) at the prescribed start.  A schedule certified solely
    by eventual thresholds is guaranteed legal if

    \[
      a_s\ge \tau_s(L_s;g_{s-1},\mathcal D_s,\delta_s),
      \qquad a_{s+1}=a_s+L_s+1.                     \tag{0.5}
    \]

    The next threshold depends on the correction and fresh code selected
    using \(L_s\).  Twofold mixing has no statement that solves this
    self-fitting recurrence.

3.  The limitation of threshold-only certification is logical even before
    dynamics are reinserted.  Section 4
    gives monotone abstract threshold profiles

    \[
       \tau_s(L)=A_s+L,\qquad A_s=2^{2^s},           \tag{0.6}
    \]

    for which every fixed length has a finite eventual threshold, but no
    finite initial start admits an infinite consecutive threshold-certified
    stage schedule.
    This is an adversarial quantifier model, not a claim that one mixing
    transformation realizes (0.6).  Arbitrarily slow mixing rank-one
    systems explain why the missing uniform rate cannot be silently supplied
    by qualitative mixing; they are not counterexamples, and in fact mixing
    rank-one transformations mix of all orders.

4.  Freshening while protecting has an optimal lower bound.  If
    \(k\mathcal Q=\mathcal W\), where \(\mathcal W\) has the law of
    \(\mathcal Q\) and is independent of a finite control \(\mathcal D\),
    then

    \[
      \Pr\{\mathcal D(kx)\ne\mathcal D(x)\}
      \ge \eta(\mathcal D,\mathcal Q).               \tag{0.7}
    \]

    Lemma 4.1A attains equality.  For a nontrivial finite zero-entropy
    generator \(\mathcal P\),

    \[
      \liminf_{L\to\infty}
      \eta\left(\bigvee_{j=-L}^{-1}T^j\mathcal P,
                 \mathcal P\right)>0.               \tag{0.8}
    \]

    Consequently, a control which accurately retains a growing immediate
    past cannot be moved by \(o(1)\) while the next symbol is made fresh.

5.  Summability has two different roles.  Summable chart movement is a safe
    way to retain an actual chart.  What zero entropy forbids is summable
    **per-time deletion error**.  If \(\ell_s=|J_s|\), the bound (0.3) and
    Proposition 6.1 of R-635 force, for every zero-entropy generator and
    every fixed deletion coordinate,

    \[
      \sum_s \ell_s F_M(q_s)=\infty.                 \tag{0.9}
    \]

    A proposed fusion with \(q_s=2^{-s}\), for example, must use enough
    long blocks that \(\sum_s\ell_s s2^{-s}=\infty\).  This necessary long
    horizon makes the threshold problem harder; it does not contradict a
    summable Cauchy movement ledger.

The surviving positive condition is therefore a relative, fixed-start
repair/self-fitting lemma which may move old predictors jointly with the new
one while keeping all previously assigned componentwise deletion tolerances.
That condition is already theorem-strength: combined with Theorem 2.1 and
the closing theorem of R-635, it proves mixing of every finite order.

---

## 1. Metrics, controls, and continuity ledgers

### 1.1 The chart group

Fix a compatible complete metric \(d_G\) on the weak Polish group \(G\)
which controls both an automorphism and its inverse.  One may start from a
countable generating Boolean algebra \((D_j)\) and the usual two-sided weak
metric

\[
 \sum_{j\ge1}2^{-j-1}
 \left(\mu(gD_j\triangle hD_j)
       +\mu(g^{-1}D_j\triangle h^{-1}D_j)\right),    \tag{1.1}
\]

and replace it by a compatible complete metric if necessary.  The only
properties used below are these:

* \(d_G(g_s,g_{s-1})\le\gamma_s\) and
  \(\sum_s\gamma_s<\infty\) imply \(g_s\to g_\infty\in G\);
* convergence in \(G\) implies convergence in measure of the images of
  each fixed finite partition;
* the limit is an invertible measure-algebra automorphism.  Pulling back the
  reference coordinates by it therefore gives independent uniforms which
  still generate the whole source algebra.

The last point is exactly what a weak limit of graph couplings does not
provide.

For labeled finite partitions \(\mathcal R=(R_a)\) and
\(\mathcal S=(S_a)\) with the same label set, write

\[
 d_{\rm lab}(\mathcal R,\mathcal S)
   :=\mu\{\mathcal R\ne\mathcal S\}
    ={1\over2}\sum_a\mu(R_a\triangle S_a).          \tag{1.2}
\]

If \(\phi\) is a coarsening of labels, then

\[
 d_{\rm lab}(\phi(\mathcal R),\phi(\mathcal S))
 \le d_{\rm lab}(\mathcal R,\mathcal S).            \tag{1.3}
\]

For \(M\ge2\), define

\[
 F_M(x):=h_2(\bar x)+\bar x\log(M-1),
 \qquad \bar x=\min\{x,1-1/M\};                    \tag{1.4}
\]

put \(F_1=0\).  If an \(M\)-atom partition \(\mathcal R\) is within label
error \(x\) of an \(\mathcal A\)-measurable partition, Fano gives

\[
 H(\mathcal R\mid\mathcal A)\le F_M(x).             \tag{1.5}
\]

### 1.2 Finite cylinder controls really control a chart move

Let \(g\in G\), let \(V\) be a prescribed neighborhood of \(g\), and put
\(V_0=Vg^{-1}\), an identity neighborhood.  Exactly as in the proof of
Theorem 4.2 of R-635, there are a finite cylinder partition \(\mathcal D\)
and \(\theta>0\) such that

\[
 \mu\{\mathcal D(kx)\ne\mathcal D(x)\}\le\theta
 \quad\Longrightarrow\quad kg\in V.                \tag{1.6}
\]

The same label event controls both images and inverse images of every union
of \(\mathcal D\)-atoms.  Approximate the finitely many sets testing
\(V_0\) by cylinder unions to obtain (1.6).  Thus, at stage \(s\), the
control may be enlarged so that movement at most \(\theta_s\) also implies

\[
 d_G(k_sg_{s-1},g_{s-1})<\gamma_s.                  \tag{1.7}
\]

This is the Cauchy part of the fusion.  It is separate from the accuracy
with which old predictor cylinders are retained.

---

## 2. The exact protected-cylinder fusion theorem

Let \((\mathcal P_r)_{r\ge1}\) be a countable family of finite labeled
partitions dense in the Rokhlin metric, and let \(M_r\) be the number of
their positive atoms.

### Theorem 2.1 (quantified no-gap product-chart fusion)

Assume there are the following data.

1. Integers

   \[
     J_s=[a_s,b_s],\qquad a_1=N_0,qquad
     a_{s+1}=b_s+1,                                  \tag{2.1}
   \]

   with \(b_s\ge a_s\).  Thus \((J_s)\) partitions
   \([N_0,\infty)\cap\mathbb Z\) into finite consecutive intervals.

2. Charts \(g_s\in G\), with \(g_0\) arbitrary, and corrections
   \(k_s=g_sg_{s-1}^{-1}\) satisfying

   \[
     d_G(g_s,g_{s-1})\le\gamma_s,qquad
     \sum_s\gamma_s<\infty.                         \tag{2.2}
   \]

3. Finite reference cylinder partitions \(\mathcal D_s\) and finite
   one-coordinate partitions \(\mathcal W_s\), where \(\mathcal W_s\)
   is measurable in a coordinate \(u_{j_s}\) with \(j_s>s\), such that

   \[
     \mathcal D_t\succeq\mathcal W_s
     \quad\text{whenever }t>s.                      \tag{2.3}
   \]

4. For

   \[
     \mathcal Q_s
      :=\bigvee_{\substack{1\le r\le s\\n\in J_s}}
         T^n\mathcal P_r,                            \tag{2.4}
   \]

   the current chart exactly codes the stage target:

   \[
     g_s\mathcal Q_s=\mathcal W_s.                  \tag{2.5}
   \]

5. The later controls move by

   \[
     \mu\{\mathcal D_s(k_sx)\ne\mathcal D_s(x)\}
     \le\delta_s,\qquad \delta_s>0,\qquad
     \sum_s\delta_s<\infty.                         \tag{2.6}
   \]

Then \(g_s\to g_\infty\in G\), so \(g_\infty\) is an invertible
generating product chart.  If

\[
 q_s:=\sum_{t>s}\delta_t,                            \tag{2.7}
\]

then, for \(r,i\le s\) and \(n\in J_s\),

\[
 H(g_\infty T^n\mathcal P_r\mid\mathcal C_i)
 \le F_{M_r}(q_s).                                   \tag{2.8}
\]

Consequently

\[
 H(T^n\mathcal P\mid g_\infty^{-1}\mathcal C_i)
 \longrightarrow0                                  \tag{2.9}
\]

for every fixed \(i\) and every finite partition \(\mathcal P\).

#### Proof

Equation (2.2) and completeness give \(g_s\to g_\infty\in G\).  In
particular the limit is an automorphism, not merely a bistochastic graph
limit.  Its pulled-back reference coordinates are iid and generate.

Fix \(s\).  Since \(\mathcal D_t\) refines \(\mathcal W_s\) for every
\(t>s\), (2.6) implies

\[
 d_{\rm lab}(k_t\mathcal W_s,\mathcal W_s)\le\delta_t.
                                                               \tag{2.10}
\]

For \(K_{m,s}=k_mk_{m-1}\cdots k_{s+1}\), invariance of measure and the
triangle inequality give the telescope

\[
 \begin{aligned}
 d_{\rm lab}(K_{m,s}\mathcal W_s,\mathcal W_s)
 &\le d_{\rm lab}(K_{m-1,s}\mathcal W_s,\mathcal W_s)
      +d_{\rm lab}(k_m\mathcal W_s,\mathcal W_s)\\
 &\le\sum_{t=s+1}^m\delta_t.                         \tag{2.11}
 \end{aligned}
\]

Pass to the limit in measure.  Since
\(g_m\mathcal Q_s=K_{m,s}g_s\mathcal Q_s
=K_{m,s}\mathcal W_s\), (2.5) and (2.11) yield

\[
 d_{\rm lab}(g_\infty\mathcal Q_s,\mathcal W_s)\le q_s.       \tag{2.12}
\]

For \(r\le s\) and \(n\in J_s\), there is a label coarsening \(\phi\)
such that \(T^n\mathcal P_r=\phi(\mathcal Q_s)\).  By (1.3),

\[
 d_{\rm lab}(g_\infty T^n\mathcal P_r,
             \phi(\mathcal W_s))\le q_s.            \tag{2.13}
\]

Because \(j_s>s\ge i\), the predictor \(\phi(\mathcal W_s)\) is
\(\mathcal C_i\)-measurable.  Equation (1.5) proves (2.8).

The unique interval index \(s=s(n)\) tends to infinity with \(n\), and
\(q_s\to0\).  Thus (2.8) proves (2.9) for every member of the dense family.
The Rokhlin-metric approximation argument from Section 1.4 of R-635 extends
it to every finite partition. \(\square\)

### 2.2 Banach--Mazur interpretation

The theorem can be implemented with nested balls rather than the explicit
metric sum.  At stage \(s\), center a smaller closed ball at \(g_s\), make
its diameter less than \(2^{-s}\), and use entropy continuity to keep all
already certified component conditions inside their assigned margins.  The
intersection is the single chart \(g_\infty\).  Lemma 4.1A supplies the
new center if its control-dependence number is below the amount of movement
allowed by the preceding ball.

This game description does not create a legal move.  The exact legal-move
condition and the stronger eventual-threshold certificate are separated
next.  The prescribed start obstructs the latter; pre-threshold legal moves
would require additional dynamical information.

### 2.3 The zero-entropy length ledger

Suppose \(\mathcal P_r=\mathcal P\) is a nontrivial finite zero-entropy
generator with \(M\) atoms.  Fix \(i\).  For all sufficiently large \(s\),
(2.8) applies at every \(n\in J_s\).  Proposition 6.1 of R-635 says

\[
 \sum_{n\ge0}H(g_\infty T^n\mathcal P\mid\mathcal C_i)=\infty.       \tag{2.14}
\]

Writing \(\ell_s=|J_s|\), comparison with (2.8) proves the necessary
condition

\[
 \boxed{\quad \sum_s\ell_sF_M(q_s)=\infty.\quad}     \tag{2.15}
\]

This is only a necessary upper-bound audit; it does not assert equality or
a lower bound stage by stage.  It cleanly separates two ledgers:

* \(\sum\gamma_s<\infty\) and \(\sum\delta_s<\infty\) secure the chart;
* the repeated per-time error envelope must be nonsummable after it is
  multiplied by the block lengths.

For small \(x\), \(F_M(x)=O(x\log(1/x))\).  Hence \(q_s=2^{-s}\) forces
\(\sum_s\ell_s s2^{-s}=\infty\).  A diagonal proof choosing both rapidly
summable tail movement and short intervals cannot be valid on the
zero-entropy stress.

---

## 3. What Lemma 4.1A supplies at one fusion stage

Fix a current chart \(g\), a finite cylinder control \(\mathcal D\), a
stage index \(s\), a prescribed start \(a\), a tolerance \(\delta>0\),
and a length \(L\ge0\).  Put

\[
 \mathcal R_{s,L}
   :=\bigvee_{\substack{1\le r\le s\\0\le j\le L}}
       T^j\mathcal P_r                              \tag{3.1}
\]

and define the dependence cost

\[
 d_s(a,L;g,\mathcal D)
   :=\eta\left(\mathcal D,gT^a\mathcal R_{s,L}\right).              \tag{3.2}
\]

The target partition in (3.2) is exactly
\(g\bigvee_{r\le s,\,n\in[a,a+L]}T^n\mathcal P_r\).  Lemma 4.1A of
R-635 gives a correction \(k\) and a partition \(\mathcal W\) in one
fresh coordinate outside \(\{1,\ldots,s\}\) and outside the support of
\(\mathcal D\), with

\[
 kgT^a\mathcal R_{s,L}=\mathcal W,\qquad
 \Pr\{\mathcal D(kx)\ne\mathcal D(x)\}=d_s(a,L;g,\mathcal D).       \tag{3.3}
\]

Thus (3.3) is a legal stage of Theorem 2.1 whenever

\[
 d_s(a,L;g,\mathcal D)\le\delta.                    \tag{3.4}
\]

The number in (3.2) is nondecreasing in \(L\): projecting a refined target
partition to a coarser one cannot increase proximity to the product law.

### 3.1 Threshold and horizon functions

For frozen \((s,g,\mathcal D,\delta)\), define

\[
 \tau_s(L;g,\mathcal D,\delta)
 :=\min\left\{A\in\mathbb N_0:\ d_s(a,L;g,\mathcal D)\le\delta
                    \text{ for every }a\ge A\right\},              \tag{3.5}
\]

and

\[
 H_s(a;g,\mathcal D,\delta)
 :=\sup\bigl(\{-1\}\cup
       \{L\in\mathbb N_0:d_s(a,L;g,\mathcal D)\le\delta\}\bigr)
 \in\{-1\}\cup\mathbb N_0\cup\{\infty\}.                       \tag{3.6}
\]

For every fixed \(L\), twofold mixing of the two fixed finite partitions
\(g^{-1}\mathcal D\) and \(\mathcal R_{s,L}\) gives

\[
 \tau_s(L;g,\mathcal D,\delta)<\infty.               \tag{3.7}
\]

Equivalently, for every fixed \(L\),
\(H_s(a;g,\mathcal D,\delta)\ge L\) eventually.  This is the entire
rate-free content of mixing used in Theorem 4.2 of R-635.

A no-gap fusion must choose \(L_s=b_s-a_s\) at the already prescribed
start \(a_s=b_{s-1}+1\).  Its exact stage condition is

\[
 d_s(a_s,L_s;g_{s-1},\mathcal D_s)\le\delta_s,
 \quad\text{equivalently}\quad
 H_s(a_s;g_{s-1},\mathcal D_s,\delta_s)\ge L_s.
\]

A conservative schedule using only the eventual-threshold information in
(3.7) is guaranteed legal by the stronger numerical condition

\[
 \boxed{
   a_s\ge
   \tau_s(L_s;g_{s-1},\mathcal D_s,\delta_s),
   \qquad a_{s+1}=a_s+L_s+1.}                        \tag{3.8}
\]

The next state is

\[
 g_s=k_s(L_s)g_{s-1},\qquad
 \mathcal D_{s+1}\succeq\mathcal D_s\vee\mathcal W_s(L_s),        \tag{3.9}
\]

so even the next threshold is selected only after \(L_s\) has selected
\(k_s\) and \(\mathcal W_s\).

### Lemma 3.1 (fully quantified self-fitting envelope is sufficient)

Suppose there are nondecreasing functions
\(\overline\tau_s:\mathbb N_0\to\mathbb N\) such that, for every history
reachable by (3.3)--(3.9),

\[
 \tau_s(L;g_{s-1},\mathcal D_s,\delta_s)
 \le\overline\tau_s(L)                              \tag{3.10}
\]

for every \(L\).  Suppose further that finite cutpoints
\(a_1<a_2<\cdots\) exist with

\[
 a_s\ge\overline\tau_s(a_{s+1}-a_s-1)               \tag{3.11}
\]

and that the controls in (3.9) also enforce (2.2)--(2.3).  Then Lemma
4.1A at lengths \(L_s=a_{s+1}-a_s-1\) constructs all the data of Theorem
2.1.  In particular, if \(\sum\delta_s<\infty\), the limiting chart
satisfies the eventual-tail property.

#### Proof

Equations (3.10)--(3.11) imply (3.8), so (3.3) supplies the next correction
and fresh code.  Apply dependent choice, then Theorem 2.1. \(\square\)

The envelope is deliberately uniform over the corrections reachable from
earlier choices.  Qualitative mixing proves only (3.7) after one history and
one \(L\) have been frozen.  It proves neither (3.10) nor the existence of
cutpoints in (3.11).

### 3.2 One-step threshold look-ahead and its circular inequality

Suppose a proposed proof fixes a desired next length \(L^+\).  To make the
current endpoint reach its mixing threshold, it needs a current length
\(L\) satisfying both

\[
 \begin{aligned}
 a&\ge\tau_s(L;g,\mathcal D,\delta_s),\\
 a+L+1&\ge
 \tau_{s+1}\bigl(L^+;k(L)g,
      \mathcal D\vee\mathcal W(L)\vee\mathcal E_{s+1},
      \delta_{s+1}\bigr).                           \tag{3.12}
 \end{aligned}
\]

Here \(\mathcal E_{s+1}\) denotes the extra cylinder tests required by the
next metric neighborhood and coordinate list.  The first inequality asks
the start to lie beyond a threshold which grows with the current length;
the second asks that length to reach a threshold depending on the chart
produced by that same length.  Formula (3.12), rather than a vague appeal to
"choose the blocks sufficiently long," is the self-fitting gap for this
threshold-certified construction.

A \(K\)-stage look-ahead freezes finitely many analogues of (3.12), but its
last endpoint still faces the same condition.  Passing to an infinite
look-ahead requires an infinite branch of threshold-certified nodes; that
is not a consequence of finite-window density.  An infinite branch using
uncertified pre-threshold legal nodes is a separate possibility.

---

## 4. A finite-threshold certification adversary

The following abstract model isolates exactly what cannot be deduced from
the eventual-threshold quantifiers in (3.7).  It models a construction which
uses only the certified tail \(a\ge\tau_s(L)\); it does not exclude isolated
legal starts with \(a<\tau_s(L)\), and it is not asserted to be the complete
mixing profile of a single transformation.

At stage \(s\), an interval starting at \(a_s\) and having length parameter
\(L_s\) (so it contains \(L_s+1\) times) is declared
**threshold-certified** when

\[
 a_s\ge\tau_s(L_s).                                  \tag{4.1}
\]

Consecutive coverage imposes

\[
 a_{s+1}=a_s+L_s+1.                                  \tag{4.2}
\]

Let

\[
 A_s=2^{2^s},\qquad \tau_s(L)=A_s+L.                 \tag{4.3}
\]

For each fixed \((s,L)\), every \(a\ge A_s+L\) is threshold-certified.  The
certified set is monotone in \(a\), and certification of \(L\) implies
certification of every shorter length.  Thus this profile has all formal
eventual-threshold properties supplied by qualitative mixing.

### Proposition 4.1 (finite eventual thresholds need not self-fit)

There are no finite \(a_1\) and sequences \((a_s,L_s)_{s\ge1}\) satisfying
(4.1)--(4.3) at every stage.

#### Proof

Threshold certification gives

\[
 L_s\le a_s-A_s.                                     \tag{4.4}
\]

In particular a stage is certification-dead if \(a_s<A_s\).  If it is
certified, (4.2) and
(4.4) give the exact maximum-growth bound

\[
 a_{s+1}\le2a_s-A_s+1\le2a_s+1.                    \tag{4.5}
\]

Hence, by induction,

\[
 a_s+1\le2^{s-1}(a_1+1).                            \tag{4.6}
\]

For every finite \(a_1\), the double exponential
\(A_s=2^{2^s}\) eventually exceeds the right side of (4.6).  Then
\(a_s<A_s=\tau_s(0)\), so not even a singleton interval is certified.
\(\square\)

The accompanying checker `verify_r637_fusion_scheduler.py` verifies the
recurrence by brute force on finite instances, checks that the greedy
choice in (4.4) achieves the exact maximal reachable next start, and checks
the closed form (4.6).

The stage dependence in (4.3) models the genuinely growing protected
control, the shrinking movement budget, and the growing list of target
partitions and deletion coordinates.  Repeating a fixed stage forever
would evade (4.3), but it would also freeze these requirements and would
not establish the desired simultaneous limit.  A different fusion that can
cover new times without adding protected information is not described by
this model; Section 6 explains what such a repair would have to prove.

Arbitrarily slow mixing is relevant only as a stress on a proposed uniform
bound.  Cutting-and-stacking can delay selected finite-test decorrelations
beyond prescribed scales, so no rate such as (3.10) may be inferred from
the word "mixing."  Proposition 4.1 is a countermodel to threshold-only
certification, not a construction of a twofold-mixing/non-multiple-mixing
automorphism and not an exclusion of schedules exploiting additional
pre-threshold dynamical data.

---

## 5. Freshening has an optimal protected-control cost

The threshold problem is not the only failure of the monotone scheme.
There is an exact local lower bound.

### Lemma 5.1 (control-movement lower bound)

Let \(\mathcal D\) and \(\mathcal Q\) be finite labeled partitions.  Let
\(\mathcal W\) have the same atom probabilities as \(\mathcal Q\) and be
independent of \(\mathcal D\).  If a measure-preserving automorphism \(k\)
satisfies

\[
 k\mathcal Q=\mathcal W,                             \tag{5.1}
\]

then

\[
 \Pr\{\mathcal D(kx)\ne\mathcal D(x)\}
 \ge \eta(\mathcal D,\mathcal Q).                   \tag{5.2}
\]

Lemma 4.1A of R-635 is optimal: its coupling attains equality.

#### Proof

Condition on the source label \(\mathcal Q(x)=a\).  By (5.1), \(kx\) is
distributed as a point conditioned on \(\mathcal W=a\).  Independence of
\(\mathcal W\) and \(\mathcal D\) says that
\(\mathcal D(kx)\), conditional on \(\mathcal Q(x)=a\), has the
unconditional law of \(\mathcal D\).  Consequently

\[
 (\mathcal D(kx),\mathcal Q(x))
 \sim \mathcal L(\mathcal D)\otimes\mathcal L(\mathcal Q),          \tag{5.3}
\]

whereas
\((\mathcal D(x),\mathcal Q(x))\) has the original joint law.  These two
random pairs are coupled so that their second labels agree.  The coupling
inequality bounds their total variation by the probability that their first
labels differ, giving (5.2). \(\square\)

### 5.1 Quantified zero-entropy dependence

Let \(\mathcal P\) be a nontrivial finite generator of a zero-entropy
invertible system.  Put \(M=|\mathcal P|\), \(h=H(\mathcal P)>0\), and

\[
 \mathcal B_L=\bigvee_{j=-L}^{-1}T^j\mathcal P.      \tag{5.4}
\]

The entropy-rate identity gives

\[
 H(\mathcal P\mid\mathcal B_L)\downarrow0.          \tag{5.5}
\]

For finite \(\mathcal D,\mathcal Q\), maximal coupling conditional on
\(\mathcal D\) produces a copy \(\mathcal Q'\), independent of
\(\mathcal D\), with the same marginal law and

\[
 \Pr\{\mathcal Q'\ne\mathcal Q\}=\eta(\mathcal D,\mathcal Q).       \tag{5.6}
\]

Conditional entropy continuity therefore gives

\[
 H(\mathcal Q)-H(\mathcal Q\mid\mathcal D)
 \le F_M(\eta(\mathcal D,\mathcal Q)).               \tag{5.7}
\]

Apply (5.7) to (5.4).  Choose \(L_0\) so that the left side is at least
\(h/2\) for \(L\ge L_0\), and set

\[
 c_{\mathcal P}
 :=\inf\{x\in[0,1-1/M]:F_M(x)\ge h/2\}>0.           \tag{5.8}
\]

Then

\[
 \eta(\mathcal B_L,\mathcal P)\ge c_{\mathcal P}
 \qquad(L\ge L_0).                                  \tag{5.9}
\]

This proves (0.8) with an explicit constant determined by the alphabet and
one-symbol entropy.

### Lemma 5.2 (approximate protected-past obstruction)

Let \(\widehat{\mathcal B}\) be measurable with respect to a control
\(\mathcal D\), and suppose

\[
 d_{\rm lab}(\widehat{\mathcal B},g\mathcal B_L)\le\rho.            \tag{5.10}
\]

Then

\[
 \eta(\mathcal D,g\mathcal P)
 \ge c_{\mathcal P}-2\rho                           \tag{5.11}
\]

for \(L\ge L_0\).  Hence every correction which sends
\(g\mathcal P\) to a fresh partition independent of \(\mathcal D\) moves
the control on a set of measure at least
\(c_{\mathcal P}-2\rho\).

#### Proof

Data processing gives
\(\eta(\mathcal D,g\mathcal P)
\ge\eta(\widehat{\mathcal B},g\mathcal P)\).  Replacing
\(\widehat{\mathcal B}\) by \(g\mathcal B_L\) changes their joint laws by
at most \(\rho\) and the corresponding product laws by at most \(\rho\).
Thus the two dependence numbers differ by at most \(2\rho\).  Invariance
of the source joint law under \(g\), followed by (5.9), proves (5.11).
Lemma 5.1 proves the last assertion. \(\square\)

### 5.2 Consequence for block-by-block fusion

Suppose each completed interval is encoded into a cylinder
\(\mathcal W_r\), all old \(\mathcal W_r\)'s are added to the growing
control, and later corrections retain those labels with vanishing total
error.  If the join of the retained codes predicts a growing immediate
past block with error \(\rho_s\to0\), then Lemma 5.2 says that making the
next symbol, or any new block containing it, exactly fresh costs at least
\(c_{\mathcal P}-o(1)\).  The movements cannot tend to zero, let alone be
summable.

Making the new interval longer cannot help: dependence is monotone under
refinement of the target.  Looking farther ahead likewise cannot remove
the dependence at the first consecutive time.

This obstruction applies to the monotone use of Lemma 4.1A in Theorem 2.1.
Theorem 2.1 remains a correct sufficient certificate, but its most obvious
stage realization is incompatible with the zero-entropy stress.  A
successful scheme would have to abandon exact monotone retention of the old
cylinder predictors and repair them jointly.

---

## 6. Nested supports, backward fusion, and relative repair

### 6.1 Shrinking spatial supports

There is a legitimate way to get an automorphism limit without summing the
support measures.  Suppose

\[
 E_{s+1}\subseteq E_s,qquad \mu(E_s)\downarrow0,qquad
 k_s(E_s)=E_s,\qquad k_s=\operatorname{id}\text{ on }E_s^c.          \tag{6.1}
\]

Then the tail compositions are the identity off \(E_s\).  Both maps and
inverses of the partial products are Cauchy in the uniform support metric:
for \(m>s\), the tail product \(k_m\cdots k_{s+1}\) is supported in
\(E_s\), so its distance from the identity is at most \(\mu(E_s)\).
Consequently the partial products converge, in particular in the weak
two-sided topology, to an automorphism.  The series
\(\sum_s\mu(E_s)\) may diverge.  Literal pointwise eventual stabilization
needs the additional nesting of the pulled-back supports
\(g_s^{-1}E_s\); it does not follow merely from nesting the reference
supports.

This topological observation does not localize the recoding problem.  If
\(k\) is supported on \(E\) and \(k\mathcal Q=\mathcal W\), then

\[
 \mathcal Q(x)=\mathcal W(x)\quad(x\notin E),
 \qquad
 d_{\rm lab}(\mathcal Q,\mathcal W)\le\mu(E).        \tag{6.2}
\]

Thus a globally different target and fresh code cannot be matched by a
shrinking support.  More generally, if \(\mathcal W\) is independent of a
protected control, Lemma 5.1 still gives

\[
 \mu(E)\ge
 \Pr\{\mathcal D(kx)\ne\mathcal D(x)\}
 \ge\eta(\mathcal D,\mathcal Q).                    \tag{6.3}
\]

Local atomwise recoding inside \(E\) is useful only when the desired code
already agrees outside \(E\), or when the relevant dependence is already
small.  Producing that localization for the consecutive orbit block is the
missing dynamical step.

If the supports are not invariant and nested in a way which also controls
the inverse, pointwise convergence of selected coordinate functions is not
enough: the limiting graph can cease to be the graph of an invertible map.

### 6.2 Stabilizing coordinate heads

One may instead demand that stage \(s\) fix increasingly fine
quantizations of the first \(m_s\) reference coordinates.  A standard
back-and-forth refinement, with simultaneous inverse control, can again
produce an actual automorphism rather than a graph coupling.  Exact
head-fixing, however, makes the head control immovable.  Sending a target
to a function of genuinely fresh tail coordinates is possible with exact
head-fixing only if the target is independent of the head; approximate
head-fixing has cost (5.2).  On a zero-entropy consecutive schedule, Lemma
5.2 applies once the head retains a long old code.

Thus nested heads solve generation/nonclosure but not the
horizon/dependence inequalities.

### 6.3 Backward from infinity

For a finite terminal horizon \(B\), one can work backward: first choose a
chart adapted to the last finite block, then repair the preceding finitely
many blocks.  Every such construction may depend on \(B\).  Taking
\(B\to\infty\) by compactness returns to the failure in Section 5 of R-635:
graph and generation are not weakly closed.  Requiring the finite-horizon
charts to be Cauchy restores a chart, but then their successive corrections
must satisfy exactly the protected-control or relative-repair estimates
audited here.

An infinite backward recursion has no last block from which to start.  Its
existence is an infinite branch through the exact legal tree (3.4), (3.9),
which finite look-ahead does not provide.  Conditions (3.8)--(3.9) describe
only its threshold-certified subtree.

### 6.4 Why repeated joint recoding is too strong

A tempting repair is to recode the entire accumulated interval
\([N_0,b_s]\) robustly at every stage.  In a zero-entropy system this
interval join increases to the full algebra.  If \(\mathcal Q_s\uparrow
\mathcal B\), then

\[
 H(\mathcal Q_s\mid\mathcal A)
\quad\text{is nondecreasing in }s.                  \tag{6.4}
\]

Consequently a bound
\(H(\mathcal Q_s\mid\mathcal A)\to0\) forces every term to be zero and
then \(\mathcal A=\mathcal B\).  Re-exactifying every old time with final
errors tending to zero has the same consequence.  A proper deletion algebra
can recover remote individual symbols only with correlated, nonsummable
residual uncertainty in their growing joint name.

The finite Gaussian low-influence theorem of R-635 therefore cannot simply
be applied to larger and larger accumulated joins with a vanishing joint
error.  A viable repair must control old partitions componentwise at their
previously assigned, nonzero error floors while adding the new block.

### 6.5 The genuinely missing relative repair lemma

The strongest useful local statement would have the following form.  Fix
a chart \(g\), an identity neighborhood \(V\), finitely many old targets
\(\mathcal R_1,\ldots,\mathcal R_m\), assigned tolerances
\(\varepsilon_{q,i}\) with positive margins, a prescribed consecutive new
target \(\mathcal Q\), and a larger finite coordinate set \(I\).  Find
\(k\in V\) such that

\[
 \begin{aligned}
 H(kg\mathcal R_q\mid\mathcal C_i)
   &<\varepsilon_{q,i} &&(q\le m, i\text{ previously assigned}),\\
 H(kg\mathcal Q\mid\mathcal C_i)
   &<\varepsilon_{\mathrm{new}} &&(i\in I).          \tag{6.5}
 \end{aligned}
\]

In addition, the allowed margins and interval endpoints must satisfy the
no-gap length ledger (2.15).  Iterating (6.5) in nested complete-metric
balls would be a genuine Banach--Mazur/back-and-forth proof.

Lemma 4.1A does not prove (6.5).  If it is applied to the joint partition
of all old and new targets, its small-neighborhood cost is their dependence
on the protected control; if it is applied only to the new target, it may
destroy the old deletion estimates.  The finite robust-code theorem gives
a chart somewhere in \(G\), not one in the prescribed neighborhood \(V\).
Twofold mixing controls the new finite block against one fixed external
control only after its start may be delayed; it does not give the relative
fixed-start rearrangement (6.5).

A version of (6.5) strong enough to iterate over consecutive intervals
would yield Theorem 2.1, hence the one-chart property, hence all finite-order
mixing by Theorem 1.2 of R-635.  It is therefore theorem-strength, not a
routine strengthening of finite-window density.

---

## 7. Row-dependent Markov kernels do not retain one chart

For a chart \(g\), its deletion kernel is the fixed conditional expectation

\[
 E_i^g=g^{-1}E_{\mathcal C_i}g.                      \tag{7.1}
\]

Choosing a different chart \(g_n\) for each time produces a row-dependent
family \(E_i^{g_n}\).  Finite recoding makes such a choice easy, but it does
not give

\[
 U^{-n}E_i^gU^n\longrightarrow I                    \tag{7.2}
\]

for one fixed \(E_i^g\).  The shared-source closing proof needs the same
countable family at all rows, together with its fixed trivial common core.
Kernels selected separately at different times do not have that common
source geometry.

Weak operator limits do not repair the issue.  A weak limit of conjugated
conditional expectations can be a non-idempotent Markov operator, and a
weak limit of chart graphs can be a nondeterministic coupling.  Independent
output coordinates may survive while measurability from, generation of,
and invertibility over the source disappear.  This is exactly the shifted
Bernoulli graph example in Proposition 5.1 of R-635.

A row-dependent kernel argument could be useful only if it supplies an
additional compatibility theorem which reconstructs one fixed family with
strong convergence and trivial common fixed algebra.  That reconstruction
is another formulation of the chart fusion problem, not a bypass of it.

---

## 8. Stress tests and final classification

### 8.1 Arbitrarily slow mixing rank one

Mixing rank-one transformations are zero entropy, admit finite generators,
and may exhibit arbitrarily delayed visible tower scales.  They are mixing
of all orders, so they do not refute the desired chart.  They do refute any
unannounced quantitative reading of twofold mixing: after a finite window
or control is enlarged, its new threshold can lie beyond every scale chosen
earlier in a proposed universal schedule.  A successful fusion proof must
handle this rate-free compatibility, not merely use a very fast unnamed
subsequence.

### 8.2 Zero-entropy future half-lines

Every remote future half-line of a finite zero-entropy generator is the
whole algebra.  This has three simultaneous consequences:

1. deletion errors for a proper complement cannot be summable;
2. an accumulated joint name cannot have vanishing conditional entropy;
3. a long consecutive past predicts the next symbol, obstructing monotone
   fresh-coordinate block freezing.

These are compatible with pointwise deletion errors tending to zero at a
nonsummable rate.  They specify the geometry any positive fusion must
retain.

### 8.3 Exact frontier

The following implications are proved:

\[
 \begin{array}{c}
 \text{self-fitting protected/relative fusion certificate}\\
 \Downarrow\\
 \text{Cauchy invertible generating product chart with (SC)}\\
 \Downarrow\\
 \text{mixing of every finite order.}
 \end{array}                                         \tag{8.1}
\]

Qualitative twofold mixing proves the finite eventual-threshold statement
(3.7), but that statement alone does not prove the first line of (8.1).
The failure of conservative threshold certification is displayed by
(3.12) and Proposition 4.1; neither rules out isolated pre-threshold legal
moves.  Independently, the actual monotone protected-code construction is
obstructed by Lemmas 5.1--5.2.

Nested supports and coordinate stabilization preserve a chart only under
conditions which leave those inequalities untouched.  Backward finite
horizons lose the graph in the limit unless made Cauchy, which again returns
to the same estimates.  Row-dependent Markov kernels do not produce one
fixed deletion family.  Thus the R-635 eventual-tail gap remains open.
