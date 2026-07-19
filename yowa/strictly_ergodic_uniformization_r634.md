# R-634 — Strictly ergodic uniformization, sparse names, and the return-word wall

**Status:** completed/registered route audit; independently accepted after
the measurable-event correction in the bounded-delay recurrence lemma.  The
strict-model transfer and all lemmas labelled below are unconditional.  The
route does **not** prove that mixing implies mixing of all orders.  Its first
missing assertion is isolated in Sections 8 and 12 and is theorem-strength.

## 0. Verdict

Assume, for contradiction, that an invertible probability automorphism is
mixing but first fails mixing at a finite order \(r\geq 3\).  The usual
relative-Pinsker theorem legitimately moves one fixed bad separated row to a
nontrivial mixing zero-entropy factor.  On that factor, ordinary
Jewett--Krieger and one fixed clopen approximation give much more topological
regularity than is sometimes recorded:

* there is a finite-alphabet **minimal uniquely ergodic** subshift;
* its unique measure is measure-theoretically mixing and has entropy zero;
* consequently the subshift is topologically mixing and has topological
  entropy zero;
* fixed one-site cylinder readers retain a fixed nonzero correlation on the
  same arbitrary signed, pairwise-separated tuples.

The approximation, rather than Jewett--Krieger by itself, is what makes the
readers continuous.  No claim that a preassigned measurable name becomes
clopen is needed.

This uniformization does not close the problem.  Unique ergodicity gives
uniform Birkhoff convergence separately for each moving shape cylinder, with
a threshold depending on that cylinder.  From a positive-mass \(r\)-site
gapped cylinder one can uniformly find linearly many support-disjoint
translates.  Zero entropy gives an envelope word of subexponentially small
inverse measure and hence one subexponential return time.  Minimality gives a
finite return-word alphabet for each fixed word.  None of these statements
gives alternative fillings of the disjoint shapes, freely composable return
words, a uniform return threshold, or a fixed proper-coalition reader.

There are sharp reasons this is the endpoint.

1. A proper moving coalition reader is weakly null while its \(L^1\) and
   \(L^2\) norms stay bounded away from zero.  It therefore has no norm-
   precompact subsequence.  This is forced by the already-known lower-order
   mixing, independently of the chosen topological model.
2. A synchronizing marker with two freely composable return loops would give
   exponentially many words and positive topological entropy.  Pairwise
   topological mixing bridges do not compose in an arbitrary subshift.
3. Minimal zero-entropy subshifts can be completely unrestricted on an
   arbitrary prescribed zero-Banach-density set.  Pavlov's older construction
   additionally has total minimality, total unique ergodicity, and topological
   mixing; the later paper explicitly records that the older construction can
   be made zero entropy.  Neither source says that its unique invariant measure
   is measure-theoretically mixing.  This is an exact topological stress, not a
   counterexample under the full measure hypothesis.
4. Mixing rank-one symbolic systems can have word complexity below any of a
   large class of prescribed superlinear bounds, and the sharp general
   complexity threshold for carrying a strongly mixing measure is only
   superlinearity.  Thus there is no usable universal complexity rate between
   Morse--Hedlund and entropy.
5. A Sidon/superlacunary shape has at most one collision with any nontrivial
   translate.  Return synchronization then thickens each of the \(r\) roles
   but cannot reduce their number.

The strongest rate-free concatenation result proved here is a finite
common-translate squaring lemma: a bad \(r\)-fold row yields another bad
\(r\)-fold row whose fixed role readers are two-site blocks at one fixed delay.
It preserves arity exactly.  Iterating it merely creates larger fixed local
blocks; taking infinitely many iterations makes the readers move again.

The missing closing mechanism is therefore a **defect-preserving compact
capture of one proper moving coalition**, or an equally strong shape-uniform
specification/mixing theorem that produces such a capture.  Section 8 proves
that this would immediately contradict least-order minimality.  Neither
strict ergodicity, topological mixing, zero entropy, return words, markers, nor
ordinary measure mixing supplies it.

All limits below are ordinary subsequential limits.  No Cesaro replacement of
the original bad row is made.  All sigma-algebras are completed.

---

## 1. Exact least-order and Pinsker input

Let \((X,\mathcal B,\mu,T)\) be an invertible standard probability system.
Suppose \(T\) is twofold mixing and that \(r\geq3\) is the least failed finite
mixing order.  The set formulation, centering expansion, and a fixed phase
subsequence give bounded centered readers

\[
 f_0,\ldots,f_{r-1}\in L^\infty(\mu),\qquad
 \int f_i\,d\mu=0,
\]

integer rows \(n_i(m)\), and \(\rho\ne0\) such that

\[
 \operatorname{sep}(n(m))
 :=\min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty,
 \qquad
 \int_X\prod_{i<r} f_i\circ T^{n_i(m)}\,d\mu
 \longrightarrow\rho.                                      \tag{1.1}
\]

For complex readers, multiply one reader by a fixed phase after passing to a
subsequence, so that the retained limit can be treated as positive real when
needed.

There are finitely many temporal order types.  Passing to one further
ordinary subsequence, carrying the reader labels with the ordering
permutation, and subtracting the least time gives

\[
 0=t_0(m)<t_1(m)<\cdots<t_{r-1}(m),\qquad
 t_{j+1}(m)-t_j(m)\longrightarrow\infty.               \tag{1.2}
\]

Thus every argument below covers rows originally containing arbitrary
negative times.  A common translation and a fixed permutation do not change
the graph law or correlation.

Let \(\Pi(T)\) be the completed Pinsker factor.  The exact imported input is
the fixed-arity relative-\(K\) identity: for every bounded fixed family
\(g_1,\ldots,g_s\) and every pairwise-separated signed row,

\[
 \left\|
 E\!\left(\prod_{j=1}^s g_j\circ T^{a_j(m)}\mid\Pi(T)\right)
 -\prod_{j=1}^s E(g_j\mid\Pi(T))\circ T^{a_j(m)}
 \right\|_2\longrightarrow0.                           \tag{1.3}
\]

Equivalently, every separated graph-cluster joining is the relatively
independent lift of its image on the Pinsker factor.  Applied to (1.1), this
shows that the functions

\[
 h_i=E(f_i\mid\Pi(T))                                   \tag{1.4}
\]

retain the same limit \(\rho\) on the same rows.  If their Pinsker image were
product, the relatively independent lift would be \(\mu^r\), contrary to
(1.1).  Hence the resulting Pinsker factor \((Y,\nu,R)\) is nontrivial.  It is
mixing, zero entropy, and mixing through every order less than \(r\), because
all of these properties pass to factors.

Nothing later uses an unjustified statement that a bad factor is itself a
generator, that a measurable partition is already clopen, or that relative
\(K\) has a uniform rate.

---

## 2. Exact Jewett--Krieger hypotheses and the clopen transfer

### 2.1 Which modeling theorem is used

The ordinary Jewett--Krieger theorem in the form used here is:

> If \((Y,\mathcal C,\nu,R)\) is an ergodic invertible transformation of a
> standard probability space, then it has a compact metric minimal uniquely
> ergodic topological model.  If the system is aperiodic and nonatomic, the
> model may be taken to be a Cantor homeomorphism.

The nontrivial mixing factor from Section 1 is nonatomic and aperiodic.  An
ergodic invertible atomic probability system is a finite cycle, and a mixing
finite cycle is the one-point system, which cannot carry (1.1).

The relative Jewett--Krieger theorem is not needed.  Its relevant standard
form starts with an ergodic factor diagram

\[
 (X,\mu,T)\longrightarrow(Y,\nu,R)
\]

of invertible standard systems and a specified strictly ergodic topological
model of the ergodic base.  It produces a strictly ergodic topological model
of the extension and a continuous factor map realizing the diagram modulo
measure isomorphism.  Ergodicity of the extension is necessary for a strictly
ergodic model.  This theorem does **not**, without a separate partitioned
refinement, say that an arbitrary preassigned measurable partition upstairs
is clopen, nor does it provide a uniform relative mixing rate.  Modeling only
the localized factor avoids both issues.

### 2.2 Uniformization theorem with constants

#### Theorem 2.1 (strict symbolic uniformization of a fixed bad row)

Suppose \((Y,\nu,R)\) is nontrivial, mixing, and zero entropy, the bounded
centered \(h_i\) satisfy

\[
 \|h_i\|_\infty\leq M,\qquad M\geq1,\qquad
 \int\prod_{i<r}h_i\circ R^{n_i(m)}\,d\nu\longrightarrow\rho\ne0. \tag{2.1}
\]

Then there are a finite alphabet \(\mathcal A\), a subshift
\((Z,\sigma)\subset\mathcal A^{\mathbb Z}\), its unique invariant measure
\(\kappa\), and centered one-site functions
\(\phi_i(z)=\Phi_i(z_0)\) such that:

1. \((Z,\sigma)\) is minimal and uniquely ergodic;
2. \((Z,\kappa,\sigma)\) is measure mixing, zero entropy, and mixing through
   every order through which \(R\) mixes;
3. \((Z,\sigma)\) is topologically mixing and \(h_{\rm top}(Z)=0\);
4. on the same signed rows, after one further ordinary subsequence if needed,

   \[
   \lim_m\int_Z\prod_{i<r}\phi_i\circ\sigma^{n_i(m)}\,d\kappa
   =:\rho',\qquad |\rho'-\rho|\leq
   2r\epsilon(2M)^{r-1},                               \tag{2.2}
   \]

   where \(\epsilon>0\) is any chosen clopen-approximation error.  In
   particular, taking

   \[
   \epsilon\leq \frac{|\rho|}{8r(2M)^{r-1}}            \tag{2.3}
   \]

   gives \(|\rho'|\geq3|\rho|/4\).

#### Proof

Take a Cantor Jewett--Krieger model \((K,S,\widetilde\nu)\) and a measure
isomorphism with \((Y,R,\nu)\).  Pull the \(h_i\) to fixed measurable readers
\(\widetilde h_i\) on \(K\).  Regularity and zero-dimensionality give locally
constant real or complex functions \(a_i\), taking finitely many values on
clopen sets, with

\[
 \|a_i-\widetilde h_i\|_1<\epsilon,\qquad
 \|a_i\|_\infty\leq M.                                \tag{2.4}
\]

Truncation to the closed disk of radius \(M\) preserves the second bound and
does not increase the pointwise approximation error.  Put

\[
 \widetilde\phi_i=a_i-\int a_i\,d\widetilde\nu.
\]

Since \(\widetilde h_i\) is centered,

\[
 \|\widetilde\phi_i-\widetilde h_i\|_1<2\epsilon,
 \qquad \|\widetilde\phi_i\|_\infty\leq2M.             \tag{2.5}
\]

For every integer row, with no sign restriction, invariance and telescoping
give

\[
 \left|
 \int\prod_i\widetilde\phi_i\circ S^{n_i}\,d\widetilde\nu
 -\int\prod_i\widetilde h_i\circ S^{n_i}\,d\widetilde\nu
 \right|
 \leq
 \sum_i\|\widetilde\phi_i-\widetilde h_i\|_1(2M)^{r-1}
 <2r\epsilon(2M)^{r-1}.                               \tag{2.6}
\]

This is the essential signed-time-uniform estimate: the approximation is
chosen once, before \(m\to\infty\).

Let \(\mathcal Q\) be one finite clopen partition refining all level sets of
the \(a_i\), and let

\[
 \pi_{\mathcal Q}(x)_j=\mathcal Q(S^jx),\qquad
 Z=\pi_{\mathcal Q}(K).                               \tag{2.7}
\]

This is a continuous symbolic factor.  Each \(\widetilde\phi_i\) becomes a
one-site function \(\phi_i\) on \(Z\).  A continuous factor of a minimal
system is minimal.  Every invariant probability on a continuous compact
factor has an invariant lift, so uniqueness upstairs implies uniqueness
downstairs.  Measure mixing, zero entropy, and every known lower mixing order
pass to the measure factor.  Formula (2.6) keeps the new correlations in a
fixed compact disk separated from zero when (2.3) holds.  Pass to one further
ordinary subsequence on which they converge.  This proves (2.2) without
altering separation or any signed-time quantifier.

The unique invariant measure has full support: its support is a nonempty
closed invariant subset of the minimal system.  Hence, for nonempty open
\(U,V\subset Z\), measure mixing gives

\[
 \kappa(U\cap\sigma^{-n}V)\longrightarrow\kappa(U)\kappa(V)>0,
\]

so \(U\cap\sigma^{-n}V\ne\varnothing\) for every sufficiently large \(n\).
Thus \(Z\) is topologically mixing.  Finally the variational principle and
unique ergodicity give

\[
 h_{\rm top}(Z)=\sup_{\eta\in\mathcal M_\sigma(Z)}h_\eta(\sigma)
 =h_\kappa(\sigma)=0.                                  \tag{2.8}
\]

This proves the theorem. \(\square\)

### 2.3 What transfers back

Any fixed cylinder correlation proved in \((Z,\kappa,\sigma)\) pulls back
through (2.7) and the measure isomorphism to a fixed bounded measurable
correlation in the Pinsker factor and then in the original system.  Thus a
genuine fixed lower-order correlation in the model would be decisive.

Pointwise language assertions, return words, marker positions, and word-
complexity bounds do not by themselves pull back to measure correlations.
They are properties of the chosen model.  A measurable isomorphism is only
defined modulo null sets and need not be a topological conjugacy.

---

## 3. Four notions that must not be interchanged

For the model just constructed:

* **unique ergodicity** means there is one invariant Borel probability and
  implies uniform consecutive Birkhoff convergence for each fixed continuous
  function;
* **minimality** means every orbit is dense and implies syndetic occurrence of
  each fixed nonempty cylinder;
* **measure mixing** is the \(\kappa\)-limit of correlations of fixed
  measurable sets or functions;
* **topological mixing** means every pair of nonempty open sets meets at every
  sufficiently large time.

Unique ergodicity alone implies neither form of mixing.  Topological mixing
does not imply that any specified invariant measure is measure mixing, or even
ergodic.  In a strictly ergodic system whose unique measure is measure mixing,
full support gives topological mixing, as in the proof above.  The converse is
false.

The statements are also model-dependent in different ways.  Measure mixing
and measure entropy survive measure isomorphism.  Topological mixing, return
words, and the numerical language function do not.  In the present model,
topological mixing and zero topological entropy follow because the model is
strictly ergodic and its unique measure has the corresponding measure
properties; quantitative bridge and complexity functions remain noncanonical.

---

## 4. A positive gapped cylinder and uniform occurrence

Write \(q=|\mathcal A|\), let \(p\) be the one-coordinate law under \(\kappa\),
and put

\[
 P_m(a_0,\ldots,a_{r-1})
 =\kappa\{z:z_{n_i(m)}=a_i\ \forall i\},\qquad
 Q=p^{\otimes r}.                                      \tag{4.1}
\]

Let \(B=\prod_i\|\phi_i\|_\infty>0\), and suppose for all large \(m\)

\[
 \left|\int\prod_i\phi_i\circ\sigma^{n_i(m)}\,d\kappa\right|
 \geq\delta>0.                                        \tag{4.2}
\]

Since the \(\phi_i\) are centered,

\[
 \delta
 \leq B\sum_{a\in\mathcal A^r}|P_m(a)-Q(a)|,
 \qquad
 \|P_m-Q\|_{\rm TV}\geq\frac{\delta}{2B}.            \tag{4.3}
\]

The sum of positive discrepancies equals total variation.  Hence some
\(a(m)\in\mathcal A^r\) obeys

\[
 P_m(a(m))-Q(a(m))
 \geq \eta:=\frac{\delta}{2Bq^r}.                      \tag{4.4}
\]

Pass to a subsequence on which \(a(m)=a^*\) is fixed, and define the moving
gapped cylinder

\[
 E_m=\{z:z_{n_i(m)}=a_i^*\ \forall i<r\}.              \tag{4.5}
\]

Then \(\kappa(E_m)\geq\eta\).

#### Lemma 4.1 (uniform occurrence, row by row)

For every \(m\) there is \(L_m<\infty\) such that, for all \(L\geq L_m\)
and every \(z\in Z\),

\[
 \#\{0\leq t<L:\sigma^tz\in E_m\}\geq\frac{\eta L}{2}. \tag{4.6}
\]

This is exactly uniform Birkhoff convergence for the one fixed continuous
function \(1_{E_m}\).  The threshold \(L_m\) depends on \(m\).

#### Lemma 4.2 (greedy disjoint translates)

Let \(H_m=\{n_0(m),\ldots,n_{r-1}(m)\}\).  Among the occurrences in (4.6)
one can select at least

\[
 \frac{\eta L}{2|H_m-H_m|}\geq\frac{\eta L}{2r^2}       \tag{4.7}
\]

whose translated coordinate supports \(H_m+t\) are pairwise disjoint.

#### Proof

Join two occurrence times \(s,t\) when their supports overlap.  For fixed
\(s\), an overlapping \(t\) must satisfy \(t-s\in H_m-H_m\).  Thus the graph
has maximum degree at most \(|H_m-H_m|-1\), and greedy independent-set
selection retains at least the number of vertices divided by
\(|H_m-H_m|\). \(\square\)

This is a real rate-free gain: the constant in (4.7) is independent of the
diameter of the moving shape.  It is not an entropy gain.  All selected copies
carry the **same prescribed pattern**.  No alternative filling, independence
of different copies, or free concatenation has been produced.

There is also a bounded-delay recurrence statement, but it preserves all
\(r\) role anchors.  For any measurable event \(E\) of measure \(p\geq\eta\)
in this invariant probability system,
put \(K=\lceil2/\eta\rceil\) and
\(Z_K=\sum_{t=0}^{K-1}1_E\circ\sigma^t\).  Cauchy--Schwarz gives

\[
 K^2p^2\leq E Z_K^2
 =Kp+2\sum_{q=1}^{K-1}(K-q)\kappa(E\cap\sigma^{-q}E).
                                                               \tag{4.7a}
\]

Consequently some \(1\leq q<K\) satisfies

\[
 \kappa(E\cap\sigma^{-q}E)
 \geq\frac{p(Kp-1)}{K-1}>\frac{\eta^2}{2}.             \tag{4.7b}
\]

Apply this to every \(E_m\) and pass to a subsequence on which the finitely
valued \(q\) is fixed.  Once \(\operatorname{sep}(n(m))>q\),

\[
 1_{E_m\cap\sigma^{-q}E_m}
 =\prod_{i<r}
   \left(1_{\{z_0=a_i^*,\,z_q=a_i^*\}}\circ
         \sigma^{n_i(m)}\right).                       \tag{4.7c}
\]

Thus bounded return synchronization only replaces each one-site role reader
by a fixed two-site role reader.  Formula (4.7b) is a lower bound on the raw
moment, not on its difference from the product of the reader means, so it
does not even by itself preserve the original defect.  Proposition 7.1 gives
the defect-preserving version, still at arity \(r\).

There is also a constant local information deficit.  Since the one-coordinate
marginals of \(P_m\) are all \(p\), Pinsker's inequality gives

\[
 rH(p)-H(P_m)=D(P_m\|p^{\otimes r})
 \geq2\|P_m-Q\|_{\rm TV}^2
 \geq\frac{\delta^2}{2B^2}.                            \tag{4.8}
\]

For \(M\) support-disjoint translates \(e_1,\ldots,e_M\), subadditivity only
gives the upper bound

\[
 H(X_{\cup_j e_j})\leq\sum_{j=1}^M H(X_{e_j})
 \leq M\left(rH(p)-\frac{\delta^2}{2B^2}\right).       \tag{4.9}
\]

Zero entropy is fully compatible with a much smaller left side.  A lower
bound linear in \(M\) would require independence or branching across the
copies, which is precisely absent.

---

## 5. What zero word complexity and Kac recurrence actually give

Normalize the shape into \([0,D_m]\), where

\[
 D_m=\max_i n_i(m)-\min_i n_i(m)\longrightarrow\infty.
\]

Let \(p_Z(N)\) be the number of length-\(N\) words in the language.  Since
\(h_{\rm top}(Z)=0\),

\[
 \log p_Z(N)=o(N).                                     \tag{5.1}
\]

The gapped event \(E_m\) is a disjoint union of at most
\(p_Z(D_m+1)\) envelope cylinders.  Consequently there is an allowed word
\(w_m\) of length \(D_m+1\), consistent with the selected gapped pattern,
such that

\[
 \kappa([w_m])\geq\frac{\eta}{p_Z(D_m+1)},\qquad
 -\log\kappa([w_m])=o(D_m).                            \tag{5.2}
\]

Kac's formula for the first return \(\tau_{[w_m]}\) says

\[
 \int_{[w_m]}\tau_{[w_m]}\,d\kappa=1,\qquad
 E(\tau_{[w_m]}\mid[w_m])=\frac1{\kappa([w_m])}.       \tag{5.3}
\]

Thus at least one positive-measure return class has length

\[
 q_m\leq\frac1{\kappa([w_m])}
 \leq\frac{p_Z(D_m+1)}{\eta}=exp(o(D_m)).             \tag{5.4}
\]

This is the strongest general complexity-to-return estimate available from
the displayed data.  It does **not** say \(q_m=O(D_m)\), \(q_m<D_m\), or that
the maximal return gap is subexponential.  A quantity \(\exp(o(D_m))\) can be
much larger than \(D_m\).  Kac controls the mean return under the cylinder,
not the largest return word.

Minimality says that each fixed word \(w\) is uniformly recurrent.  Hence it
has finitely many first-return words and a finite maximal return gap
\(R(w)\).  Applied to \(w_m\), this gives a number \(R(w_m)\), with no bound
uniform in \(m\).  Unique ergodicity recovers the same fact by uniform
frequency, again with a word-dependent threshold.

Topological mixing gives, for each fixed \(w\), a number \(M(w)\) such that

\[
 [w]\cap\sigma^{-q}[w]\ne\varnothing
 \quad\text{for every }q\geq M(w).                    \tag{5.5}
\]

Measure mixing strengthens nonemptiness to
\(\kappa([w]\cap\sigma^{-q}[w])\to\kappa([w])^2\), but its threshold still
depends on \(w\).  Here both \(w_m\) and its length move.

### 5.1 The precompact-family boundary

If \(\mathcal K\subset C(Z)\) is sup-norm precompact, unique ergodicity does
give

\[
 \sup_{F\in\mathcal K}\left\|
 \frac1N\sum_{t=0}^{N-1}F\circ\sigma^t-\int F\,d\kappa
 \right\|_\infty\longrightarrow0.                    \tag{5.6}
\]

Indeed, use a finite sup-norm net and the contraction of Birkhoff averages.
The moving family

\[
 F_m(z)=\prod_i\phi_i(z_{n_i(m)})                      \tag{5.7}
\]

is not placed in a precompact subset by zero entropy or unique ergodicity.
Equation (5.6) therefore identifies, rather than removes, the needed compact
input.

---

## 6. Return words, markers, and why pairwise bridges do not compose

Let \(w\) be a word in a minimal subshift.  A first-return block from one
occurrence of \(w\) to the next contains no internal occurrence of \(w\).
Minimality makes the return-block alphabet finite.  The orbit determines a
derived sequence over this finite alphabet.  It does not determine the full
shift on that alphabet.

Topological mixing has one useful arithmetic consequence: the greatest common
divisor of all return lengths to \([w]\) is one.  Otherwise every two
occurrences of \(w\) would be separated by a multiple of a fixed \(d>1\),
contradicting (5.5).  GCD one is not free concatenation.

#### Lemma 6.1 (free return concatenation forces entropy)

Suppose a word \(w\) has two distinct return blocks \(u_0,u_1\), each of
length at most \(L\), with unique parsing at occurrences of \(w\).  If every
finite concatenation

\[
 u_{\epsilon_1}u_{\epsilon_2}\cdots u_{\epsilon_k}w,
 \qquad \epsilon_j\in\{0,1\},                          \tag{6.1}
\]

is allowed, then

\[
 h_{\rm top}(Z)\geq\frac{\log2}{L}>0.                 \tag{6.2}
\]

#### Proof

Unique return parsing makes the \(2^k\) concatenations distinct and
prefix-free: if one ended earlier inside another, its terminal occurrence of
\(w\) would give an extra return boundary in the longer word.  Extend every
one inside a bi-infinite point to the common length \(kL+|w|\).  Prefix
freeness keeps the extensions distinct, and therefore

\[
 p_Z(kL+|w|)\geq2^k.                                   \tag{6.3}
\]

Word complexity is nondecreasing, so the same exponential lower bound,
with \(k=\lfloor (N-|w|)/L\rfloor\), holds at all sufficiently large
lengths \(N\).  Dividing by \(N\) proves (6.2). \(\square\)

The equal-length version is the familiar bound \(p(kL)\geq2^k\).  More
generally, an intrinsically synchronizing marker with two loops gives the
same conclusion.

Topological mixing only supplies, for each ordered pair of words \(a,b\) and
each sufficiently large gap, at least one allowed word \(a v b\).  From

\[
 a v b\in\mathcal L(Z),\qquad b v' c\in\mathcal L(Z)   \tag{6.4}
\]

it does not follow that \(a v b v'c\in\mathcal L(Z)\).  That implication is
exactly a synchronization/specification hypothesis.  Lemma 6.1 shows why it
cannot hold with two choices in a nontrivial zero-entropy mixing subshift.

The topological marker lemma has the same quantifier boundary.  For every
height \(L\), an aperiodic zero-dimensional system admits a clopen marker
\(M_L\) whose first \(L\) translates are disjoint and whose finitely many
translates cover the space.  Both the marker and the cover radius depend on
\(L\).  Choosing \(M_L\) after seeing the moving shape makes the marker reader
move.  Repainting the resulting towers would construct a new system; it is
not a legal inference about the fixed invariant measure.

---

## 7. What concatenating finitely many common translates can prove

Uniform Birkhoff averaging is not needed for the following exact finite
version.  It records the full rate-free gain from common-translate
synchronization.

#### Proposition 7.1 (fixed-delay thickening, with no arity drop)

Let the centered \(\phi_i\) satisfy \(\|\phi_i\|_\infty\leq M_i\), put
\(B=\prod_iM_i\), and suppose

\[
 F_m=\prod_i\phi_i\circ\sigma^{n_i(m)},\qquad
 |\!\int F_m\,d\kappa|\geq\delta>0                    \tag{7.1}
\]

for all large \(m\).  Then there are one fixed \(d>0\), fixed centered
two-site readers

\[
 \psi_i^0=
 \overline{\phi_i}\,(\phi_i\circ\sigma^d)
 -\int\overline{\phi_i}\,(\phi_i\circ\sigma^d)\,d\kappa, \tag{7.2}
\]

and a subsequence such that

\[
 \liminf_m\operatorname{Re}
 \int\prod_i\psi_i^0\circ\sigma^{n_i(m)}\,d\kappa
 \geq\frac{\delta^2}{4}.                              \tag{7.3}
\]

The constants can be slightly improved; their role is only to keep every
quantifier fixed.

#### Proof

Choose an integer

\[
 K\geq \frac{2B^2}{\delta^2}+1.                       \tag{7.4}
\]

Choose \(\varepsilon>0\) with \(\varepsilon^r\leq\delta^2/4\).  By ordinary
twofold mixing, choose one \(Q\) so large that, simultaneously for every
\(i\) and \(1\leq q<K\),

\[
 \left|\int\overline{\phi_i}\,phi_i\circ\sigma^{qQ}
 \,d\kappa\right|\leq\varepsilon.                    \tag{7.5}
\]

Set

\[
 A_m=\frac1K\sum_{t=0}^{K-1}F_m\circ\sigma^{tQ}.
\]

Its integral equals that of \(F_m\), so \(\|A_m\|_2^2\geq\delta^2\).  On
expanding the square,

\[
 K^2\|A_m\|_2^2
 =K\|F_m\|_2^2
 +2\sum_{q=1}^{K-1}(K-q)
   \operatorname{Re}\langle F_m,F_m\circ\sigma^{qQ}\rangle. \tag{7.6}
\]

Since \(\|F_m\|_2^2\leq B^2\), (7.4) implies that some
\(q=q(m)\in\{1,\ldots,K-1\}\) has

\[
 \operatorname{Re}\langle F_m,F_m\circ\sigma^{qQ}\rangle
 \geq\delta^2/2.                                      \tag{7.7}
\]

Indeed, if \(S_m\) denotes the weighted off-diagonal sum in (7.6), then

\[
 S_m\geq\frac{K^2\delta^2-KB^2}{2}
       \geq\frac{K^2\delta^2}{4},\qquad
 \sum_{q=1}^{K-1}(K-q)=\frac{K(K-1)}2<\frac{K^2}{2}.   \tag{7.7a}
\]

The largest real off-diagonal term is at least the quotient of these two
quantities, proving (7.7).

Pass to a subsequence with \(q(m)=q_*\), and put \(d=q_*Q\).  Once the
original row separation exceeds \(d\),

\[
 \langle F_m,F_m\circ\sigma^d\rangle
 =\int\prod_i
 \left(\overline{\phi_i}\,\phi_i\circ\sigma^d\right)
 \circ\sigma^{n_i(m)}\,d\kappa.                       \tag{7.8}
\]

Expand each reader in (7.8) into its mean and centered part.  Every nonempty
proper centered term tends to zero by a mixing order less than \(r\).  The
product of the means has modulus at most \(\varepsilon^r\) by (7.5).
Equations (7.7)--(7.8) therefore give (7.3). \(\square\)

Proposition 7.1 is a genuine synchronization lemma.  It changes each role
from a one-site reader to a fixed two-site reader, but still has exactly
\(r\) separated role anchors.  Iteration makes \(2^s\)-site readers after
\(s\) fixed steps.  Letting \(s\to\infty\) makes the reader family move and
cannot be inserted into lower-order mixing.

---

## 8. The exact compact-capture closing criterion

For a proper coalition \(J\subsetneq[r]\) with \(2\leq|J|\), fix an anchor
\(j_0\in J\) and define

\[
 G_{J,m}
 =\prod_{j\in J}\phi_j\circ
   \sigma^{n_j(m)-n_{j_0}(m)}.                         \tag{8.1}
\]

Then

\[
 \int F_m\,d\kappa
 =\int (G_{J,m}\circ\sigma^{n_{j_0}(m)})
       \prod_{i\notin J}\phi_i\circ\sigma^{n_i(m)}\,d\kappa. \tag{8.2}
\]

#### Theorem 8.1 (one compact proper block closes the least-order argument)

If \((G_{J,m})\) has an \(L^1\)-norm-convergent subsequence, then the
right-hand side of (8.2) tends to zero.  Hence a bad least-order row admits no
such compact coalition.

#### Proof

Suppose \(G_{J,m}\to G\) in \(L^1\), after a subsequence.  Uniform boundedness
and telescoping replace \(G_{J,m}\) by \(G\) in (8.2) at \(o(1)\) cost.  The
block mean satisfies

\[
 \int G\,d\kappa
 =\lim_m\int G_{J,m}\,d\kappa=0,                       \tag{8.3}
\]

because \(|J|<r\), the internal times are separated, and every \(\phi_j\) is
centered.  The block anchor and all \(r-|J|\) remaining role times are
pairwise separated.  Their number is

\[
 1+r-|J|\leq r-1.
\]

Lower-order mixing applied to the fixed readers \(G\) and \(\phi_i\) makes
(8.2) tend to the product of their means, which is zero. \(\square\)

The raw coalition is not merely unproved compact; lower-order mixing forces
the opposite.

#### Proposition 8.2 (weak escape of every raw proper coalition)

For \(2\leq|J|<r\),

\[
 G_{J,m}\rightharpoonup0\quad\text{against }L^\infty,
\]

while

\[
 \|G_{J,m}\|_1\longrightarrow\prod_{j\in J}\|\phi_j\|_1>0,
 \qquad
 \|G_{J,m}\|_2^2\longrightarrow\prod_{j\in J}\|\phi_j\|_2^2>0. \tag{8.4}
\]

Therefore it has no \(L^1\)- or \(L^2\)-norm-precompact subsequence.

#### Proof

For bounded \(h\), absorb \(h\) into the anchor reader.  Mixing of order
\(|J|<r\) gives

\[
 \int hG_{J,m}\,d\kappa
 \longrightarrow
 \int h\phi_{j_0}\,d\kappa
 \prod_{j\in J\setminus\{j_0\}}\int\phi_j\,d\kappa=0. \tag{8.5}
\]

Apply the same lower mixing order to \(|\phi_j|\) and \(|\phi_j|^2\) to get
(8.4).  Every reader is nonzero because the full defect is nonzero.  A norm-
convergent subsequence would have weak limit zero and hence norm limit zero,
contradicting (8.4). \(\square\)

Thus an effective return-word argument cannot approximate the raw coalition
in norm.  It would need a different family \(H_m\) that is norm-precompact
and need only preserve the pairing with the complementary bad-row product:

\[
 \int (G_{J,m}-H_m)\circ\sigma^{n_{j_0}(m)}
       \prod_{i\notin J}\phi_i\circ\sigma^{n_i(m)}\,d\kappa
 \longrightarrow0.                                   \tag{8.6}
\]

This defect-selective compact capture is the exact missing lemma.

---

## 9. Complexity and sparse-set stresses

### 9.1 Morse--Hedlund and the sharp mixing threshold

Every infinite subshift satisfies the Morse--Hedlund lower bound

\[
 p_Z(N)\geq N+1.                                      \tag{9.1}
\]

There is now a sharper measure-mixing obstruction.  Creutz proves that if a
subshift has

\[
 \liminf_{N\to\infty}\frac{p_Z(N)}N<\infty,            \tag{9.2}
\]

then every ergodic invariant probability is partially rigid.  A nontrivial
strongly mixing probability cannot be partially rigid, so the strict model
of Section 2 must satisfy

\[
 \frac{p_Z(N)}N\longrightarrow\infty.                 \tag{9.3}
\]

This rules out choosing a linearly complex mixing symbolic model, even along
a subsequence.

The same work shows sharpness at the level of subshifts carrying a mixing
measure: for every prescribed superlinear \(f\), there is a subshift carrying
a probability measure mixing of all orders with

\[
 p_Z(N)=o(f(N)).                                       \tag{9.4}
\]

Those examples are not asserted there to be minimal or uniquely ergodic.
Thus (9.4) is a stress against a universal complexity rate, not a claim about
the particular Jewett--Krieger model in Section 2.

Ordinary Jewett--Krieger itself gives no bound of the form (9.4) along
preassigned bad spans while preserving fixed readers as clopen one-site
functions.  If a finite reader partition \(\mathcal P\) is required to be
represented exactly, then the number

\[
 p_{\mathcal P}(N)
 =\#\{\mathcal P\text{-names of length }N\text{ having positive measure}\}
                                                               \tag{9.5}
\]

is already a measure-process lower bound for the model language.  A clopen
approximation may change that process, but no standard modeling theorem lets
one prescribe arbitrary complexity bounds and simultaneously retain the
fixed defect.  Such a tailored theorem would be new input.

### 9.2 Pavlov's exact sparse interpolation stress

Let \(S\subset\mathbb N\) have zero upper Banach density,

\[
 d^*(S)=\lim_{N\to\infty}\sup_{k\geq0}
 \frac{|S\cap[k,k+N)|}{N}=0,                           \tag{9.6a}
\]

and let \(A\) be a finite alphabet.  Pavlov's 2023 preprint/published theorem
states exactly that
there is a **minimal zero-topological-entropy subshift** \(X\subset A^\mathbb Z\)
such that, for every assignment \(u\in A^\mathbb N\), some \(x_u\in X\)
satisfies

\[
 x_u(s_n)=u(n)\quad\text{for every enumerated }s_n\in S. \tag{9.6}
\]

The streamlined theorem does not assert unique ergodicity or topological
mixing.

The older 2008 Corollary 3.1 is stated for the one-sided binary shift and
asserts the same unrestricted-set conclusion for an orbit closure that is
totally minimal, totally uniquely ergodic, and topologically mixing.  Its
statement did not mention entropy.  The 2023 paper explicitly remarks that
the older construction can indeed be made zero entropy, while noting that
verifying this in the older construction is more complicated.  Passing to
the natural two-sided extension preserves the finite-word language, entropy,
minimality, unique ergodicity, and topological mixing, so it gives the
corresponding homeomorphism stress.  This is the exact source for the stronger
topological statement.  Neither paper asserts that the unique invariant
measure of that construction is measure-theoretically mixing.  Topological
mixing cannot be substituted for that missing hypothesis.

For every \(N\), (9.6) implies the elementary lower bound

\[
 p_X(N)\geq |A|^{|S\cap[0,N)|}.                        \tag{9.7}
\]

Zero Banach density makes the logarithm of the right side \(o(N)\), so
(9.7) is compatible with zero entropy.  This precisely quantifies how a
zero-entropy language can carry arbitrary information on a sparse set.

Any separated row has a subsequence whose shapes can be placed in a common
zero-Banach-density set.  First normalize each row.  Then add a row-dependent
common translation \(b_k\), which leaves its correlation and all differences
unchanged.  Thin so that the minimum within-row gap in row \(k\) tends to
infinity, and choose \(b_k\) so that the gap between successive translated
finite clusters also tends to infinity.  The sorted union \(S\) then has
consecutive gaps tending to infinity.  Indeed, for any \(M\), outside a fixed
finite prefix every consecutive gap is at least \(M\).  An interval of length
\(N\) therefore contains at most \(N/M+1\) tail points plus the fixed number
of prefix points.  Taking the supremum over intervals, then \(N\to\infty\),
gives \(d^*(S)\leq1/M\); letting \(M\to\infty\) gives \(d^*(S)=0\).
Pavlov's theorem applies to this superlacunary union and allows independent
prescriptions at all role sites.  It is far stronger than the single positive
pattern forced by (4.4).

This does not construct a bad off-diagonal joining.  It proves that
minimality and zero topological entropy, even with the stronger topological
properties recorded above, impose no deterministic restriction on the
sparse coordinates from which such a contradiction could follow.

### 9.3 A positive-density parity packing with zero entropy

There is also an exact measure-theoretic warning once graph origin is
forgotten.  Let \((W,\lambda,S)\) be any nontrivial mixing zero-entropy system
and choose a fair sign observable \(Z\).  On \(r-1\) independent copies put

\[
 X_{j,n}=Z^{(j)}\circ S^n\quad(j<r),\qquad
 X_{r,n}=\prod_{j<r}X_{j,n}.                           \tag{9.8}
\]

At every \(n\), the \(r\)-tuple is uniform on the parity hyperplane; every
proper one-time marginal is product and the top product is one.  The joint
time process is a factor of a finite product of mixing zero-entropy systems,
so it is mixing and has entropy zero.  Moreover

\[
 H(X_{[r],[0,N)})=(r-1)H(Z_{[0,N)})=o(N).              \tag{9.9}
\]

Thus even exact pure top synergy at every time need not accumulate positive
entropy.  This construction is not an off-diagonal cluster of one
automorphism: the roles are simultaneous factors of different copies.  It
is a sharp stress on every entropy-packing argument that has discarded graph
origin.

### 9.4 Mixing rank-one names

Mixing zero-entropy rank-one systems exist, and their symbolic names can have
arbitrarily long tower blocks and arbitrarily slow effective decorrelation.
The extremely elevated staircase theorem makes the first complexity stress
quantitative: if \(f:\mathbb N\to\mathbb N\) has \(f(N)/N\) nondecreasing and

\[
 \sum_{N\geq1}\frac1{f(N)}<\infty,                     \tag{9.10}
\]

then there is a measure-theoretically mixing extremely elevated staircase
whose symbolic complexity satisfies \(p(N)=o(f(N))\).  Creutz's later
quasi-staircase theorem has the sharper hypotheses and conclusion quoted in
(9.3)--(9.4): every superlinear \(f\) is allowed, and the examples are
rank-one and hence mix of all orders by the cited rank-one multiple-mixing
theorem.  Thus mixing of all orders coexists with word complexity arbitrarily
close to the superlinear threshold.

These rank-one symbolic supports need not be minimal or uniquely ergodic as
topological systems.  Applying Jewett--Krieger produces a strictly ergodic
model but does not preserve their explicit word-complexity estimates.  The
valid conclusion is the quantifier warning: ordinary mixing supplies a
threshold for each fixed pair of tower-name events and no relation between
that threshold and an independently moving shape span.

---

## 10. Toeplitz, spacing, delayed codes, and superlacunary rows

### 10.1 Toeplitz systems

Regular Toeplitz subshifts are a useful exact stress for unique ergodicity,
zero entropy, long markers, and enormous return times.  They are not stresses
under the full mixing hypotheses.  A nonperiodic Toeplitz system has a
nontrivial odometer factor.  Since a factor of a topologically mixing system
is topologically mixing and an odometer is not, such a Toeplitz subshift is
not topologically mixing.  Its unique measure is likewise not strongly
mixing.  Toeplitz examples therefore refute inferences from unique ergodicity
or low complexity alone, not from measure mixing.

### 10.2 Spacing systems

A spacing shift is defined by allowed distances between successive symbols
\(1\).  Such systems can encode very irregular bridge sets and separate
topological transitivity/weak mixing from measure behavior.  Every nontrivial
spacing shift contains the fixed point \(0^\mathbb Z\) as well as a point
containing a \(1\), so it is not minimal.  In sparse cases its natural or even
unique invariant measure may be supported on \(0^\mathbb Z\), hence lacks full
support.  Spacing shifts are therefore exact bridge/marker stresses, but they
cannot be presented as strictly ergodic countermodels.

### 10.3 Delayed topological recodings

For a subshift \(X\) and one fixed delay \(D\), the map

\[
 \iota_D(x)_n=(x_n,x_{n+D})                            \tag{10.1}
\]

is a topological conjugacy of \(X\) with its image: the first coordinate is
the inverse.  It preserves all measure properties, minimality, unique
ergodicity, topological mixing, and entropy, while turning information at
distance \(D\) into one-site information.  Its complexity obeys only the
rough model-dependent comparison

\[
 p_X(N)\leq p_{\iota_D(X)}(N)\leq p_X(N+D).            \tag{10.2}
\]

Thus locality, marker appearance, and finite-scale complexity depend on the
chosen presentation.  Choosing \(D=D_m\) separately for every row changes the
model with \(m\); the resulting one-site readers are not fixed and cannot be
inserted into mixing.  A finite-alphabet continuous coordinate cannot expose
infinitely many unrelated unbounded delays at once without an additional
compression theorem.

### 10.4 A collision-free superlacunary audit

For integers \(L_m\to\infty\), set

\[
 H_m=\{0,L_m,L_m^2,\ldots,L_m^{r-1}\}.                 \tag{10.3}
\]

For \(L_m\geq3\), all nonzero oriented differences in \(H_m-H_m\) are
distinct.  Here is the complete check.  A positive difference is either a
pure power \(L^a\), or

\[
 L^a-L^b=L^b(L^{a-b}-1),\qquad a>b\geq1.              \tag{10.3a}
\]

In the second case its \(L\)-adic valuation is exactly \(b\), since
\(L^{a-b}-1\equiv-1\pmod L\).  Equality of two differences of the second
kind first gives equality of their smaller exponents and then of their larger
exponents.  Equality of a pure power and a difference of the second kind
would, by valuations, reduce to \(1=L^{a-b}-1\), impossible for \(L\geq3\).
Pure powers are plainly distinct.  Hence

\[
 |H_m\cap(H_m+q)|\leq1\quad(q\ne0).                   \tag{10.4}
\]

Two distinct translated bad shapes therefore have at least \(2r-1\) sites.
A return shift outside \(H_m-H_m\) gives disjoint shapes; a return shift in
the difference set gives only one collision.  Neither case creates fewer
than \(r\) role anchors.  Translation, reflection, and adding arbitrary
negative common offsets preserve (10.4), so this stress covers signed rows.

Any return-word or marker proof of the unrestricted theorem must survive
(10.3).  A mechanism depending on many repeated differences or comparable
gaps does not.

---

## 11. Audit of the two proposed strengthenings

### 11.1 Can the model be chosen with decisive complexity on the bad spans?

No such consequence follows from Jewett--Krieger, and the proposed form
faces three exact obstructions.

1. If the original finite reader name is preserved exactly, its positive-
   measure language (9.5) is an unavoidable lower bound.  Ordinary or
   relative Jewett--Krieger supplies no simultaneous prescribed upper bound.
2. A nontrivial symbolic system carrying a strongly mixing measure must have
   superlinear complexity (9.3), so Morse--Hedlund-scale control is
   impossible.  Conversely, (9.4) shows there is no universal superlinear
   rate available for a contradiction.
3. Even complete freedom on all sites of a zero-Banach-density union of bad
   shapes only forces (9.7), an \(\exp(o(N))\) lower bound.  This is exactly
   compatible with zero topological entropy.  The actual bad correlation
   forces much less than complete freedom.

A theorem choosing, for an arbitrary given zero-entropy mixing system and a
specified fixed reader tuple, a strictly ergodic model with a prescribed
upper complexity along the bad spans while keeping those readers clopen
would be a new partition-sensitive modeling theorem.  Even if available, an
upper word count does not contradict a single recurrent gapped pattern
without a lower branching count.

### 11.2 Does minimal + topologically mixing + zero entropy synchronize returns?

Not in the form needed.  Pavlov's exact sparse interpolation stress permits
arbitrary prescribed values on every zero-Banach-density set while retaining
the topological properties carefully distinguished in Section 9.2.  More
elementarily, Lemma 6.1 proves that a synchronizing marker with two freely
composable return choices is impossible in any zero-entropy subshift.

The valid return conclusions are only:

* finitely many return words for each fixed marker;
* gcd one for their lengths under topological mixing;
* one Kac-short return satisfying (5.4);
* pairwise bridges at all sufficiently large marker-dependent lengths.

The missing implication is from pairwise bridges to arbitrary repeated
composition.  That is a specification/synchronization theorem, and in a
nontrivial symbolic system it would force positive entropy.  The strict model
is therefore necessarily nonsynchronized in precisely the sense that blocks
the proposed concatenation.

Adding measure mixing does not repair the composition step.  It gives
asymptotic independence of two fixed cylinders.  Concatenating \(M\to\infty\)
moving copies asks for a uniform family of correlations of unbounded arity or
moving cylinders.  Such a statement is not a consequence of twofold mixing;
in the least-order setup it is the substance being sought.

---

## 12. Exact first gap and theorem-strength classification

The route has the following hierarchy.

### Level A — proved, rate-free

1. Relative-Pinsker localization retains the same signed separated graph
   defect in a mixing zero-entropy factor.
2. Theorem 2.1 transfers it, with the explicit error (2.6), to one-site
   cylinders in a minimal uniquely ergodic, topologically mixing,
   zero-topological-entropy subshift whose unique measure is mixing.
3. Lemmas 4.1--4.2 give uniform occurrence and a positive density of
   support-disjoint shape translates, row by row.
4. Equations (5.2)--(5.4) give an envelope word and one subexponential return.
5. Proposition 7.1 synchronizes finitely many common translates into fixed
   two-site role readers, retaining a nonzero \(r\)-fold defect.
6. Proposition 8.2 proves raw proper-coalition escape and nonprecompactness.

### Level B — sufficient and exactly quantified

If, for one proper coalition, there is a bounded norm-precompact family
\(H_m\) satisfying the defect-pairing estimate (8.6), Theorem 8.1 gives a
fixed lower-order correlation and contradicts least-order minimality.  An
equivalent sufficient topological input would be a return/marker construction
that produces such \(H_m\) after pullback to fixed measurable readers.

### Level C — missing and theorem-strength

No proved theorem supplies (8.6).  The first invalid exchange in every tested
argument is one of:

\[
 \begin{array}{c}
 \text{uniform Birkhoff for each fixed }E_m
 \not\Rightarrow \text{a threshold uniform in }m,\\[2mm]
 \text{many occurrences of one pattern}
 \not\Rightarrow \text{many independent alternative fillings},\\[2mm]
 \text{pairwise topological bridges}
 \not\Rightarrow \text{freely composable bridges},\\[2mm]
 \log p(N)=o(N)
 \not\Rightarrow \text{compactness of moving sparse readers},\\[2mm]
 \text{ordinary mixing of fixed cylinders}
 \not\Rightarrow \text{uniform mixing of the moving family}.
 \end{array}                                             \tag{12.1}
\]

Each missing implication would have to overcome the model-independent weak
escape (8.4), the sparse interpolation stress (9.6), the entropy packing
stress (9.8)--(9.9), and the superlacunary collision audit (10.4).  A theorem
strong enough to do that and produce (8.6) is an order-reduction theorem for
the original bad graph row.  Treating it as a standard consequence of strict
ergodicity, return words, or zero entropy would leave a theorem-strength gap.

Accordingly R-634 supplies a complete strict-model transfer and several
sharp rate-free lemmas, but **no complete affirmative proof of Rokhlin's
multiple-mixing assertion**.

---

## 13. Background sources used for the stress audit

Only ordinary background/modeling results are used.

* Jewett and Krieger: every ergodic invertible standard probability system
  has a strictly ergodic model; the aperiodic system has a Cantor model.
* Weiss, relative Jewett--Krieger: an ergodic factor diagram over a prescribed
  strictly ergodic base model has a strictly ergodic topological diagram.
* R. Pavlov, *Some counterexamples in topological dynamics*, Ergodic Theory
  Dynam. Systems 28 (2008), Corollary 3.1.
* R. Pavlov, *Minimal zero entropy subshifts can be unrestricted along any
  sparse set*, arXiv:2308.08013; Ergodic Theory Dynam. Systems 45 (2025),
  Theorem 1.5 and the introductory comparison with the 2008 construction.
* D. Creutz, R. Pavlov, S. Rodock, *Measure-theoretically mixing subshifts with
  low complexity*, Ergodic Theory Dynam. Systems 43 (2023).
* D. Creutz, *Measure-theoretically mixing subshifts of minimal word
  complexity*, arXiv:2206.10047, accepted/published Trans. Amer. Math. Soc.
  (2026), Theorems A and B.

The Pavlov sources are used with their exact distinction: the streamlined
sparse-set theorem is minimal and zero entropy; the older corollary has total
minimality, total unique ergodicity, and topological mixing, with the later
paper recording the zero-entropy refinement.  No measure-mixing property of
that unique measure is asserted.
