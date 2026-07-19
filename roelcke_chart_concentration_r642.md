# R-642 — Lévy concentration, Roelcke boundaries, and product charts

**Status.**  Completed independent audit.  Finite partition symmetry has a
clean and useful concentration theory, but it selects the wrong objects for
the one-chart problem.  Haar conjugates of a coordinate-deletion expectation
have a depolarizing Markov barycenter, and bounded-observable deletion energies
concentrate around the corresponding barycentric values.  In the binary
regime those values stay nonzero for observables with fixed centered energy;
they do not tend to zero.  This is coefficient/quadratic-form concentration,
not operator-norm concentration.  Averaging a product-chart tuple also forgets
their commuting projection algebra and their scalar common core.
At the infinite level the Roelcke compactification of the automorphism group
is the compactum of Markov operators.  Its boundary includes
nondeterministic kernels rather than only graphs of automorphisms.

Extreme amenability causes the same loss of provenance in a particularly
visible way.  The conjugacy-orbit closure of a genuine deletion tuple
contains the fixed all-identity tuple: every finite collection of
observables can be stored outside every finitely tested coordinate.  Thus a
fixed point supplied by extreme amenability need not be a genuine product
chart; the explicit all-identity fixed point is not one.  A paired-secret
family forces precisely this
escape.  Bernoulli systems give an even sharper stationary test: the same
mixing transformation has one genuine product chart with the desired
coordinate-deletion tails and another genuine product chart with permanent
deletion defect, although all translated chart graphs have the same
Roelcke endpoint, the product kernel.

There is an exact positive statement after the missing hypotheses are put
back.  For one genuine chart, the weighted compression

\[
 K_g=\sum_iw_iE_i^g,\qquad w_i>0,\quad\sum_iw_i=1,
\]

is strongly homoclinic if and only if every deletion in that same chart has
the scalar tail property.  Its fixed space is scalar, and the R-635
shared-source theorem then gives mixing of every finite order.  Likewise, a
sequence of charts whose graph operators converge weakly to a Markov
unitary actually converges strongly, so a uniform cofinite-tail estimate
passes to the limiting genuine chart.  Graph-stratum provenance and the
uniform tail estimate are exactly what bare compactness, invariant means,
and concentration do not supply.

The companion executable checker **verify_r642_roelcke_chart.py** verifies
the exact finite Haar formulas, the perfect-matching mean and variance, the
permutation-graph moment formula, the destruction of the joint product
algebra by barycentering, and the same-chart weighted-compression identity.

---

## 0. Verdict

Let \((X,\mu)\) be a standard atomless probability space, let
\(G=\operatorname {Aut}(X,\mu)\) with its weak topology, and let
\(V_g\) denote the Koopman unitary.  Fix a genuine iid product chart with
coordinate-complement expectations \((E_i)_{i\ge1}\).  Write

\[
 E_i^g=V_gE_iV_g^*,\qquad
 \Pi f=\left(\int f\,d\mu\right)1.
\]

For a fixed mixing Koopman operator \(U\), the target scalar-tail condition
is

\[
 \|(I-E_i^g)U^nf\|_2\longrightarrow0
 \quad(n\to+\infty)                                 \tag{SC}
\]

for every \(f\in L^2\) and every fixed \(i\).  The audit gives the following
conclusions.

1.  On \(N\) equiprobable atoms, let \(P\) average over blocks of size
    \(d\mid N\), and conjugate it by a uniform permutation.  Then

    \[
      \mathbb E_\sigma[V_\sigma PV_\sigma^*]
       =\Pi_N+\alpha(I-\Pi_N),\qquad
      \alpha={N/d-1\over N-1}.                       \tag{0.1}
    \]

    Hence, for \(f_0=f-\int f\),

    \[
      \mathbb E\|P_\sigma f\|_2^2
       =|\textstyle\int f|^2+\alpha\|f_0\|_2^2,
      \qquad
      \mathbb E\|(I-P_\sigma)f\|_2^2
       =(1-\alpha)\|f_0\|_2^2.                      \tag{0.2}
    \]

    For a binary coordinate deletion, the expected squared defect tends to
    one half of the centered energy.  Haar symmetry therefore does not
    select a chart with small deletion error.

2.  If \(|f|\le1\), the squared retained energy
    \(R(\sigma)=\|P_\sigma f\|_2^2\) satisfies the elementary exposure bound

    \[
      \Pr\{|R-\mathbb ER|\ge t\}
       \le2\exp(-Nt^2/512).                           \tag{0.3}
    \]

    Thus concentration strengthens the negative conclusion: when (0.2) is
    bounded away from zero, the exceptional conjugates with small defect
    are exponentially rare.

3.  In the product cube \([d]^k\) with \(d,k\ge2\), the expectations \(E_i\)
    commute and \(\prod_{i=1}^kE_i=\Pi_N\).  If \(S\) has size \(s\), then the Haar
    barycenter of \(E_S=\prod_{i\in S}E_i\) has coefficient

    \[
      \alpha_s={N/d^s-1\over N-1}.                   \tag{0.4}
    \]

    Barycentering the individual deletions first gives
    \(A=\Pi_N+\alpha_1(I-\Pi_N)\), so
    \(A^k=\Pi_N+\alpha_1^k(I-\Pi_N)\ne\Pi_N\).
    Averaging has erased the joint projection/range algebra that certifies a
    product chart.

4.  The balanced-sign, binary-deletion model has a fully explicit law.
    Put \(N=2n\), let a uniform perfect matching form the two-point blocks,
    and let \(f\) have \(n\) values \(+1\) and \(n\) values \(-1\).  If
    \(D=\|(I-P)f\|_2^2\), then

    \[
      \mathbb ED={n\over2n-1},\qquad
      \operatorname {Var}D
       ={2(n-1)^2\over(2n-1)^2(2n-3)}.               \tag{0.5}
    \]

    The typical defect is asymptotically \(1/2\), with fluctuations of
    order \(n^{-1/2}\).

5.  Uniform permutation graphs themselves converge only at the level of
    coefficients.  For centered \(f,h\),

    \[
      \mathbb E\langle V_\sigma f,h\rangle=0,
      \qquad
      \mathbb E|\langle V_\sigma f,h\rangle|^2
       ={\|f\|_2^2\|h\|_2^2\over N-1}.              \tag{0.6}
    \]

    Their scalar coefficients concentrate at the product Markov operator
    \(\Pi_N\), while two independent permutation graphs have expected
    normalized Hamming distance \(1-1/N\).  Coefficient concentration is
    not graph concentration.

6.  The standard Lévy approximation of \(G\) by permutations of refining
    equal partitions implies extreme amenability.  This says that every
    compact \(G\)-flow has a fixed point.  It does not say that the fixed
    point lies in the noncompact orbit of automorphism graphs.  Indeed, the
    strong orbit closure of the deletion tuple contains
    \((I,I,\ldots)\), which is fixed but has full common core.

7.  The Roelcke compactification is the weak-operator compactum of Markov
    operators.  A boundary point is a genuine invertible graph exactly when
    it and its adjoint are deterministic, equivalently when it is a Markov
    unitary.  One deterministic direction gives a noninvertible endomorphism
    graph; a general point is a nondeterministic coupling.  The product
    operator \(\Pi\) is the maximally information-losing example.

8.  For every mixing \(U\) and every fixed chart graph \(V_g\),

    \[
       U^{-n}V_g\longrightarrow\Pi
       \quad\hbox{weakly}.                            \tag{0.7}
    \]

    This universal endpoint cannot distinguish good and bad charts.  On an
    iid array indexed by time and lane, grouping rows by time gives deletion
    expectations escaping strongly to \(I\), while grouping rows by lane
    gives invariant deletion expectations and permanent defect.  Both are
    genuine generating product charts for the same Bernoulli shift, and
    both have endpoint (0.7).

9.  Full-group invariant barycenters and time-invariant means lose the
    cofinite-tail quantifier.  A Markov operator commuting with every
    automorphism is necessarily

    \[
       \Pi+\alpha(I-\Pi),\qquad0\le\alpha\le1,        \tag{0.8}
    \]

    and is a conditional expectation only for \(\alpha=0,1\).  Cesàro
    limits under one fixed \(U\) can be any of many commuting Markov
    operators and do not turn mean or density-one control into
    \(\exists N\,\forall n\ge N\) control.

10. For one genuine chart and positive summable weights, put

    \[
      K_g=\sum_iw_iE_i^g.
    \]

    Then

    \[
      \langle(I-K_g)f,f\rangle
       =\sum_iw_i\|(I-E_i^g)f\|_2^2,\qquad
      \operatorname {Fix}K_g=\mathbb C1.             \tag{0.9}
    \]

    Consequently \(U^{-n}K_gU^n\to I\) strongly exactly when (SC) holds
    for every \(i\).  This is a valid Markov compression because every term
    has one-chart provenance; a barycenter over unrelated charts has no such
    conclusion.

11. If genuine chart graphs \(V_{g_m}\) converge weakly to a Markov unitary
    \(V_g\), then they and their adjoints converge strongly.  Therefore a
    uniform cofinite-tail estimate

    \[
      \lim_{N\to\infty}\limsup_{m\to\infty}
      \sup_{n\ge N}\|(I-E_i^{g_m})U^nf\|_2=0         \tag{0.10}
    \]

    on a dense set passes to the genuine limiting chart and proves (SC).
    By R-635 it then proves mixing of every finite order, including arbitrary
    signed separated rows.  The hypotheses in (0.10) are therefore the
    theorem-strength content, not consequences of Lévy concentration.

12. The standard obstruction families all land on the same fault line.
    Paired secrets make finite fragments escape to the all-identity/common-
    core boundary.  Zero entropy forbids a summable-error selection for a
    finite generator.  Mixing rank-one examples do not acquire useful
    centralizer symmetry from the extreme amenability of the ambient full
    group.  In an ultrapower, any successful (SC) chart places a whole
    equivariant copy \([U^{n_s}a]\) of the source inside every standard
    deletion range.  Compactness faithfully retains this nonstandard core;
    it does not standardize it.

---

## 1. Finite Haar conjugation

### 1.1 Equal-block conditional expectations

Give \(\Omega_N=\{1,\ldots,N\}\) normalized counting measure.  Let
\(N=Md\), partition \(\Omega_N\) into \(M\) blocks of size \(d\), and let
\(P\) be conditional expectation onto the block-constant functions.  In
point-mass coordinates,

\[
 P(x,y)=\begin{cases}1/d,&x,y\hbox{ in the same block},\\0,&\hbox{otherwise}.
 \end{cases}                                         \tag{1.1}
\]

For uniform \(\sigma\in S_N\), write \(P_\sigma=V_\sigma PV_\sigma^*\).
The diagonal entry of \(\mathbb EP_\sigma\) is \(1/d\).  For \(x\ne y\),
the probability that they lie in the same random block is
\((d-1)/(N-1)\), hence

\[
 (\mathbb EP_\sigma)(x,y)={d-1\over d(N-1)}.         \tag{1.2}
\]

The only matrices commuting with every permutation are linear combinations
of \(I\) and the constant projection \(\Pi_N\).  Comparing (1.1)--(1.2)
gives

\[
 \boxed{\mathbb EP_\sigma
   =\Pi_N+{M-1\over N-1}(I-\Pi_N).}                   \tag{1.3}
\]

Since \(P_\sigma\) is an orthogonal projection,
\(\|P_\sigma f\|_2^2=\langle P_\sigma f,f\rangle\).
Decomposing \(f=(\int f)1+f_0\) proves (0.2).  Notice the direction of the
estimate.  If \(d=2\) and \(N\to\infty\), then
\(\alpha\to1/2\); the random deletion neither nearly retains nor nearly
deletes a centered observable.  If \(d\to\infty\) while the number of
blocks remains large, the retained centered energy goes to zero and the
deletion defect goes to the full energy.

### 1.2 A direct concentration estimate

Assume \(|f|\le1\).  If two values \(a,b\) assigned to distinct blocks are
swapped, let \(S,T\) be the old sums in those blocks and put
\(\delta=b-a\).  Because

\[
 \|P_\sigma f\|_2^2={1\over Nd}\sum_B|S_B|^2,
\]

the absolute change is at most

\[
 {2|\delta|(|S|+|T|)+2|\delta|^2\over Nd}
 \le {8d+8\over Nd}\le {16\over N}.                 \tag{1.4}
\]

Expose the permutation one image at a time.  Two possible continuations are
coupled by one transposition, so every Doob martingale difference is bounded
by \(16/N\).  Azuma--Hoeffding yields (0.3).  The same bound applies to
\(\|(I-P_\sigma)f\|_2^2=\|f\|_2^2-R(\sigma)\).
The constant is deliberately nonoptimal; its role is to make the quantifier
clear.  Concentration is around the explicit nonzero mean, not around zero.

### 1.3 Genuine product cubes and loss of joint structure

Take \(\Omega=[d]^k\) with \(d,k\ge2\), so \(N=d^k\), and let \(E_i\) average
the \(i\)-th coordinate.  These are commuting conditional expectations.  For
\(S\subseteq\{1,\ldots,k\}\),

\[
 E_S=\prod_{i\in S}E_i
\]

averages blocks of size \(d^{|S|}\).  Formula (1.3) gives (0.4).  Before
averaging,

\[
 E_iE_j=E_jE_i,\qquad \prod_{i=1}^kE_i=\Pi_N.        \tag{1.5}
\]

After averaging the individual operators, every label has the same
depolarizing barycenter \(A\), and

\[
 \prod_{i=1}^k\mathbb E(E_i^\sigma)
   =A^k=\Pi_N+\alpha_1^k(I-\Pi_N),                   \tag{1.6}
\]

which is not \(\Pi_N\).  Of course
\(\mathbb E(\prod_iE_i^\sigma)=\Pi_N\): the failure is exactly the invalid
interchange of a joint product with separate averaging.  A chart is a
coupled tuple of ranges, not a list of its marginal barycenters.

---

## 2. Two exact finite diagnostics

### 2.1 Balanced signs under a random binary deletion

Let \(N=2n\), take \(n\) plus signs and \(n\) minus signs, and choose a
uniform perfect matching.  Conditional expectation averages on the matched
pairs.  Let \(X\) be the number of mixed-sign pairs.  An equal-sign pair
contributes no defect, whereas a mixed pair contributes \(1/n\) to the
normalized squared defect.  Hence

\[
 D=\|(I-P)f\|_2^2={X\over n}.                        \tag{2.1}
\]

Index the positive vertices and let \(I_a\) say that positive vertex \(a\)
is matched to a negative vertex.  Each mixed pair contains exactly one
positive vertex, so \(X=\sum_{a=1}^nI_a\), and

\[
 p:=\mathbb EI_a={n\over2n-1},\qquad
 p_2:=\mathbb E(I_aI_b)
  ={n(n-1)\over(2n-1)(2n-3)}\quad(a\ne b).          \tag{2.2}
\]

Therefore

\[
 \begin{aligned}
  \mathbb ED&=p={n\over2n-1},\\
  \operatorname {Var}D
    &={1\over n^2}\{np(1-p)+n(n-1)(p_2-p^2)\}\\
    &={2(n-1)^2\over(2n-1)^2(2n-3)}.
 \end{aligned}                                      \tag{2.3}
\]

This is a finite, exact rejection of the heuristic that a large symmetric
family should contain mostly low-influence charts.  It contains some such
charts for specially chosen observables, but its Haar mass is concentrated
near a fixed positive defect.

### 2.2 Permutation graphs versus coefficient limits

For a uniform \(\sigma\in S_N\), each row and column of \(V_\sigma\) has
one \(1\), and

\[
 \mathbb EV_\sigma=\Pi_N.                            \tag{2.4}
\]

For centered \(f,h\), expand

\[
 Z_\sigma=\langle V_\sigma f,h\rangle
 ={1\over N}\sum_x f(\sigma^{-1}x)\overline{h(x)}.
\]

The sampled values have covariance

\[
 \mathbb E[f(\sigma^{-1}x)\overline{f(\sigma^{-1}y)}]
 =\begin{cases}
   \|f\|_2^2,&x=y,\\
   -\|f\|_2^2/(N-1),&x\ne y.
  \end{cases}                                       \tag{2.5}
\]

Using \(\sum_xh(x)=0\) proves (0.6).  Thus every fixed finite collection of
matrix coefficients is close to the product kernel with high probability.
In the normalized Hamming metric, however,

\[
 \mathbb E d_H(\sigma,\tau)=1-{1\over N}             \tag{2.6}
\]

for independent uniform \(\sigma,\tau\), since \(\tau^{-1}\sigma\) fixes
a given point with probability \(1/N\).  Weak operator convergence to a
kernel says nothing like Cauchy convergence of the graphs or their inverses.

---

## 3. What the Lévy property and extreme amenability actually give

### 3.1 The ambient group

Permutations of the atoms of refining equal finite partitions embed in
\(G=\operatorname {Aut}(X,\mu)\).  With normalized Hamming metric these
finite symmetric groups form the standard Lévy approximation, and their
union is weakly dense.  The resulting standard theorem is that \(G\) is
extremely amenable.

The theorem concerns a continuous action of \(G\) on a **compact** space:
there is a fixed point in that compact space.  The orbit of genuine
automorphism graphs is not compact in its graph topology.  Compactifying it
adds Markov kernels, and compactifying a deletion tuple adds tuples whose
ranges need not be coordinate complements and whose common core need not be
scalar.  Extreme amenability does not remove those boundary points.

### 3.2 Full-group fixed Markov operators

Suppose a Markov operator \(K\) commutes with every \(V_g\).  Commutation
with automorphisms acting inside the atoms first makes each finite-partition
subspace invariant.  On the mean-zero subspace of every equal finite
partition, the symmetric group has the irreducible standard representation.
Thus \(K\) is scalar there.
Compatibility under refinements makes the scalar independent of the
partition, and density gives

\[
 K=\Pi+\alpha(I-\Pi).                                \tag{3.1}
\]

Positivity on indicators of arbitrarily small events forces
\(0\le\alpha\le1\).  Conversely every operator in (3.1) is Markov for this
range of \(\alpha\).  If \(K\) is also an orthogonal conditional-expectation
projection, then \(K^2=K\), so

\[
 \alpha\in\{0,1\},\qquad K\in\{\Pi,I\}.              \tag{3.2}
\]

There is no nontrivial coordinate deletion fixed by the full conjugation
action.  The finite Haar barycenter (1.3) is the finite-dimensional shadow
of (3.1), not a new chart.

### 3.3 The all-identity tuple is already in the orbit closure

Let \((E_i)_{i\ge1}\) be the deletions of one genuine atomless product
chart.  Given a finite set \(F\subset L^2\), a finite set of indices
\(I_0\), and \(\varepsilon>0\), first approximate \(F\) by a finite
probability algebra.  Homogeneity of the atomless probability algebra lets
one conjugate that finite algebra into coordinate rows disjoint from
\(I_0\).  For the resulting \(g\),

\[
 \|(I-E_i^g)f\|_2<\varepsilon
 \quad(f\in F, i\in I_0).                            \tag{3.3}
\]

Direct the triples \((F,I_0,\varepsilon)\) by enlargement and decreasing
error.  Then

\[
 (E_1^g,E_2^g,\ldots)\longrightarrow(I,I,\ldots)
\]

coordinatewise in the strong operator topology.  The endpoint is fixed
under simultaneous conjugation, but

\[
 \bigcap_i\operatorname {ran}I=L^2(X),               \tag{3.4}
\]

not \(\mathbb C1\).  It is therefore the opposite of a genuine product
deletion tuple.  This explicit endpoint is enough to show why an
extreme-amenability fixed-point argument cannot select the required chart.

To separate the two topologies, let \(C\) be the coordinatewise
weak-operator closure of the conjugacy orbit in the product of the Markov
operator balls.  This is a compact invariant space.  The strong net above
also converges weakly, so \((I,I,\ldots)\in C\).  Moreover the conjugation
action on \(C\) is jointly continuous: convergence in the weak group topology
of \(G\) gives strong-operator convergence of Koopman operators, and strong
convergence of the two outer factors can be combined with weak convergence of
the uniformly bounded middle factor.  Thus \(C\) is the compact flow to which
extreme amenability applies, while the coordinatewise strong-operator orbit
closure is only the explicit, generally noncompact, source of this particular
fixed point.

The same construction explains finite satisfiability results elsewhere in
this project.  A finite test only sees finitely many deletion labels, so all
tested information can be hidden in an untested row.  Compactness records
the limiting hiding place as a common core.

---

## 4. The Roelcke/Markov compactification

### 4.1 Finite coupling matrices

Let \(K\) be a Markov operator: a positive contraction with
\(K1=K^*1=1\).  For an equal partition
\(\mathcal A=\{A_1,\ldots,A_N\}\), define

\[
 D_{ab}=N\langle K1_{A_b},1_{A_a}\rangle.            \tag{4.1}
\]

Positivity gives \(D_{ab}\ge0\), and the two unital conditions give

\[
 \sum_bD_{ab}=1,qquad\sum_aD_{ab}=1.                \tag{4.2}
\]

Thus \(D\) is doubly stochastic.  Approximate it by a rational doubly
stochastic matrix, split each atom into pieces with the prescribed masses,
and match source pieces to target pieces.  An automorphism realizes the
resulting rational coupling matrix.  Refining partitions and accuracies
shows that every Markov operator is a weak-operator limit of Koopman
operators.  Conversely, weak limits of Koopman operators are Markov.

Here is the uniformity step needed to identify more than just the closure.
For a finite partition \(\mathcal A\), let \(H_{\mathcal A}\) be the
subgroup preserving every atom setwise.  Two automorphisms \(g,h\) have the same
matrix

\[
 \bigl(\mu(A_a\cap gA_b)\bigr)_{a,b}                 \tag{4.2a}
\]

exactly when they lie in the same double coset
\(H_{\mathcal A}gH_{\mathcal A}\): split the atoms by the intersections in
(4.2a) and use atomless homogeneity to match corresponding pieces on the
left and right.  With tolerances, the same matching leaves only a set whose
measure is controlled by the matrix discrepancy.  Since stabilizers of
finite refinements, with small-error thickenings, form a weak identity-
neighborhood basis, these finite coupling matrices generate the Roelcke
uniformity.  Simple functions are dense in \(L^2\), so the same coordinates
generate the weak-operator topology on the graph image.  Consequently the
Roelcke completion, not merely an arbitrary WOT closure, is precisely the
Markov compactum constructed above.

Composition extends there as a separately continuous semigroup operation.
It is not jointly continuous in the weak operator topology, a point that
matters whenever conjugates \(V_mEV_m^*\) are considered.

### 4.2 Boundary strata

A Markov operator \(K\) is deterministic in the forward direction when it
maps event indicators to event indicators; equivalently it is multiplicative
on bounded functions.  Such a \(K\) is the Koopman operator of a
measure-preserving endomorphism.  The relevant strata are therefore:

* \(K\) and \(K^*\) deterministic: \(K\) is a Markov unitary, hence the
  graph of an invertible probability automorphism;
* exactly one direction deterministic: a one-sided, noninvertible graph
  boundary;
* neither direction deterministic: a genuinely random Markov kernel.

The product kernel \(\Pi\) lies in the third stratum.  It maps an event of
measure strictly between zero and one to a non-idempotent constant and hence
cannot be a graph.

For chart selection, convergence in the first stratum is qualitatively
different from convergence merely in the compactum.  If unitaries
\(V_m\to V\) weakly and \(V\) is unitary, then for every \(f\),

\[
 \|(V_m-V)f\|_2^2
  =2\|f\|_2^2-2\operatorname {Re}\langle V_mf,Vf\rangle
  \longrightarrow0.                                 \tag{4.3}
\]

Applying the same argument to adjoints gives strong convergence of both
graphs and inverse graphs.  This fails when the endpoint is merely Markov.

### 4.3 Why conjugated deletions do not pass through a Markov limit

Weak operator convergence is not compatible with the quadratic expression
\(V_mEV_m^*\).  There is a concrete stationary example.  On a Bernoulli
shift, let \(E_0\) delete the time-zero coordinate.  Then

\[
 V_{T^m}\longrightarrow\Pi\quad\hbox{weakly},
 \qquad
 V_{T^m}E_0V_{T^m}^*=E_m\longrightarrow I
 \quad\hbox{strongly on cylinders}.                 \tag{4.4}
\]

On the other hand, take a product of two mixing systems and let \(E\) be
expectation onto the second factor.  The product Koopman powers still tend
weakly to \(\Pi\), but

\[
 V_{T^m}EV_{T^m}^*=E                                 \tag{4.5}
\]

for every \(m\).  The same graph endpoint \(\Pi\) supports two different
projection limits.  The expression
\((\lim V_m)E(\lim V_m^*)\) is simply not defined by weak compactness.

---

## 5. Conjugation by the fixed transformation

### 5.1 The unmarked graph endpoint is universal

Let \(U=V_T\) be mixing.  Then \(U^n\to\Pi\) weakly as
\(|n|\to\infty\).  For every fixed automorphism \(g\), constants are
preserved by \(V_g\), so

\[
 U^{-n}V_g\longrightarrow\Pi
 \quad\hbox{weakly}.                                 \tag{5.1}
\]

Meanwhile the deletion attached to the translated chart is

\[
 U^{-n}E_i^gU^n
   =U^{-n}V_gE_iV_g^*U^n.                            \tag{5.2}
\]

Formula (5.1) loses the marked middle operator \(E_i\), and Section 4.3
shows that it cannot be recovered by multiplying weak limits.  Consequently
every fixed chart, good or bad, has the same unmarked Roelcke endpoint under
translation by a mixing transformation.

There is an exact finite analogue.  If \(t\in S_N\) is fixed and
\(P_\sigma\) is a uniform conjugate of an equal-block expectation, then

\[
 t^{-n}P_\sigma t^n\stackrel{\rm law}=P_\sigma       \tag{5.3}
\]

for every \(n\), since multiplication by \(t^n\) merely permutes the Haar
parameter.  Its expected defect and concentration profile are independent
of time.  Finite Haar symmetry contains no mechanism that improves the
tail as \(n\to\infty\).

### 5.2 Two genuine Bernoulli charts with opposite answers

Let

\[
 X=Y^{\mathbb Z\times\mathbb N}
\]

with iid atomless coordinates \(X_{t,j}\), and let \(T\) shift the time
index \(t\).  There are two natural iid row decompositions of exactly this
same Bernoulli system.

Both are countable atomless product charts.  Indeed, \(\mathbb Z\) and
\(\mathbb N\) are countable (reindex the time rows by a bijection), each row
is a countable product of the atomless standard base \(Y\) and hence is
itself standard atomless, different rows use disjoint cell sets and are
independent, and the union of either row family contains every cell
coordinate and therefore generates \(X\).

**Time-row chart.**  For each \(t\), group the whole lane vector
\((X_{t,j})_{j\ge1}\) as one atomless coordinate row.  Let \(E_t^{\rm time}\)
delete that row.  Conjugation moves the deleted row off to infinity:

\[
 U^{-n}E_t^{\rm time}U^n=E_{t+n}^{\rm time}          \tag{5.4}
\]

up to the harmless sign convention for Koopman composition.  On every
cylinder function the right side is eventually the identity.  By density,
it converges strongly to \(I\), and this chart satisfies (SC).

**Lane-row chart.**  For each \(j\), group the whole temporal sequence
\((X_{t,j})_{t\in\mathbb Z}\) as one atomless coordinate row.  These rows
are iid and generate, so this too is a genuine product chart.  Each lane
algebra is \(T\)-invariant, hence

\[
 U^{-n}E_j^{\rm lane}U^n=E_j^{\rm lane}.             \tag{5.5}
\]

If \(f\) is a centered unit vector depending only on lane \(j\), then

\[
 E_j^{\rm lane}U^nf=0,\qquad
 \|(I-E_j^{\rm lane})U^nf\|_2=1                     \tag{5.6}
\]

for every \(n\).  This chart fails (SC) maximally.

Both chart graphs in the moving picture satisfy (5.1).  Hence neither the
Roelcke endpoint, extreme amenability, nor an invariant statistic depending
only on that endpoint can select the good chart.  This example is stronger
than a boundary pathology: both endpoints before translation are honest,
generating iid product charts.

---

## 6. Barycenters, Cesàro limits, and invariant means

### 6.1 Full-group barycenters

The finite barycenter (1.3) commutes with every permutation.  Once formed,
it is stationary under conjugation by any finite time evolution:

\[
 t^{-n}\{\Pi_N+\alpha(I-\Pi_N)\}t^n
   =\Pi_N+\alpha(I-\Pi_N).                           \tag{6.1}
\]

Unless \(\alpha=1\), this operator does not become \(I\) in the tail.
Thus even an exactly invariant mean does not encode homoclinicity.  At the
infinite level, (3.1) gives the same classification of full-group invariant
Markov barycenters.

Moreover, separate barycenters do not retain the facts that the \(E_i\)'s
are projections, commute, arise from independent rows, generate the whole
algebra, and have scalar range intersection.  Those are nonlinear joint
conditions.  Equations (1.5)--(1.6) exhibit their loss in the smallest
possible exact model.

### 6.2 Time Cesàro averages

For a fixed Markov operator \(K\), every weak cluster point of

\[
 {1\over N}\sum_{n=0}^{N-1}U^{-n}KU^n               \tag{6.2}
\]

commutes with \(U\).  The commutant is generally large.  It contains
\(I,\Pi\), convex combinations of powers whenever positivity permits, and
conditional expectations onto \(T\)-invariant factors.  In the Bernoulli
example, (6.2) equals \(I\) for \(K=I\) and equals the permanent lane
deletion for \(K=E_j^{\rm lane}\).  Commutation alone supplies no scalar
common-core or tail conclusion.

Most importantly, (SC) has the cofinite quantifier

\[
 \forall\varepsilon>0\ \exists N\ \forall n\ge N.   \tag{6.3}
\]

A Cesàro estimate or invariant mean controls an average set of times.  A
bounded scalar sequence can be small on intervals of asymptotic density one
and still have arbitrarily long later intervals on which it is one.  Thus
neither density-one control nor an invariant-mean value zero permits the
exchange to (6.3).  Qualitative twofold mixing has no uniform rate with
which to fill this quantifier gap.

---

## 7. The exact same-chart compression theorem

### 7.1 Weighted coordinate deletion

Fix one genuine product chart \(g\) and weights
\(w_i>0\), \(\sum_iw_i=1\).  The operator

\[
 K_g=\sum_{i=1}^\infty w_iE_i^g                     \tag{7.1}
\]

converges in operator norm and is a positive self-adjoint Markov
contraction.  Since each \(E_i^g\) is an orthogonal projection,

\[
 \begin{aligned}
 \langle(I-K_g)f,f\rangle
  &=\sum_iw_i\langle(I-E_i^g)f,f\rangle\\
  &=\sum_iw_i\|(I-E_i^g)f\|_2^2.
 \end{aligned}                                      \tag{7.2}
\]

If \(K_gf=f\), every nonnegative term in (7.2) vanishes, so
\(E_i^gf=f\) for every \(i\).  The common intersection of coordinate-
complement algebras in a genuine product is scalar.  Therefore

\[
 \operatorname {Fix}K_g
  =\bigcap_i\operatorname {ran}E_i^g=\mathbb C1.     \tag{7.3}
\]

Conjugating (7.2) by \(U^n\) gives

\[
 \langle(I-U^{-n}K_gU^n)f,f\rangle
  =\sum_iw_i\|(I-E_i^g)U^nf\|_2^2.                 \tag{7.4}
\]

If every coordinate defect tends to zero, dominated convergence for the
weighted series makes the right side tend to zero.  Since
\(0\le U^{-n}K_gU^n\le I\),

\[
 \|(I-U^{-n}K_gU^n)f\|_2^2
 \le\langle(I-U^{-n}K_gU^n)f,f\rangle,              \tag{7.5}
\]

so the conjugates tend strongly to \(I\).  Conversely, strong convergence
and (7.4) give, for every fixed \(i\),

\[
 \|(I-E_i^g)U^nf\|_2^2
 \le {1\over w_i}
 \langle(I-U^{-n}K_gU^n)f,f\rangle\longrightarrow0. \tag{7.6}
\]

We have proved the exact equivalence

\[
 \boxed{
 U^{-n}K_gU^n\to I\ {\rm strongly}
 \quad\Longleftrightarrow\quad
 \text{(SC) holds for every deletion of the same chart }g.}   \tag{7.7}
\]

The phrase “same chart” is essential.  If the summands are selected from
different charts, (7.3) can fail and the average contains no coupled product
coordinate system from which to recover individual deletions.

### 7.2 Consequence for all orders

The shared-source Markov theorem of R-635 applies to (7.7).  Once one
genuine chart has (SC), the coordinatewise conditional-expectation
approximation can be applied simultaneously to every finite list of
separated signed time rows.  Product independence then evaluates the limit.
Thus

\[
 \text{a same-chart }K_g\text{ satisfying (7.7)}
 \quad\Longrightarrow\quad
 T\text{ is mixing of every finite order}.           \tag{7.8}
\]

This is why a concentration theorem that genuinely selected such a
compression would solve the original high-order mixing problem.  The finite
Haar formulas show that ordinary Lévy concentration does not do so.

### 7.3 A conditional compactness theorem on the graph stratum

The exact useful limit statement is the following.

**Theorem 7.1.**  Let \(g_m\) be genuine product charts and suppose
\(V_{g_m}\to V_g\) weakly, where the limit is a Markov unitary.  Suppose
also that for a dense set \(D\subset L^2\), every \(f\in D\), and every
fixed \(i\),

\[
 \lim_{N\to\infty}\limsup_{m\to\infty}
 \sup_{n\ge N}\|(I-E_i^{g_m})U^nf\|_2=0.            \tag{7.9}
\]

Then \(g\) is a genuine product chart satisfying (SC).  Consequently
\(T\) is mixing of every finite order.

**Proof.**  Since the weak limit \(V_g\) is unitary, (4.3) gives strong
convergence of \(V_{g_m}\) and their adjoints.  Therefore, for each \(i\),

\[
 E_i^{g_m}=V_{g_m}E_iV_{g_m}^*\longrightarrow
 V_gE_iV_g^*=E_i^g                                  \tag{7.10}
\]

strongly.  Fix \(f\in D\), \(i\), \(N\), and \(n\ge N\).  Passing
\(m\to\infty\) in the individual norm and using (7.9) gives

\[
 \|(I-E_i^g)U^nf\|_2
 \le \limsup_m\sup_{r\ge N}
       \|(I-E_i^{g_m})U^rf\|_2.                     \tag{7.11}
\]

Take the supremum over \(n\ge N\), then let \(N\to\infty\).  This proves
(SC) on \(D\), and contractivity extends it to all \(L^2\).  The final
claim is (7.8). \(\square\)

No illegitimate interchange of \(\limsup_m\) and \(\sup_n\) occurs here:
for each fixed \(n\ge N\), the strong graph limit gives the individual
limit in \(m\), which is bounded by the same tail supremum; only afterward
is the supremum over \(n\) taken.  Likewise, strong convergence of the
inverse graphs follows because weak convergence of \(V_{g_m}\) implies
weak convergence of their adjoints to \(V_g^*\), and the unitary-limit
calculation (4.3) applies again.

The theorem isolates both missing inputs.  A bare Roelcke subsequence may
end in the nondeterministic stratum, and pointwise-in-\(m\) eventual
estimates do not imply the uniform double limit (7.9).

---

## 8. Stress tests

### 8.1 Paired secrets

The R-639 sequence consists of bounded orthogonal mask/pad pairs
\((m_n,p_n)\) satisfying

\[
 m_np_n=r_0                                           \tag{8.1}
\]

for one fixed nonconstant secret.  Conditional-expectation defects obey the
Leibniz bound

\[
 d_{\mathcal A}(fg)
 \le\|g\|_\infty d_{\mathcal A}(f)
    +\|f\|_\infty d_{\mathcal A}(g).                 \tag{8.2}
\]

If both members of every late pair became measurable after every deletion,
then (8.1)--(8.2) would put \(r_0\) in every deletion range, contradicting
the scalar common core of a genuine chart.

Every finite fragment is nevertheless realizable by moving the secret and
the finitely many masks beyond the tested coordinate head.  The net in
Section 3.3 is exactly this maneuver abstracted from the example.  Its limit
is the all-identity/common-core boundary, not a chart.  Lévy concentration
cannot distinguish the finite realizations from that escaping limit because
the obstruction is a nonlinear joint range identity.

### 8.2 Bernoulli systems

Equations (5.4)--(5.6) provide both a positive and a negative exact stress
inside the same system.  The time-row chart shows that the target property
is compatible with a genuine iid product chart.  The lane-row chart shows
that neither mixing, graph provenance at time zero, nor the universal
Roelcke endpoint forces the property.  Any claimed selection principle must
use more than the law or compactified orbit of an unmarked chart graph.

### 8.3 Zero entropy and mixing rank one

For a nontrivial finite zero-entropy generator, Propositions 6.1 and 6.2 of
R-635 force, respectively, the conditional-entropy and genuine heat-bath
mismatch sequences for every proper coordinate complement to be
nonsummable.  Therefore a Borel--Cantelli or concentration selection based
on the corresponding summable errors cannot produce a genuine standard
chart.  Pointwise errors may still tend to zero at a necessarily slow,
nonsummable rate; the stress is a rate obstruction, not a counterexample to
(SC).

Mixing rank-one transformations sharpen the warning.  They may mix at
arbitrarily slow visible rates, although they are known to mix of all orders.
The extreme amenability of the **ambient** full automorphism group does not
enlarge the centralizer of the one fixed rank-one transformation or supply
uniform thresholds for its orbit.  Averaging over the ambient group discards
the fixed-\(T\) covariance that the problem needs.

### 8.4 The nonstandard core

R-641 gives an unavoidable ultrapower phenomenon.  If a standard chart
already satisfies (SC) and \(n_s\to\infty\), then

\[
 \iota(a)=[U^{n_s}a]_{\mathcal U}                    \tag{8.3}
\]

defines a trace-preserving, multiplicative, injective, \(U\)-equivariant
copy of the source, and

\[
 \iota(L^2(X))\subseteq
 \bigcap_i\operatorname {ran}E_i^{\mathcal U}.       \tag{8.4}
\]

Thus a successful standard chart itself creates a full nonstandard common
core in its ultrapower.  Saturation, invariant means, and compactification
are naturally designed to retain (8.4), not to prove that it descends to a
scalar standard core.  This is why a standardization step based only on
finite constraints is circular.

### 8.5 Arbitrary signed rows

No additional sign or negative-time selection is hidden in the present
argument.  The conditional conclusions (7.8) and Theorem 7.1 invoke the
R-635 shared-source theorem, which already handles every fixed finite family
of pairwise separating signed time sequences.  Without the same-chart
premise and (SC), finite signed-slope rigidity only rules out a fixed
finite-arity strong secret; it does not manufacture the chart.

---

## 9. Final classification

The finite and compact arguments prove the following negative statements.

* For each fixed bounded observable with nonzero centered energy in the binary
  model, Haar conjugation concentrates its deletion-defect energy around an
  explicit nonzero value, not around (SC).
* Marginal barycenters forget commuting projection structure and scalar
  common core.
* Extreme amenability may select the all-identity boundary tuple.
* The Roelcke endpoint of every translated chart under a mixing
  transformation is the same product kernel.
* Weak graph convergence does not determine conjugated expectations.
* Cesàro and invariant-mean control do not imply a cofinite tail.

The exact positive frontier is equally short:

\[
 \boxed{
 \begin{array}{c}
 \text{one genuine chart}\ +\ \text{same-chart weighted compression}\\
 +\ \text{strong homoclinicity}
 \end{array}
 \Longleftrightarrow \text{(SC)}
 \Longrightarrow \text{mixing of all orders}.}      \tag{9.1}
\]

Or, compactly: remain in the bi-deterministic graph stratum and retain the
uniform cofinite-tail estimate (7.9).  Either formulation reinstates exactly
the information discarded by Lévy/Markov compactness.  Proving that such a
point exists would be a solution of the one-chart problem, not a consequence
of concentration alone.
