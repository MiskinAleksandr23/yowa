# R-639 — Weak-null Boolean bases and nonlinear influence disintegration

**Status.**  Completed/registered after independent line-by-line,
quantifier, convergence, and circularity audit.  The proposed theorem for
arbitrary countable collections of bounded weakly-null sequences is false.
In fact, one orthonormal sequence
of signs defeats every product chart.  The obstruction is nonlinear and
chart-independent: consecutive pairs multiply to one fixed nonconstant
secret, while asymptotic measurability of both factors in a subalgebra
forces the secret into that subalgebra.  Product deletion algebras have
trivial intersection, so no chart can work.

The exact Hilbert-space orthonormal-basis analogue is true for every weakly
null family.  Its complement projections have rank one.  A coordinate
deletion conditional expectation is very different: its defect contains
every Hoeffding interaction sector involving that coordinate, and its range
must be a multiplicatively closed probability subalgebra.  The paired-secret
example lies precisely in that gap.

Stationarity rules out this particular counterexample.  Same-time orbit
families carry every fixed rowwise polynomial by one common translate, and
a fixed strong secret would be invariant.  More generally, a finite product
of unimodular orbit waves with distinct nonzero integer slopes cannot
converge strongly to a nonconstant secret in a mixing system.  However, the
stationary Boolean-basis assertion for a countable dense family is exactly
the one-chart property of R-635.  Proving it would yield mixing of every
finite order by the already proved shared-source theorem.  No such chart is
constructed here.

The finite checker verify_r639_weaknull_boolean.py audits the orthogonality,
the quantitative secret inequality under every permutation chart of the
three-bit cube, all invertible linear charts of the four-bit cube, and the
flat-spectrum quadratic bent-function stress.

---

## 0. Verdict

Let \((X,\mathcal B,\mu)\) be a standard nonatomic probability space.  For
a subalgebra \(\mathcal A\), write

\[
 d_{\mathcal A}(f)
 :=\|f-E_{\mathcal A}f\|_2.                          \tag{0.1}
\]

The investigated assertion was:

\[
 \begin{split}
 &\text{for every countable collection }
 (f_n^{(q)})_{n\ge1},\quad
 f_n^{(q)}\overset{w}{\longrightarrow}0,\quad
 \sup_n\|f_n^{(q)}\|_\infty<\infty,\\
 &\text{there is one product chart with deletion algebras }
 \mathcal A_i\text{ such that}\\
 &\hspace{28mm}
 d_{\mathcal A_i}(f_n^{(q)})\longrightarrow0
 \quad\text{for every fixed }q,i.                   \tag{WB}
 \end{split}
\]

The conclusions are these.

1. **The Hilbert ONB statement is automatic.**  If
   \(H=\mathbb C1\oplus H_0\) and \((e_i)\) is any orthonormal basis of
   \(H_0\), then

   \[
    Q_i=I-\langle\,\cdot,e_i\rangle e_i,\qquad
    \bigcap_i\operatorname {ran}Q_i=\mathbb C1,       \tag{0.2}
   \]

   and weak nullity gives

   \[
    \|x_n^{(q)}-Q_ix_n^{(q)}\|
      =|\langle x_n^{(q)},e_i\rangle|\longrightarrow0.              \tag{0.3}
   \]

   No adapted basis is even needed.

2. **Boolean deletion is not a rank-one complement.**  In product
   coordinates, the Hoeffding decomposition gives

   \[
    d_{\mathcal A_i}(f)^2
      =\sum_{\substack{S\subset\mathbb N\text{ finite}\\i\in S}}
         \|f_S\|_2^2.                                \tag{0.4}
   \]

   Thus every interaction containing \(i\) is deleted.  The defect space
   is infinite-dimensional, the different defect spaces overlap, and the
   range of \(E_{\mathcal A_i}\) is closed under bounded multiplication.

3. **Conditional-expectation defects obey a Leibniz inequality.**  For
   bounded \(f,g\),

   \[
    d_{\mathcal A}(fg)
    \le \|g\|_\infty d_{\mathcal A}(f)
       +\|f\|_\infty d_{\mathcal A}(g).               \tag{0.5}
   \]

   Weak convergence has no corresponding control of the synchronized
   product.

4. **One orthonormal sequence disproves (WB).**  On iid Rademacher signs
   \(r_0,r_1,\ldots\), with \(n\ge1\), put

   \[
     h_{2n-1}=r_n,\qquad h_{2n}=r_0r_n.               \tag{0.6}
   \]

   The whole sequence \((h_m)\) is orthonormal, hence bounded and weakly
   null.  Yet every pair has the fixed product

   \[
      h_{2n-1}h_{2n}=r_0.                             \tag{0.7}
   \]

   If (WB) held, (0.5) would put \(r_0\) in every \(\mathcal A_i\).
   Product deletion algebras have trivial intersection, equivalently
   \(\bigcap_iL^2(\mathcal A_i)=\mathbb C1\), contradicting the
   nonconstancy of \(r_0\).

5. **The obstruction is quantitative.**  For every subalgebra
   \(\mathcal A\),

   \[
     d_{\mathcal A}(r_0)
       \le d_{\mathcal A}(r_n)
          +d_{\mathcal A}(r_0r_n).                   \tag{0.8}
   \]

   Once a deletion coordinate \(i\) with
   \(d_{\mathcal A_i}(r_0)>0\) is selected, every pair contains a term with
   deletion defect at least
   \(d_{\mathcal A_i}(r_0)/2\).  Thus even a chart-dependent slow rate
   cannot help.

6. **Every finite fragment is nevertheless realizable.**  Given finitely
   many bounded functions, finitely many deletion indices, and
   \(\varepsilon>0\), one product chart makes all those functions
   \(\varepsilon\)-measurable after every listed deletion.  In (0.6), a
   finite chart simply stores \(r_0\) and the finitely many masks beyond all
   currently tested coordinate indices.  As the tests grow, the secret
   escapes to infinity.  An ultraproduct retains it in every standard
   deletion algebra; the standard coordinates cease to generate.  Finite
   satisfiability, countable saturation, and weak graph limits therefore do
   not produce a standard product chart.

7. **Linear and Gaussian scrambling do not repair multiplication.**
   An invertible \(\mathbb F_2\) change of basis preserves the relation
   \(e_n+(e_0+e_n)=e_0\); in every new coordinate used by the secret,
   exactly one member of every mask/pad pair uses that coordinate.  Gaussian
   orthogonal rotations flatten first-chaos coefficients, but the bounded
   sign version of (0.6) still satisfies (0.7), so (0.5) applies to every
   Gaussian product chart as well.

8. **Stationarity removes the fixed-secret example but leaves the main
   theorem.**  For same-time orbits,

   \[
    P(U^nf_1,\ldots,U^nf_k)
       =U^nP(f_1,\ldots,f_k),                         \tag{0.9}
   \]

   so a strong fixed limit of a rowwise polynomial is constant in an
   ergodic system.  Theorem 7.2 proves an analogous rigidity for finite
   products with distinct signed integer slopes and unimodular observables.
   But a product chart satisfying (WB) for one countable dense stationary
   family is equivalent to (SC) in R-635, hence is theorem-strength.

The general weak-null route is therefore closed by (0.6).  The stationary
orbit specialization is not refuted, but weak nullity by itself supplies no
probability-algebra realization beyond the already open one-chart problem.

---

## 1. The exact Hilbert complement theorem

### Theorem 1.1 (orthonormal-basis complements)

Let \(H=\mathbb C1\oplus H_0\) be a separable Hilbert space, and let
\((x_n^{(q)})_{n\ge1}\) be a countable collection of weakly-null sequences
in \(H_0\).  There are commuting orthogonal projections \(Q_i\) such that

\[
 \bigcap_{i\ge1}\operatorname {ran}Q_i=\mathbb C1     \tag{1.1}
\]

and

\[
 \|(I-Q_i)x_n^{(q)}\|\longrightarrow0
 \quad\text{for every fixed }q,i.                    \tag{1.2}
\]

In fact, if \((e_i)\) is any orthonormal basis of \(H_0\), one may take

\[
 Q_i1=1,\qquad
 Q_i x=x-\langle x,e_i\rangle e_i\quad(x\in H_0).    \tag{1.3}
\]

#### Proof

The rank-one projections onto \(\mathbb Ce_i\) are mutually orthogonal, so
the \(Q_i\)'s commute.  A vector lying in every range is orthogonal to every
\(e_i\), hence belongs to \(\mathbb C1\).  Finally,

\[
 \|(I-Q_i)x_n^{(q)}\|
 =|\langle x_n^{(q)},e_i\rangle|\to0                 \tag{1.4}
\]

by weak convergence. \(\square\)

The same proof permits a decomposition of \(H_0\) into finite-dimensional
blocks \(K_i\): projection onto a fixed finite-dimensional space is compact
and sends bounded weakly-null sequences to norm-null sequences.  Finite
rank is the decisive feature.

### 1.1 Why these are not conditional expectations

An orthogonal projection \(E\) on \(L^2(X)\) is a conditional expectation
onto a probability subalgebra only under strong order and multiplication
constraints.  Its range must contain constants, be closed under conjugation
and bounded lattice operations, and its bounded part must be an algebra.
The generic hyperplane

\[
 \mathbb C1\oplus e_i^\perp                          \tag{1.5}
\]

has none of these properties.  Even when \(e_i\) is a sign, multiplying two
vectors in (1.5) can recreate \(e_i\).

A nontrivial binary product coordinate also does not have a rank-one
deletion defect.  If \(r_i\) is that bit and \(\mathcal A_i\) contains all
other bits, then

\[
 L^2\ominus L^2(\mathcal A_i)=r_iL^2(\mathcal A_i), \tag{1.6}
\]

an infinite-dimensional space.  Atomless coordinates only enlarge this
defect.  Thus Theorem 1.1 is the correct linear analogue and simultaneously
explains why it cannot be transferred by choosing a clever ONB.

---

## 2. Hoeffding energy of a product deletion

Let

\[
 \Omega=\prod_{j\ge1}(\Omega_j,\mu_j),\qquad
 K_j=L^2_0(\Omega_j,\mu_j).                           \tag{2.1}
\]

The incomplete tensor product has the orthogonal Hoeffding decomposition

\[
 L^2(\Omega)
 =\bigoplus_{S\Subset\mathbb N}H_S,\qquad
 H_\varnothing=\mathbb C1,\qquad
 H_S=\bigotimes_{j\in S}K_j.                         \tag{2.2}
\]

Here \(S\Subset\mathbb N\) means that \(S\) is finite, and unused
coordinates carry the constant vector.  If

\[
 f=\sum_{S\Subset\mathbb N}f_S,\qquad f_S\in H_S,    \tag{2.3}
\]

then deletion of coordinate \(i\) gives

\[
 E_{\mathcal A_i}f
   =\sum_{i\notin S}f_S                              \tag{2.4}
\]

and therefore

\[
 \boxed{\quad
 d_{\mathcal A_i}(f)^2
   =\sum_{\substack{S\Subset\mathbb N\\ i\in S}}\|f_S\|_2^2.
 \quad}                                               \tag{2.5}
\]

Equivalently, if \(f^{(i)}\) is obtained by conditionally resampling the
\(i\)-th coordinate,

\[
 \mathbb E|f-f^{(i)}|^2=2d_{\mathcal A_i}(f)^2.      \tag{2.6}
\]

For fair binary coordinates, \(K_j=\mathbb Cr_j\) and \(H_S\) is spanned
by the Walsh character

\[
 r_S=\prod_{j\in S}r_j.                              \tag{2.7}
\]

Then

\[
 d_{\mathcal A_i}(r_S)^2
 =\mathbf 1_{\{i\in S\}}.                            \tag{2.8}
\]

Formula (2.5) is the exact nonlinear replacement for the single coefficient
in (1.4).  The spaces removed at different coordinates overlap:
\(H_S\) is removed by every \(i\in S\).  Multiplication also couples them,
since

\[
 r_Sr_R=r_{S\triangle R}.                            \tag{2.9}
\]

Two high, moving Walsh sectors can therefore cancel their moving parts and
leave a fixed low sector.  Weak convergence controls each fixed linear
coefficient; it does not control this diagonal cancellation.

---

## 3. Conditional-expectation defects form a differential seminorm

### Lemma 3.1 (Leibniz bound)

For a probability subalgebra \(\mathcal A\) and bounded \(f,g\),

\[
 d_{\mathcal A}(fg)
 \le \|g\|_\infty d_{\mathcal A}(f)
    +\|f\|_\infty d_{\mathcal A}(g).                 \tag{3.1}
\]

#### Proof

Put \(a=E_{\mathcal A}f\) and \(b=E_{\mathcal A}g\).  The product \(ab\)
is \(\mathcal A\)-measurable, so the best-approximation property of
conditional expectation and contractivity on \(L^\infty\) give

\[
 \begin{aligned}
 d_{\mathcal A}(fg)
 &\le\|fg-ab\|_2\\
 &\le\|(f-a)g\|_2+\|a(g-b)\|_2\\
 &\le\|g\|_\infty d_{\mathcal A}(f)
      +\|f\|_\infty d_{\mathcal A}(g).
                                                               \tag{3.2}
 \end{aligned}
\]

\(\square\)

Iteration gives, for \(\|f_j\|_\infty\le1\),

\[
 d_{\mathcal A}\left(\prod_{j=1}^k f_j\right)
 \le\sum_{j=1}^k d_{\mathcal A}(f_j).                \tag{3.3}
\]

More generally, every polynomial on a fixed bounded polydisc has a finite
coordinatewise Lipschitz constant \(L_P\), and

\[
 d_{\mathcal A}\bigl(P(f_1,\ldots,f_k)\bigr)
 \le L_P\sum_{j=1}^k d_{\mathcal A}(f_j).            \tag{3.4}
\]

### Corollary 3.2 (fixed nonlinear secrets enter the common core)

Let \((\mathcal A_i)\) be probability subalgebras.  Suppose
\(\|f_n^{(j)}\|_\infty\le1\) for \(1\le j\le k\), and

\[
 \prod_{j=1}^k f_n^{(j)}\longrightarrow S
 \quad\text{in }L^2.                                 \tag{3.5}
\]

If

\[
 d_{\mathcal A_i}(f_n^{(j)})\longrightarrow0
 \quad\text{for every fixed }i,j,                    \tag{3.6}
\]

then

\[
 S\in\bigcap_iL^2(\mathcal A_i).                    \tag{3.7}
\]

Quantitatively,

\[
 d_{\mathcal A_i}(S)
 \le\left\|S-\prod_{j=1}^k f_n^{(j)}\right\|_2
    +\sum_{j=1}^k d_{\mathcal A_i}(f_n^{(j)}).       \tag{3.8}
\]

#### Proof

The distance to a closed subspace is 1-Lipschitz.  Apply (3.3) to the
product and pass to the limit. \(\square\)

Thus a family with scalar common core cannot asymptotically recover every
input of a fixed-arity product decoder, or of a polynomial/uniformly
Lipschitz decoder covered by (3.4), whose output converges strongly to a
nonconstant secret.  This conclusion uses no independence and no product
coordinates.  It applies to arbitrary subalgebras.

The fixed arity is important.  If \(k=k_n\to\infty\), the right side of
(3.3) is a growing sum.  Individual deletion errors can tend to zero while
their sum does not.  Growing-arity hierarchical secrets therefore remain a
stress rather than a contradiction.

---

## 4. One orthonormal Boolean sequence defeats every chart

Let \((r_j)_{j\ge0}\) be iid fair signs on
\(\{-1,1\}^{\mathbb N_0}\).  This is a standard nonatomic probability
space.  It can be identified with any atomless uniform product space.

For \(n\ge1\), define

\[
 m_n=r_n,\qquad p_n=r_0r_n                           \tag{4.1}
\]

and interleave

\[
 h_{2n-1}=m_n,\qquad h_{2n}=p_n.                    \tag{4.2}
\]

### Theorem 4.1 (orthonormal paired-secret obstruction)

The sequence \((h_j)_{j\ge1}\) is a uniformly bounded centered orthonormal
sequence.  There do not exist probability subalgebras
\((\mathcal A_i)_{i\ge1}\) satisfying

\[
 \bigcap_iL^2(\mathcal A_i)=\mathbb C1               \tag{4.3}
\]

and

\[
 d_{\mathcal A_i}(h_j)\longrightarrow0
 \quad(j\to\infty)                                   \tag{4.4}
\]

for every fixed \(i\).  In particular, no product chart satisfies (4.4).

#### Proof

The Walsh indices of the functions in (4.1) are

\[
 \{e_n,e_0+e_n:n\ge1\},                              \tag{4.5}
\]

which are distinct nonzero vectors over \(\mathbb F_2\).  The corresponding
characters are orthonormal.  They are signs and have mean zero, proving the
first assertion and, in particular, weak nullity.

Every pair satisfies

\[
 m_np_n=r_0.                                         \tag{4.6}
\]

Fix \(i\).  Lemma 3.1 gives for every \(n\)

\[
 d_{\mathcal A_i}(r_0)
 \le d_{\mathcal A_i}(m_n)+d_{\mathcal A_i}(p_n).   \tag{4.7}
\]

If (4.4) held, both terms on the right would tend to zero along the paired
indices, so \(r_0\in L^2(\mathcal A_i)\).  This holds for every \(i\),
contradicting (4.3). \(\square\)

The direct closedness argument is also useful.  Put

\[
 a_{i,n}=E_{\mathcal A_i}m_n,\qquad
 b_{i,n}=E_{\mathcal A_i}p_n.                        \tag{4.8}
\]

These functions are \(\mathcal A_i\)-measurable and bounded by one.  Then

\[
 \begin{aligned}
 \|r_0-a_{i,n}b_{i,n}\|_2
 &=\|m_np_n-a_{i,n}b_{i,n}\|_2\\
 &\le\|(m_n-a_{i,n})p_n\|_2
      +\|a_{i,n}(p_n-b_{i,n})\|_2\\
 &\le d_{\mathcal A_i}(m_n)+d_{\mathcal A_i}(p_n)
 \longrightarrow0.                                 \tag{4.9}
 \end{aligned}
\]

Closedness of \(L^2(\mathcal A_i)\) puts \(r_0\) in that space.

Quantitatively, (4.7) implies

\[
 \max\{d_{\mathcal A_i}(m_n),d_{\mathcal A_i}(p_n)\}
 \ge {1\over2}d_{\mathcal A_i}(r_0)                 \tag{4.10}
\]

for every \(n\).  Since (4.3) makes \(r_0\) nonmeasurable in at least one
\(\mathcal A_i\), (4.10) gives a fixed positive limsup along the scalar
interleaving.

### 4.1 The moving one-time pad was only half the row

The sequence \(p_n=r_0r_n\) alone is rechartable.  The triangular
\(\mathbb F_2\) change

\[
 \xi_0=r_0,\qquad \xi_n=r_0r_n\quad(n\ge1)           \tag{4.11}
\]

is invertible and Haar preserving, so \(p_n=\xi_n\) is eventually
measurable after every fixed deletion.

The obstruction appears only when the raw masks \(m_n=r_n\) are required
simultaneously.  Recovering both a mask and its pad recovers the fixed key.
This is why marginal weak nullity, even orthogonality of the entire scalar
list, does not see the failure.

### 4.2 It is already a martingale-difference obstruction

Let

\[
 \mathcal F_n=\sigma(r_0,r_1,\ldots,r_n).            \tag{4.12}
\]

Both \(m_n\) and \(p_n\) lie in
\(L^2(\mathcal F_n)\ominus L^2(\mathcal F_{n-1})\).  Hence the counterexample
already consists of uniformly bounded martingale differences.  Their
product falls back to the initial algebra:

\[
 m_np_n=r_0\in\mathcal F_0.                          \tag{4.13}
\]

Allocating orthogonal martingale-difference spaces to Hilbert coordinates
therefore does not produce probability-algebra complements.  Multiplication
remembers the common past.

---

## 5. Finite Maharam realization and the escape to infinity

The negative theorem is not visible at any fixed finite depth.

### Lemma 5.1 (every finite observable/deletion fragment is realizable)

Let \(f_1,\ldots,f_m\in L^\infty(X)\), let
\(I\subset\mathbb N\) be finite, and let \(\varepsilon>0\).  There is a
generating atomless product chart with deletion algebras \(\mathcal A_i\)
such that

\[
 d_{\mathcal A_i}(f_j)<\varepsilon
 \quad(j\le m,\ i\in I).                             \tag{5.1}
\]

#### Proof

Choose simple functions \(s_j\) on one finite joint partition
\(\mathcal Q\) such that

\[
 \|f_j-s_j\|_2<\varepsilon.                          \tag{5.2}
\]

Choose a reference uniform coordinate \(u_k\) with \(k\notin I\), and cut
it into intervals having exactly the atom probabilities of
\(\mathcal Q\).  Call the resulting partition \(\mathcal W\).  Atomwise
isomorphisms between the atoms of \(\mathcal Q\) and \(\mathcal W\) give a
full measure-space isomorphism \(h:X\to[0,1]^{\mathbb N}\) with

\[
 h\mathcal Q=\mathcal W.                             \tag{5.3}
\]

Thus every \(s_j\) is measurable with respect to
\(h^{-1}\mathcal C_i\) for \(i\in I\).  Conditional expectation is the
best \(L^2\) approximation, so

\[
 d_{h^{-1}\mathcal C_i}(f_j)
 \le\|f_j-s_j\|_2<\varepsilon.                       \tag{5.4}
\]

The atomwise maps are isomorphisms on each atom, so the pulled-back product
coordinates still generate all of \(\mathcal B\). \(\square\)

For a finite fragment of (4.2), one can do even better.  A coordinate
permutation places \(r_0,r_1,\ldots,r_N\) strictly beyond every index in
\(I\).  Then the requested deletion defects are exactly zero.

### 5.1 Why a dyadic back-and-forth does not converge

As \(I\) grows, the finite construction must keep moving the secret
coordinate beyond the protected head.  If the charts stabilized to an
actual automorphism, Theorem 4.1 would apply to its deletion algebras and
give a contradiction.  Therefore at least one of the following must occur:

* old coordinate labels are moved by a nonvanishing amount;
* the charts fail to be Cauchy together with their inverses;
* the limiting graph becomes nondeterministic;
* the standard output coordinates fail to generate the source.

This is a coordinate typewriter, now forced by the exact identity (4.6).
Unlike a small-support typewriter, its obstruction has fixed \(L^2\) size.

### 5.2 Continuous logic and ultraproducts

Every finite set of pointwise conditions

\[
 d_{\mathcal A_i}(h_j)<\varepsilon                   \tag{5.5}
\]

is satisfiable by Lemma 5.1.  An ultraproduct of the finite charts can place
\(r_0\) in a coordinate whose index is larger than every standard integer.
Then every standard deletion complement contains \(r_0\):

\[
 r_0\in\bigcap_{i\in\mathbb N}L^2(\mathcal A_i^{\mathcal U}).       \tag{5.6}
\]

The standard coordinates do not generate the ultraproduct probability
algebra.  The missing generation/scalar-intersection assertion is exactly
what rules out (5.6), and it is not recovered by taking a separable graph
limit.  Countable saturation realizes the finitely satisfiable deletion
conditions by adding a nonstandard tail; it does not turn them into one
standard product chart.

### 5.3 Subsequences and blocking

Selecting only the masks or only the pads destroys the paired identity and
produces an easily rechartable subsequence.  Banach--Saks, gliding-hump, and
martingale-difference extraction have exactly this weakness: they may thin
away one side of each synchronized pair.

Blocking without subsequences does not help.  Regard

\[
 v_n=(m_n,p_n)\in L^2\oplus L^2.                    \tag{5.7}
\]

The vector sequence is weakly null, but componentwise asymptotic
\(\mathcal A_i\)-measurability still gives (4.9).  Any block scheme which
retains enough information to recover both entries retains the fixed secret.

---

## 6. Linear, Gaussian, parity, and chaos audits

### 6.1 Invertible \(\mathbb F_2\) scramblings

Let

\[
 V=\bigoplus_{j\ge0}\mathbb F_2e_j.                  \tag{6.1}
\]

A continuous invertible linear rechart of the binary product selects a
Hamel basis \(B=(b_i)\) of \(V\).  A Walsh character indexed by \(v\in V\)
uses new coordinate \(i\) exactly when the \(i\)-th coefficient of \(v\)
in \(B\) is one.

Write \([v]_B\) for this finite coefficient vector.  The mask, pad, and
secret indices obey

\[
 [e_n]_B+[e_0+e_n]_B=[e_0]_B.                       \tag{6.2}
\]

The nonzero vector \([e_0]_B\) uses at least one coordinate \(i\).  At every
such \(i\), exactly one of the two vectors on the left of (6.2) uses \(i\).
By (2.8), one member of every pair then has deletion energy one.  This is
the linear shadow of Theorem 4.1.

Uniform random linear scrambling is not a low-influence compiler.  In
dimension \(d\), the coordinates of any fixed nonzero vector are uniform
over the \(2^d-1\) nonzero coefficient vectors.  Hence

\[
 \Pr\{\text{a fixed new coordinate is used}\}
 ={2^{d-1}\over2^d-1}\longrightarrow {1\over2}.      \tag{6.3}
\]

The checker verifies (6.2) for all
\(|\operatorname {GL}(4,2)|=20160\) ordered bases and (6.3) by exact
counting.

### 6.2 Gaussian rotations

For first-chaos Gaussian variables, an orthogonal rotation is the Hilbert
construction: spreading one vector through a growing finite block makes
each fixed scalar coefficient small.  Threshold functions can inherit
small individual Gaussian influences under specially chosen rotations.

This does not touch the algebraic obstruction.  On iid standard Gaussians
\((Z_j)\), put

\[
 S=\operatorname {sgn}Z_0,\qquad
 M_n=\operatorname {sgn}Z_n,\qquad
 P_n=SM_n.                                           \tag{6.4}
\]

The interleaving of \(M_n,P_n\) is again the sequence in Theorem 4.1.
Every Gaussian product chart is still a probability-algebra chart, so
(3.1) forces \(S\) into the common core if both rows are flattened.
Orthogonal randomization controls the first Wiener chaos, not all bounded
products of it.

### 6.3 Moving parity and majority point in opposite directions

The prefix parity

\[
 q_n=\prod_{j=1}^nr_j                                \tag{6.5}
\]

has maximal influence from every original coordinate \(j\le n\).  Yet the
triangular Haar automorphism

\[
 \xi_n=q_n,\qquad
 r_1=\xi_1,\qquad r_n=\xi_{n-1}\xi_n\ (n\ge2)        \tag{6.6}
\]

makes \(q_n\) a fresh coordinate.  Thus for every fixed deletion index it
is eventually measurable.

By contrast, majority of the first \(2m+1\) iid signs already has raw
coordinate influence of order \(m^{-1/2}\), since deletion matters only
when the other \(2m\) votes tie.  Parity can be repaired by an algebraic
rechart, while majority diffuses influence in the displayed chart.  Neither
behavior follows from weak nullity alone.

### 6.4 A single quadratic chaos defeats every linear chart

Take iid fair bits \(x_j,y_j\), and define

\[
 b_m=(-1)^{\sum_{j=1}^m x_jy_j}.                     \tag{6.7}
\]

For each pair \((x_j,y_j)\), the four Walsh coefficients of
\((-1)^{x_jy_j}\) have magnitude \(1/2\).  Therefore \(b_m\) has a flat
Walsh spectrum on the \(2m\)-dimensional space

\[
 W_m=\operatorname {span}
 \{x_1,y_1,\ldots,x_m,y_m\}:                         \tag{6.8}
\]

all \(2^{2m}\) coefficients have magnitude \(2^{-m}\).  In particular,
every fixed Walsh coefficient tends to zero.  Density of Walsh polynomials
and \(|b_m|=1\) show

\[
 b_m\overset{w}{\longrightarrow}0.                  \tag{6.9}
\]

Subtracting the mean \(2^{-m}\) makes each term centered without changing
any deletion defect.

After a fixed invertible linear rechart, the spectrum is uniform on the
increasing spaces \(A(W_m)\), whose union is all of \(V\).  For every fixed
new coordinate \(i\), its coefficient functional is nonzero on \(A(W_m)\)
for all sufficiently large \(m\).  Exactly half of that subspace then uses
\(i\), so

\[
 d_{\mathcal A_i}(b_m)^2={1\over2}
 \quad\text{eventually}.                             \tag{6.10}
\]

Thus one bounded weakly-null quadratic-chaos sequence defeats every linear
\(\mathbb F_2\) rechart.  This is not a no-go for arbitrary nonlinear
measure-algebra charts; Theorem 4.1 supplies that stronger conclusion by
using the paired sequence.

---

## 7. What stationarity changes

Let \(U\) be the Koopman unitary of an invertible probability
automorphism.  Mixing makes \(U^nf\) weakly null for every centered
\(f\in L^2\).

### Lemma 7.1 (same-time rowwise secrets are invariant)

Let \(f_1,\ldots,f_k\in L^\infty\), and let \(P\) be a fixed polynomial in
the variables and their conjugates.  Then

\[
 P(U^nf_1,\ldots,U^nf_k)
 =U^nP(f_1,\ldots,f_k).                              \tag{7.1}
\]

If the left side converges strongly in \(L^2\) to \(S\) and \(T\) is
ergodic, then \(S\) is constant.

#### Proof

The identity follows because \(U\) is multiplicative and commutes with
conjugation.  Put \(F=P(f_1,\ldots,f_k)\).  If \(U^nF\to S\) strongly, then

\[
 \|UF-F\|_2
 =\|U^{n+1}F-U^nF\|_2\longrightarrow0.               \tag{7.2}
\]

Hence \(UF=F\), so \(F\) and \(S=F\) are invariant and therefore constant.
\(\square\)

This proves that the fixed-key relation (4.6) cannot be recreated by a
finite collection of same-time or fixed-offset orbit sequences in a mixing
system: fixed offsets are absorbed into the \(f_j\)'s before applying
(7.1).

Different signs or integer speeds require a slightly stronger calculation.

### Theorem 7.2 (finite signed-slope strong-secret rigidity)

Assume \(T\) is weakly mixing, as every mixing transformation is.  Let
\(c_1,\ldots,c_k\) be distinct nonzero integers, and let
\(F_1,\ldots,F_k\in L^\infty\) satisfy

\[
 |F_j|=1\quad\text{almost surely}.                   \tag{7.3}
\]

If

\[
 X_n=\prod_{j=1}^kU^{c_jn}F_j
 \longrightarrow S\quad\text{strongly in }L^2,      \tag{7.4}
\]

then \(S\) is constant.

Repeated slopes may be grouped by multiplying their observables, and fixed
offsets may be absorbed into the corresponding \(F_j\).  Thus the theorem
includes arbitrary finite lists of fixed offsets and signs.

If a zero-slope factor \(F_0\) is also present, divide the strong limit by
that fixed unimodular factor and apply the theorem to the nonzero slopes.
The exact conclusion is then

\[
 S=\lambda F_0.                                      \tag{7.4a}
\]

Thus every nonconstant part of the limit was already carried by an
explicit fixed reader.  Such a nonzero zero-slope row is not weakly null,
so it is absent from the weak-null orbit problem.

#### Proof

Induct on \(k\).  For \(k=1\), strong convergence of the orbit under
\(U^{c_1}\) gives, as in (7.2),

\[
 U^{c_1}F_1=F_1.                                    \tag{7.5}
\]

Weak mixing makes \(U^{c_1}\) ergodic, so \(F_1\), and hence \(S\), is
constant.

Assume the result for \(k-1\).  Since all functions in (7.4), and therefore
the strong limit \(S\), are unimodular, multiplication is \(L^2\)-continuous
on this bounded set.  Form

\[
 Y_n=U^{c_1}X_n\,\overline{X_{n+1}}
 \longrightarrow U^{c_1}S\,\overline S.             \tag{7.6}
\]

The \(j=1\) factors cancel.  For \(j\ge2\),

\[
 U^{c_jn+c_1}F_j\,
 \overline{U^{c_j(n+1)}F_j}
 =U^{c_jn}
   \left(U^{c_1}F_j\,\overline{U^{c_j}F_j}\right).   \tag{7.7}
\]

Thus \(Y_n\) is a product of \(k-1\) unimodular orbit waves with the
distinct nonzero slopes \(c_2,\ldots,c_k\).  The induction hypothesis says
that its strong limit is constant:

\[
 U^{c_1}S\,\overline S=\lambda.                     \tag{7.8}
\]

Hence \(S\) is an eigenfunction of \(U^{c_1}\).  Weak mixing excludes
nonconstant eigenfunctions for every nonzero power, so \(S\) is constant.
\(\square\)

Under a merely totally ergodic but non-weakly-mixing system, the conclusion
can already fail through nontrivial eigenfunctions; no exhaustive
classification of all strong product-wave limits is asserted here.

### 7.1 The stationary Boolean-basis principle is exactly (SC)

Choose a countable unital conjugation-closed algebra
\(\mathscr D=\{f_q:q\ge1\}\subset L^\infty(X)\) dense in \(L^2(X)\).
For a mixing \(T\), every centered sequence

\[
 U^n(f_q-\mathbb Ef_q)                               \tag{7.9}
\]

is bounded and weakly null.

Suppose one product chart has deletion algebras \(\mathcal A_i\) with

\[
 d_{\mathcal A_i}(U^nf_q)\longrightarrow0
 \quad(q,i\text{ fixed}).                            \tag{7.10}
\]

Since \(I-E_{\mathcal A_i}\) is an orthogonal projection, density extends
(7.10) to every \(f\in L^2\).  In the orientation of R-635 this is exactly

\[
 U^{-n}E_{\mathcal A_i}U^n\longrightarrow I
 \quad\text{strongly}.                               \tag{7.11}
\]

For indicators, (7.11) is equivalent to vanishing conditional entropy, so
it is exactly (SC).  Conversely, (SC) gives (7.10) for every bounded
observable.  Therefore:

\[
 \boxed{\quad
 \text{stationary weak-null Boolean basis for a dense family}
 \iff \text{the R-635 one-chart property.}
 \quad}                                               \tag{7.12}
\]

By Theorem 1.2 of R-635, either side of (7.12) implies mixing of every
finite order, including arbitrary signed pairwise-separated rows.

Multiplicative closure of \(\mathscr D\) proves the rigidity identity (7.1)
and blocks the elementary fixed-secret counterexample.  It does not realize
the conditional expectations in (7.10).  That realization remains
theorem-strength.

---

## 8. Remaining stresses

### 8.1 Typewriters

A bounded typewriter supported on sets of measure tending to zero is
norm-null, so it trivially has vanishing deletion defects.  The relevant
typewriter here is the nonvanishing coordinate escape in Section 5: every
finite chart stores the key beyond the tested head.  Its graph sequence
need not converge to a graph, and any ultralimit keeps an extra tail
variable.

### 8.2 Repeated hierarchical secrets

If a fixed finite number of bounded row variables reconstructs the same
nonconstant secret with error tending to zero, Corollary 3.2 rules out a
scalar common deletion core.  If the number of shares or the decoder
Lipschitz constant grows with \(n\), the exact ledger becomes

\[
 d_{\mathcal A}(S)
 \le \text{decoding error}
    +L_n\sum_{j=1}^{k_n}d_{\mathcal A}(f_n^{(j)}).    \tag{8.1}
\]

Pointwise vanishing of every fixed share influence need not make the right
side vanish.  Majority and robust codes live in this growing-arity sector.
No fixed-secret contradiction follows without a uniform row-sum bound.

### 8.3 Zero-entropy mixing names and nonstandard filtrations

For a finite zero-entropy generator
\(\mathcal P=(P_a)_{a=1}^M\), every remote future half-line is the whole
algebra.  The heat-bath summability theorem of R-635 proves that, for a
proper deletion algebra,

\[
 \sum_{n\ge0}\sum_{a=1}^M
 d_{\mathcal A}(U^n1_{P_a})^2=\infty.               \tag{8.2}
\]

The inner sum is exactly the conditional iid-resampling mismatch of the
partition.  Thus a dyadic or martingale allocation choosing a summable
accuracy schedule has already made the deletion algebra full.

Split-word and Tsirelson-brick filtrations provide the complementary
compatibility warning: finite independent innovations and finite Maharam
splittings need not assemble into one product-type filtration.  They are
not stationary counterexamples to (7.12).  They show why a finite
martingale-difference presentation is not a proof of product generation.

### 8.4 General weakly-null sequences versus orbit sequences

Theorem 4.1 settles the general functional-analytic question negatively.
Its two row components share a stationary key which is not translated with
the masks.  Orbit families cannot have that form: products, conjugates, and
fixed-offset combinations move covariantly as in Section 7.

This extra covariance is a real restriction, not a solution.  Weak
nullity records only all fixed linear tests.  The desired chart controls
the quadratic conditional energies (2.5) simultaneously and must preserve
the full multiplicative orbit algebra.  Establishing that control from
mixing is exactly the missing implication in (7.12).

---

## 9. Final classification

The route separates cleanly into three levels:

\[
 \begin{array}{c}
 \text{Hilbert weak nullity}\\
 \Downarrow\ \text{automatic rank-one ONB complements}\\[1mm]
 \text{arbitrary Boolean weak-null families}\\
 \mathbin{\not\Downarrow}\ \text{product deletions, by Theorem 4.1}\\[1mm]
 \text{stationary mixing orbit families}\\
 \Longleftrightarrow\ \text{R-635 (SC), still theorem-strength.}
 \end{array}                                         \tag{9.1}
\]

Random linear or Gaussian scrambling handles selected linear sectors but
cannot override the Leibniz inequality.  Martingale differences do not
help, because two innovations can multiply into their common past.  Direct
dyadic back-and-forth realizes every finite fragment but sends a nontrivial
key to infinity.  Continuous-logic compactness realizes that key in a
nonstandard tail and loses standard generation.

The strongest positive new statement is the signed-slope rigidity theorem:
finite stationary unimodular rows cannot recreate the nonstationary fixed
secret used by the counterexample.  The strongest general statement is
negative: even one bounded orthonormal sequence need not admit any
trivial-common-core family of asymptotic probability-algebra complements.
The stationary chart problem remains exactly the one-chart wall, not a
consequence of weak-null Hilbert geometry.
