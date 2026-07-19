# R-625 — Mixing-preserving characteristic extensions and the Pinsker-core wall

**Status:** completed exact extension construction and obstruction audit. A
mixing-preserving ordinary characteristic tower exists, but its characteristic
factor is exactly the common Pinsker core and it does not lower the order. No
unrestricted induction step or counterexample is claimed.

## 0. Verdict

Let \(T\) be an invertible twofold-mixing automorphism of a standard
probability space. Assume that \(r\geq3\) is the least failed mixing order,
and retain fixed bounded readers, one arbitrary signed pairwise-separated row,
and a genuine nonproduct off-diagonal cluster joining whose proper marginals
are product.

There is one honest positive construction which is stronger than static
satedness.

* If \(\Pi=\Pi(T)\) is the completed Pinsker algebra, then the relative
  Rokhlin--Sinai/K theorem gives an **ordinary**, fixed-arity characteristic
  identity along every pairwise-separated integer row. It is not a Cesaro
  theorem.
* For every \(d\geq1\), the relatively independent power

  \[
  Y_d=X\mathop{\times}_{\Pi}\cdots
      \mathop{\times}_{\Pi}X
  \]

  is twofold mixing, is relatively K over the common copy of \(\Pi\), and has
  absolute Pinsker factor equal to that common copy. The doubling tower
  \(Y_{2d}=Y_d\times_{\Pi}Y_d\), and its countable inverse limit, remain
  twofold mixing. Projection to any one copy reflects the bad correlation
  exactly. On every \(Y_d\), the common Pinsker factor is characteristic for
  the ordinary row limit.

This construction satisfies the literal preservation and reflection
requirements, but it cannot force product. The projected fixed readers have
exactly their old Pinsker conditional expectations, and those already carry
the full defect. More generally, for every extension \(\pi:Y\to X\),

\[
 \pi^{-1}\Pi(X)\subseteq\Pi(Y),
 \qquad
 E_Y(f\circ\pi\mid\Pi(Y))
   =E_X(f\mid\Pi(X))\circ\pi.                         \tag{0.1}
\]

The second identity is Pinsker-satedness; it holds for every system without
passing to an extension. In particular, once the problem has been reduced to
a zero-entropy mixing factor, **every lifted base reader lies in the Pinsker
factor of every extension**. No extension can make it orthogonal to that
factor.

The other natural towers fail for exact reasons.

1. Every finite graph joining is isomorphic to \(X\), and relative products
   over any graph coordinate have singleton fibres. Taking relative products
   before the graph limit therefore adds nothing.
2. Taking the cluster limit first creates a joining system which need not be
   mixing. Adding a Bernoulli product cannot repair this because the cluster
   remains a factor.
3. Relative products over a smaller response/compact factor need not preserve
   mixing. An explicit two-point compact extension has mixing Bernoulli total
   space and mixing Bernoulli base, but its relative square has an invariant
   fibre difference.
4. A stationary origin tag either has vanishing mass on the successive graph
   types, is an invariant nonmixing tag, or becomes a compact odometer in an
   inverse limit. Refresh noise restores mixing only by losing the same-type
   graph synchronization.
5. Standard energy increments maximize static projection energies. At every
   finite graph stage the complement determines each coordinate, so the graph
   response energy is already maximal. In the weak graph limit those moving
   recovery functions may disappear. No uniform tail estimate follows.

Two parity stresses show that these are structural gaps, not bookkeeping.
There are \(r\)-fold joinings of Bernoulli shifts with all proper coordinate
marginals product which are (i) nonergodic because of an invariant parity
phase, or (ii) themselves Bernoulli and K, with trivial compact, distal,
isotropy, and Pinsker factors, but still have a nonzero full-role correlation.
In the noisy case every one-coordinate response factor is the whole coordinate
algebra. Therefore even making the **joining system** mixing/K does not imply
coordinate relative independence. The missing input must use the literal
off-diagonal graph origin in a way not supplied by satedness.

The exact remaining statement is an origin-sensitive localization of at least
one response factor strictly below the Pinsker core, or a uniform pointwise
pleasantness estimate which implies that localization. Either statement is
already theorem-strength for the Rokhlin problem.

---

## 1. Input, normalization, and the genuine cluster

Write \(Uf=f\circ T\), and put
\([r]=\{0,\ldots,r-1\}\). After centering fixed bounded readers and taking an
ordinary subsequence, assume

\[
 c_m=\int_X\prod_{i=0}^{r-1}U^{n_i(m)}f_i\,d\mu
       \longrightarrow\rho\ne0,                      \tag{1.1}
\]

\[
 \min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty. \tag{1.2}
\]

There are finitely many temporal order types. Passing to a further ordinary
subsequence fixes one permutation \(\sigma\). A common row-dependent
translation then gives

\[
 0=t_0(m)<t_1(m)<\cdots<t_{r-1}(m),
 \qquad t_{a+1}(m)-t_a(m)\longrightarrow\infty,       \tag{1.3}
\]

with the original role labels carried by \(\sigma\). This is the only use of
ordering. It covers negative and interlaced original rows and does not replace
any reader.

Let

\[
 \lambda_m=(T^{n_0(m)},\ldots,T^{n_{r-1}(m)})_*\mu
   \longrightarrow\lambda.                            \tag{1.4}
\]

The convergence may be taken on a compact metric model or by diagonalizing on
a countable generating algebra. Least-order minimality gives

\[
 (\operatorname{pr}_J)_*\lambda=\mu^J
 \quad(J\subsetneq[r]),
 \qquad
 \int\prod_i f_i(x_i)\,d\lambda=\rho.                \tag{1.5}
\]

Every construction below keeps the finite graph laws (1.4) distinguished from
their weak limit. This distinction is essential.

## 2. Imported theorem ledger with exact hypotheses

### 2.1 Sated extensions

Fix a countable group \(G\) (here \(G=\mathbb Z\)). An idempotent class
\(\mathcal C\) of standard p.m.p. \(G\)-systems contains the one-point system
and is closed under measure isomorphisms, joinings, and inverse limits. Each
system \(X\) has a maximal \(\mathcal C\)-factor
\(\zeta^X_{\mathcal C}\).

A system \(X\) is \(\mathcal C\)-sated precisely when, for every p.m.p.
extension \(\pi:Y\to X\) and every \(f\in L^2(X)\),

\[
 E_Y(f\circ\pi\mid\zeta^Y_{\mathcal C})
 =E_X(f\mid\zeta^X_{\mathcal C})\circ\pi.            \tag{2.1}
\]

Equivalently, the base coordinate and the maximal \(\mathcal C\)-factor of
\(Y\) are relatively independent over the lifted maximal
\(\mathcal C\)-factor of \(X\). This is one extension/base identity; it is not
an \(r\)-coordinate characteristic formula.

The standard existence theorem says: for a standard p.m.p. \(G\)-system and
a **countable** family \((\mathcal C_j)\) of idempotent classes, there is a
standard extension simultaneously \(\mathcal C_j\)-sated for all \(j\).
One schedules a dense countable family \(f_k\), and at a scheduled pair
\((\mathcal C_j,f_k)\) chooses a further extension nearly maximizing

\[
 \mathsf e_{j,k}(Y/X)
 =\|E_Y(f_k\circ\pi\mid\zeta^Y_{\mathcal C_j})\|_2^2. \tag{2.2}
\]

The inverse limit and martingale convergence give (2.1). The supremum in
(2.2) is over all extensions. The theorem neither assumes nor concludes
mixing and contains no time-row estimate.

Restricting (2.2) to twofold-mixing extensions and using only twofold-mixing
stages does give a twofold-mixing inverse limit. Its conclusion is only
"sated against further mixing extensions." A self-joining or relative square
used in a pleasantness proof need not be mixing, so the restricted conclusion
cannot be substituted into the standard proof.

There is one important factor-closed special case. Let \(\mathcal Z_0\) be
the class of zero-entropy systems. It is closed under factors and countable
joinings as well as inverse limits. The standard joining lemma therefore
implies that **every** system is already \(\mathcal Z_0\)-sated. Its maximal
\(\mathcal Z_0\)-factor is the completed Pinsker factor, giving (0.1).
No extension construction is needed for this identity. This automatic
satedness uses factor-closure in addition to the idempotent-class axioms; it
is not asserted for a general idempotent class.

For completeness, the joining-lemma argument in this case is short. Given
\(\pi:Y\to X\) and bounded \(g\in L^\infty(\Pi(Y))\), form countably many
conditionally independent copies \(y_1,y_2,\ldots\) of \(Y\) over \(X\).
The conditional law of large numbers gives

\[
 {1\over N}\sum_{a=1}^N g(y_a)
 \longrightarrow E_Y(g\mid X)(x)\quad\text{in }L^2. \tag{2.3}
\]

Thus the factor generated by \(E_Y(g\mid X)\) is a factor of a countable
joining of copies of the zero-entropy factor \(\Pi(Y)\), and hence has zero
entropy. It is therefore contained in \(\Pi(X)\). For bounded \(f\),

\[
 \int_Y(f\circ\pi)g\,d\eta
 =\int_X f\,E_Y(g\mid X)\,d\mu
 =\int_Y(E_X(f\mid\Pi(X))\circ\pi)g\,d\eta.          \tag{2.4}
\]

Density of bounded \(g\in L^2(\Pi(Y))\) proves (0.1).

### 2.2 The relative Rokhlin--Sinai/K theorem

Let \(S\) be an invertible p.m.p. automorphism of a standard probability
space and let \(\mathcal P\) be a completed invariant factor. Assume that
\(S\) over \(\mathcal P\) is a relative K extension. In one exact filtration
formulation, there is an increasing filtration
\((\mathcal A_n)_{n\in\mathbb Z}\) such that

\[
 S^{-1}\mathcal A_n=\mathcal A_{n+1},\qquad
 \bigvee_n\mathcal A_n=\mathcal B,\qquad
 \bigcap_n\mathcal A_n=\mathcal P.                   \tag{2.5}
\]

Reversing all indices gives the equivalent opposite convention. No
finite-entropy hypothesis on the ambient system is needed. The relative
Rokhlin--Sinai theorem says that these hypotheses hold when
\(\mathcal P=\Pi(S)\), the completed Pinsker algebra.

The relative-K multiple-mixing theorem says that, for every **fixed finite**
\(k\geq2\), bounded \(h_1,\ldots,h_k\), and arbitrary signed integer arrays
\(a_j(m)\) satisfying

\[
 |a_i(m)-a_j(m)|\longrightarrow\infty\quad(i\ne j),  \tag{2.6}
\]

one has the ordinary conditional limit

\[
 \left\|
 E\!\left(\prod_{j=1}^k U^{a_j(m)}h_j\mid\mathcal P\right)
 -\prod_{j=1}^kU^{a_j(m)}E(h_j\mid\mathcal P)
 \right\|_2\longrightarrow0.                         \tag{2.7}
\]

This is the only imported characteristic theorem used positively here. Its
convergence is along the given row, not after averaging that row.

Relative K extensions are stable under finite relatively independent products
over their common base. For clarity, if \((\mathcal A_n)\) is a relative-K
filtration over \(\mathcal P\), then on a \(d\)-fold relative product use

\[
 \widetilde{\mathcal A}_n
   =\bigvee_{q=1}^d\operatorname{pr}_q^{-1}\mathcal A_n. \tag{2.8}
\]

The joins generate the product algebra. Conditional independence over
\(\mathcal P\) gives, for a finite tensor \(H=\prod_{q=1}^dh_q(x_q)\),

\[
 E(H\mid\widetilde{\mathcal A}_n)
   =\prod_{q=1}^d E(h_q\mid\mathcal A_n)(x_q).        \tag{2.9}
\]

As \(n\to-\infty\), reverse martingale convergence sends the right side to
\(\prod_qE(h_q\mid\mathcal P)\), a function of the common
\(\mathcal P\)-coordinate. Finite tensors are dense, so
\(\bigcap_n\widetilde{\mathcal A}_n=\mathcal P\). This proves the stated
stability without importing a product mixing assertion. The same construction
with countably many coordinates gives the countable conditional product:
every finite tensor has tail conditional expectation in \(\mathcal P\), and
finite tensors are dense.

### 2.3 What Furstenberg--Zimmer and pleasantness actually say

For an ergodic extension \(Y\to Z\) of standard p.m.p. systems, relative weak
mixing means that \(Y\times_ZY\) is ergodic. The Furstenberg--Zimmer inverse
theorem identifies failure of relative weak mixing with a nontrivial
intermediate relatively compact/isometric component (equivalently, a
nonconstant finite-rank \(L^\infty(Z)\)-module). Iterating gives a maximal
relatively distal factor over which the remaining extension is relatively
weakly mixing.

This is an ergodicity/compact-structure theorem. It does **not** assert
strong relative mixing along every \(n\to\infty\), preservation of mixing by a
relative square, or a pointwise characteristic formula for (1.1).

Standard pleasant-extension characteristic theorems concern averages such as

\[
 {1\over |F_N|}\sum_{g\in F_N}
       \prod_i f_i\circ T_i^{\phi_i(g)},              \tag{2.10}
\]

where the \(T_i\) are fixed commuting actions or homomorphism actions and
\((F_N)\) is a Folner sequence in a countable amenable group. Van der Corput
and the mean ergodic theorem first create fixed difference invariances;
satedness then converts them into coordinate relative independence. The
singletons representing the successive arbitrary rows in (1.1) are not a
Folner sequence. Thus (2.10) supplies no ordinary-row limit here.

## 3. Exact sequence response factors and their Pinsker location

For role \(i\), define the cluster response operator

\[
 R_i:L^2(X^{[r]\setminus\{i\}},\mu^{r-1})\longrightarrow L^2(X,\mu),
 \qquad
 R_iG(x_i)=E_\lambda(G(x_{\hat i})\mid x_i).          \tag{3.1}
\]

Let \(\mathcal B_i\) be the completed factor generated by all bounded
functions in the range of \(R_i\). Diagonal invariance of \(\lambda\) makes
\(\mathcal B_i\) \(T\)-invariant. By definition,

\[
 \int f(x_i)G(x_{\hat i})\,d\lambda
 =\int E(f\mid\mathcal B_i)(x_i)G(x_{\hat i})\,d\lambda. \tag{3.2}
\]

Applying (3.2) one coordinate at a time gives the exact simultaneous
sequence-specific characteristic identity

\[
 \int\prod_i h_i(x_i)\,d\lambda
 =\int\prod_i E(h_i\mid\mathcal B_i)(x_i)\,d\lambda. \tag{3.3}
\]

This is tautological as a characteristic construction, but its location is
not tautological.

### Proposition 3.1 (every response factor lies in Pinsker)

\[
 \mathcal B_i\subseteq\Pi(T)\qquad(0\leq i<r).       \tag{3.4}
\]

#### Proof

Let \(f\perp L^2(\Pi)\), and first take
\(G=\prod_{j\ne i}g_j\). Then

\[
 \langle f,R_iG\rangle
 =\lim_m\int U^{n_i(m)}f
             \prod_{j\ne i}U^{n_j(m)}g_j\,d\mu=0    \tag{3.5}
\]

by (2.7), since the \(i\)-th Pinsker projection is zero. Finite sums of
such tensors are dense and \(R_i\) is a contraction, so (3.5) holds for all
\(G\in L^2\). Therefore the range of \(R_i\), and hence the factor it
generates, lies in \(L^2(\Pi)\). \(\square\)

Proper product marginals say only that

\[
 R_iG=\int G\,d\mu^{r-1}                              \tag{3.6}
\]

whenever \(G\) omits at least one of the \(r-1\) complementary roles. They
give no restriction for a genuine all-complement response. Noisy parity in
Section 9 has all proper marginals product and nevertheless
\(\mathcal B_i\) equal to the full coordinate algebra for every \(i\).

Thus (3.4) recovers the exact zero-entropy localization. The missing step is
strict containment in a factor forced trivial by mixing.

## 4. A mixing-preserving ordinary characteristic tower

Disintegrate over the Pinsker factor \(p:X\to Z\):

\[
 \mu=\int_Z\mu_z\,d\nu(z).
\]

For \(d\geq1\), put

\[
 (Y_d,\eta_d,S_d)
 =\left(X^d,\int_Z\mu_z^{\otimes d}\,d\nu(z),T^{\times d}\right). \tag{4.1}
\]

The common \(Z\)-coordinate is denoted again by \(\Pi\).

### Lemma 4.0 (relative K leaves no zero-relative-entropy intermediate)

Let \(S:(Y,\eta)\to(Y,\eta)\) be relative K over an invariant factor
\(\mathcal P\). If

\[
 \mathcal P\subseteq\mathcal R\subseteq\mathcal B_Y,\qquad
 S^{-1}\mathcal R=\mathcal R,\qquad
 h_\eta(S,\mathcal R\mid\mathcal P)=0,               \tag{4.2a}
\]

then \(\mathcal R=\mathcal P\) modulo null sets.

#### Entropy proof and exact imported lemma

The standard relative Pinsker lemma says the following. If
\((\mathcal A_n)\) is a filtration satisfying (2.5), then the relative
Pinsker algebra of \(S\) over \(\mathcal P\) is contained in
\(\bigcap_n\mathcal A_n\). Its proof is the usual entropy-rate calculation:
for every finite partition of zero entropy relative to \(\mathcal P\), the
chain rule places that partition in every shifted past algebra; reverse
martingale convergence then places it in their intersection. This statement
requires only invertibility, standardness, invariance of \(\mathcal P\), and
the generating/tail identities (2.5).

Here \(\bigcap_n\mathcal A_n=\mathcal P\), while \(\mathcal P\) is of course
contained in the relative Pinsker algebra. Therefore the relative Pinsker
algebra is exactly \(\mathcal P\). An invariant intermediate
\(\mathcal R\) satisfying (4.2a) is a zero-relative-entropy factor, so it is
contained in that relative Pinsker algebra and hence in \(\mathcal P\).
The assumed reverse inclusion proves \(\mathcal R=\mathcal P\).
\(\square\)

Equivalently, every nontrivial invariant intermediate factor over
\(\mathcal P\) has positive relative entropy. This is the entropy form of
relative K and applies equally to the finite and countable conditional
products built from (2.8).

### Theorem 4.1 (Pinsker-square tower)

For every finite \(d\), and also for the countable conditional product
\(Y_\infty\):

1. \(Y_d\to Z\) is relative K;
2. \(S_d\) is twofold mixing;
3. \(\Pi(S_d)\) is exactly the common copy of \(\Pi(T)\);
4. for every fixed arity and every signed pairwise-separated row,

   \[
   \int\prod_i F_i\circ S_d^{n_i(m)}\,d\eta_d
   -\int\prod_i E(F_i\mid\Pi)
                 \circ S_d^{n_i(m)}\,d\eta_d\longrightarrow0; \tag{4.4}
   \]

5. projection \(\pi_q:Y_d\to X\) reflects every base correlation exactly.

#### Proof

Item 1 follows from the filtration (2.8). For bounded \(F,G\), the
\(k=2\) case of (2.7) gives

\[
 \int F(G\circ S_d^n)\,d\eta_d
 -\int E(F\mid\Pi)\,
       (E(G\mid\Pi)\circ T^n)\,d\nu\longrightarrow0. \tag{4.5}
\]

The factor \(Z\) is mixing because it is a factor of the mixing system \(X\).
The second term in (4.5) tends to
\((\int F\,d\eta_d)(\int G\,d\eta_d)\), proving item 2.

For item 3, let \(\mathcal Q\) be any absolute zero-entropy factor of
\(Y_d\). The join of two zero-entropy factors is zero entropy, so

\[
 h_{\eta_d}(S_d,\mathcal Q\vee\Pi)=0,\qquad
 h_{\eta_d}(S_d,\mathcal Q\vee\Pi\mid\Pi)=0.          \tag{4.6}
\]

Apply Lemma 4.0 to the relative-K extension \(Y_d\to Z\):
\(\mathcal Q\vee\Pi=\Pi\), hence \(\mathcal Q\subseteq\Pi\). Conversely,
\(\Pi\) itself has zero entropy. Taking \(\mathcal Q=\Pi(S_d)\) proves
\(\Pi(S_d)=\Pi\). This argument uses no finite total-entropy assumption.
Item 4 is (2.7), integrated. Finally,

\[
 \int_{Y_d}\prod_i(f_i\circ\pi_q)\circ S_d^{n_i(m)}\,d\eta_d
 =\int_X\prod_iU^{n_i(m)}f_i\,d\mu,                 \tag{4.7}
\]

which proves item 5.

For \(Y_\infty\), the countable filtration argument after (2.8) proves
relative K and hence the Pinsker identification. Alternatively, approximate
two bounded observables in \(L^2\) by observables from one common finite
\(Y_d\); the correlation error is uniform in \(n\), so finite-stage mixing
proves countable-stage mixing. \(\square\)

The alternating tower requested by the extension strategy is now literal:

\[
 Y_1=X,
 \qquad Y_{2^{q+1}}=Y_{2^q}\times_\Pi Y_{2^q}.       \tag{4.8}
\]

Every arrow is mixing-preserving, every stage reflects (1.1), and every stage
has the ordinary characteristic identity (4.4). However, for a lifted base
reader,

\[
 E_{Y_d}(f\circ\pi_q\mid\Pi)
   =E_X(f\mid\Pi(T))\circ p,                          \tag{4.9}
\]

so the characteristic main term in (4.4) is exactly the original Pinsker
correlation. By (1.1) and (2.7), it tends to \(\rho\), not zero.

The static energy at every stage is correspondingly frozen:

\[
 \|E_{Y_d}(f\circ\pi_q\mid\Pi)\|_2^2
 =\|E_X(f\mid\Pi(T))\|_2^2.                          \tag{4.10}
\]

There is no hidden energy increment left for the tower to harvest.

## 5. Why no extension can shrink the zero-entropy defect

Let \(\pi:(Y,S)\to(X,T)\) be any p.m.p. extension, mixing or not. Entropy
monotonicity gives

\[
 \pi^{-1}\Pi(T)\subseteq\Pi(S).                     \tag{5.1}
\]

Pinsker-satedness, the factor-closed case of (2.1), gives the sharper
projection identity (0.1). Therefore a bad correlation lifted to \(Y\) has
the same Pinsker characteristic term as it had on \(X\).

If \(X\) has zero entropy, then

\[
 \pi^{-1}\mathcal B_X\subseteq\Pi(S),               \tag{5.2}
\]

so every lifted base reader is already Pinsker-measurable. A relative
Pinsker factor over \(X\) contains the base by definition and is even less
useful. A Bernoulli or relative-Bernoulli product can add a K complement,
but it cannot remove (5.1), and (4.7) shows it cannot attenuate the lifted
defect.

If a twofold-mixing extension \(Y\) made an absolute compact, distal,
fixed-power isotropy, or escaping-sequence rigidity factor characteristic
for the lifted readers, it would finish the problem immediately: each such
absolute factor is trivial in a mixing system. For example, if
\(S^{q_m}g\to g\) strongly with \(|q_m|\to\infty\), mixing gives

\[
 \|g\|_2^2=\lim_m\langle g,S^{q_m}g\rangle
            =\left|\int g\right|^2,                  \tag{5.3}
\]

so \(g\) is constant. Compact orbit sectors are also trivial: choose a
strongly convergent subsequence with pairwise escaping exponents and compare
its Cauchy inner products using mixing. Nontrivial absolute distal factors
are excluded because a factor of a mixing system is mixing, whereas the first
nontrivial stage of a measure-distal tower is compact.

Relative compact/distal factors over \(\Pi\) may be nontrivial, but they
contain the common Pinsker core and do not annihilate (4.9).

## 6. Finite graph extensions and the limit-before-square obstruction

At a fixed \(m\), let

\[
 \Gamma_m=(X^r,\lambda_m,T^{\times r}).              \tag{6.1}
\]

The map

\[
 \Phi_m:x\longmapsto
 (T^{n_0(m)}x,\ldots,T^{n_{r-1}(m)}x)                \tag{6.2}
\]

is a system isomorphism from \(X\) to \(\Gamma_m\). Every coordinate map
\(\operatorname{pr}_i:\Gamma_m\to X\) is also an isomorphism. In particular,
\(\Gamma_m\) is mixing, but its fibres over any coordinate are Dirac, and

\[
 \Gamma_m\times_{X_i}\Gamma_m\cong\Gamma_m.          \tag{6.3}
\]

Alternating relatively independent finite graph extensions therefore add no
new randomness, factor, or satedness.

The finite response factors are maximally misleading. Given \(j\ne i\),

\[
 y_i=T^{n_i(m)-n_j(m)}y_j\quad\lambda_m\text{-a.s.}, \tag{6.4}
\]

so the complement determines the entire \(i\)-th coordinate and
\(\mathcal B_{i,m}=\mathcal B_X\) for every \(m\). The recovery function in
(6.4) moves with \(m\). Weak graph convergence does not make these functions
converge.

If one takes the weak limit first, \(\Gamma=(X^r,\lambda,T^{\times r})\) is a
genuine extension of a coordinate, but it is not known to be mixing. Mixing
is not closed under this weak joining limit. If \(\Gamma\) is nonmixing, then
\(\Gamma\times B\) with an independent Bernoulli shift is still nonmixing,
because \(\Gamma\) remains a factor.

Thus the three possible orders of operation are exact:

\[
 \begin{array}{c|c|c}
 \text{operation}&\text{mixing}&\text{result}\\ \hline
 \text{relative square before graph limit}&\text{yes}&\text{Dirac collapse (6.3)}\\
 \text{graph limit before relative square}&\text{unknown/false abstractly}&\text{response retained}\\
 \text{relative product over Pinsker}&\text{yes}&\text{only the old Pinsker core}.
 \end{array}                                         \tag{6.5}
\]

This noncommutation is the origin-specific form of the obstruction.

## 7. Uniform energy increments and origin tags

Static sated energy (2.2) cannot see the discontinuity between (6.4) and the
limit response. If one instead defines a finite-graph response energy by
optimizing over all complement tests, (6.4) makes it equal to
\(\|f\|_2^2\) at every stage, even for a Bernoulli system whose graph joinings
converge to product. Restricting to a fixed countable test catalogue merely
lets the maximizing test escape through the catalogue as \(m\to\infty\).

A useful missing estimate would have to be uniform in the moving tail, for
example

\[
 \lim_{M\to\infty}\sup_{m\geq M}
 \sup_{\|g_j\|_\infty\leq1}
 \left|\int U^{n_i(m)}(f-E(f\mid\mathcal C))
             \prod_{j\ne i}U^{n_j(m)}g_j\,d\mu\right|=0.       \tag{7.1}
\]

For trivial \(\mathcal C\), (7.1) is already a uniform version of the desired
multiple-mixing assertion. Standard projection-energy increments prove no
estimate of this kind.

An explicit stationary tag does not supply the missing uniformity. Suppose a
tag value \(M\in\mathbb N\) selects graph program \(m\), with stationary masses
\(p_m\). Then \(p_m\to0\), and a bounded fixed reader supported on program
\(m\) contributes at most

\[
 p_m\prod_i\|f_i\|_\infty\longrightarrow0.           \tag{7.2}
\]

Making the tag constant along the orbit preserves the program but creates a
nontrivial invariant factor. The deterministic successor \(m\mapsto m+1\)
has no invariant probability on \(\mathbb N\). Finite cyclic successors have
mixing-obstructing eigenfunctions, and an inverse limit of them has an odometer
factor. Refreshing the tag independently can be mixing, but then different
roles/times do not retain one common graph program. A common refreshed phase
again becomes a shared latent variable whose persistence is precisely the
nonmixing component one was trying to remove.

The Pinsker tower (4.8) is the only version of the origin-tag construction
which keeps mixing without type attenuation: each graph level lives in a
conditionally independent copy of \(X\). But a fixed observable cannot move
to copy \(m\) with unit weight as \(m\to\infty\); bounded or \(L^2\) copy
coefficients obey the usual summability/vanishing budget. The graph
synchronization is therefore lost.

## 8. Compact, distal, and relative-product stress

It is false that a relatively independent square of mixing systems over a
mixing factor must be mixing. Here is an exact two-point example.

Let \(K=(K_n)_{n\in\mathbb Z}\) be iid fair bits and let \(S\) be the shift.
Define the factor

\[
 Z_n=K_{n+1}\oplus K_n.                               \tag{8.1}
\]

Every finite \(Z\)-word is uniform: a word of length \(L\) has exactly two
preimages among the \(2^{L+1}\) corresponding \(K\)-words. Hence \(Z\) is
itself an iid fair Bernoulli shift. The map \(K\mapsto Z\) is a compact
\(\mathbb Z/2\)-extension; its two fibres differ by the global flip.
Both total system and base are mixing.

In the relative square, take two lifts \(K,K'\) of the same \(Z\). Then

\[
 D_n=K'_n\oplus K_n,
 \qquad D_{n+1}=D_n.                                  \tag{8.2}
\]

Thus \(D_0\) is a nontrivial invariant factor and the relative square is not
even ergodic. This example simultaneously shows:

* a compact extension of a mixing base can have mixing total space;
* base and total mixing do not imply relative weak or strong mixing;
* alternating relative squares over a compact/response factor can destroy
  property (a);
* an independent Bernoulli product does not remove an invariant fibre
  difference already present as a factor.

Furstenberg--Zimmer theory correctly recognizes (8.2) as the relative compact
obstruction. It does not turn it into a characteristic identity for the
ordinary row.

## 9. Noisy parity and quasigroup adversaries

Let \(A_0,\ldots,A_{r-2}\) be independent fair signs. Let \(E\) be an
independent sign with \(\mathbb E E=\theta\ne0\), and set

\[
 A_{r-1}=E\prod_{j=0}^{r-2}A_j.                      \tag{9.1}
\]

Every proper subfamily of the \(A_i\) is independent fair, while

\[
 \mathbb E\prod_{i=0}^{r-1}A_i=\theta.               \tag{9.2}
\]

Moreover, for every role \(i\),

\[
 \mathbb E(A_i\mid A_j:j\ne i)
 =\theta\prod_{j\ne i}A_j.                           \tag{9.3}
\]

Hence the response factor of every coordinate is its whole two-point algebra
when \(\theta\ne0\).

Take independent copies of (9.1) at every time. The resulting joining system
is a Bernoulli shift. It is K and mixing of all orders and has trivial
absolute Pinsker, compact, distal, and isotropy factors. Its proper
coordinate-process marginals are products of Bernoulli shifts, but the
time-zero full-role correlation is (9.2). Consequently, dynamical mixing or
relative K of the joining system does not imply that its coordinate algebras
are relatively independent.

There is also a nonmixing version with identical proper marginals. Replace
the iid noises by one fair sign \(C\), constant for all time, and put

\[
 A_{r-1}(t)=C\prod_{j<r-1}A_j(t).                    \tag{9.4}
\]

Every proper coordinate-process marginal is still the product Bernoulli law,
but \(C=\prod_iA_i(t)\) is a nontrivial invariant full-role phase. This is an
exact abstract model of what can go wrong when the cluster (rather than the
finite graphs) is made into an extension.

The same construction works on any finite abelian group, with

\[
 A_{r-1}=E-\sum_{j<r-1}A_j,                           \tag{9.5}
\]

or with an \(r-1\)-ary Latin/quasigroup operation. A missing input is masked
by a uniform input, so all proper marginals remain product. Nonzero Fourier
coefficients of the noise make the corresponding coordinate response channels
nontrivial, and full Fourier support can make every response factor full.

These are not asserted to be off-diagonal clusters of one mixing
\(\mathbb Z\)-automorphism. Their role is sharper: any proposed proof using
only diagonal mixing/K, proper product marginals, and static satedness applies
to them and is therefore invalid. A successful step must use (1.4) in an
additional, quantitatively stable way.

## 10. Strength classification of the missing statements

The following hierarchy separates what is proved from what would finish the
induction.

### Level A — proved static structure

Satedness (2.1), Pinsker-satedness (0.1), Furstenberg--Zimmer relative
compactness, and the response identity (3.3). None is a moving-row estimate.

### Level B — proved ordinary characteristic structure

Relative-K identity (2.7), response localization (3.4), and the
mixing-preserving tower (4.1)--(4.10). This is genuinely stronger than Level A
and uses ordinary pairwise-separated rows. Its endpoint is exactly the
Pinsker reduction.

### Level C — missing origin localization (weakest useful new statement)

For the actual graph-origin cluster, prove for at least one role that

\[
 \mathcal B_i\subseteq\mathcal C_i\subsetneq\Pi(T),  \tag{10.1}
\]

where \(\mathcal C_i\) is forced trivial for the fixed readers by mixing,
least-order proper marginals, or a proper-role construction. Abstract noisy
parity disproves (10.1) without the graph-origin hypothesis.

### Level D — missing pointwise pleasantness

Construct a twofold-mixing extension and proper factors \(\mathcal C_i\) such
that its actual lifted graph cluster satisfies

\[
 \int\prod_iF_i\,d\widetilde\lambda
 =\int\prod_iE(F_i\mid\mathcal C_i)\,d\widetilde\lambda \tag{10.2}
\]

for the lifted fixed readers, while their conditional expectations make the
right side product. Satedness supplies only (2.1); the missing invariance
needed to derive (10.2) is normally created by a Folner average.

### Level E — missing uniform energy theorem

Prove a tail-uniform estimate such as (7.1), stable under the inverse-limit
and graph-limit operations. With trivial characteristic factors this is
stronger than the required rowwise conclusion; with origin response factors
it would imply Level D. Static near-maximal energies do not imply it.

### Level F — the unrestricted induction step

Show that every genuine least-order graph cluster with proper product
marginals is product. Levels C or D with factors known trivial would imply
this. Calling the tautological response factors characteristic merely
restates Level F and is not an induction.

The exact branch boundary is therefore

\[
 \boxed{
 \text{mixing-preserving ordinary Pinsker pleasantness exists,}
 \quad
 \text{but strict graph-origin localization below Pinsker is missing.}}
                                                               \tag{10.3}
\]

## 11. Adversarial audit

1. **Ordinary versus Cesaro.** The only positive row theorem is (2.7), a
   genuine ordinary relative-K limit. Formula (2.10) is explicitly quarantined
   as a Folner-average theorem.
2. **Signed rows.** Every theorem is stated using pairwise differences.
   Ordering is imposed only after a finite-permutation subsequence; common
   translation keeps all graph laws and correlations unchanged.
3. **Mixing directions.** Factors and inverse limits of fixed
   twofold-mixing stages are used in the valid direction. Arbitrary
   extensions and relative squares are never declared mixing; (8.1)--(8.2)
   shows why.
4. **Bad-correlation reflection.** It is the exact finite identity (4.7),
   not a claim about continuity of response factors.
5. **Pinsker direction.** An extension can enlarge its Pinsker factor but
   cannot lose the lifted base Pinsker factor; (0.1) prevents spurious new
   zero-entropy prediction of base functions.
6. **Finite graph versus cluster.** Equations (6.3)--(6.4) record the Dirac
   finite fibres. No finite recovery map is passed through a weak joining
   limit.
7. **Compact/distal stress.** Absolute compact/distal factors of a mixing
   extension are trivial. Relative compact factors may survive, and their
   relative square may fail ergodicity even when base and total space mix.
8. **Bernoulli noise.** A product noise preserves mixing but also preserves
   every nonmixing factor and every lifted base correlation. It does not
   erase a latent graph phase.
9. **Proper marginals.** They yield only (3.6). No independence from the
   join of all complementary roles is inferred.
10. **Origin tag.** Fixed positive-mass, successor, cyclic, inverse-limit,
    and refreshed tags are separately audited in Section 7. None provides a
    probability-preserving, mixing, unit-weight traversal of arbitrary graph
    types.
11. **Parity/quasigroup scope.** Section 9 gives stresses for proposed
    abstract joining lemmas, not counterexamples to the one-dimensional
    conjecture.
12. **Induction status.** The tower reaches the already-known zero-entropy
    core and stops. No proper-role witness, order descent, or counterexample
    has been produced.

## 12. Exact endpoint

The Pinsker relative-product tower is a legal answer to the extension part of
the program:

\[
 \begin{array}{c}
 \text{twofold mixing}\quad+\quad\text{exact reflection}
 \quad+\quad\text{ordinary characteristic identity}\\[2mm]
 \Downarrow\\[-1mm]
 \text{the same nonproduct correlation on the common zero-entropy core}.
 \end{array}                                         \tag{12.1}
\]

It is therefore a sharp reduction, not the sought induction step. Any
reopening of this branch must add one of the following genuinely new inputs:

* a graph-origin theorem forcing a response factor strictly below Pinsker;
* a mixing-preserving relative-independence construction whose test joining
  retains the graph tag without the Dirac collapse (6.3), invariant phase
  (9.4), or tag attenuation (7.2); or
* a uniform moving-row energy estimate such as (7.1).

Without such an input, further satedization, compact/distal towers,
relative-Bernoulli products, and Pinsker squares repeat identities already
present in (0.1)--(4.10).
