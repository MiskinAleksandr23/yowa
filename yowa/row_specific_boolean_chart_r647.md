# R-647 — A row-specific Boolean chart and the weak orbit-product boundary

**Scope.**  This report treats one prescribed signed row.  The chart below is
allowed to depend on the whole array and on the finitely many remote readers.
No chart uniform over other rows, other readers, or all times is requested.
The active R-644--R-646 reports were not used.

**Verdict.**  The row-specific assertion has a clean formulation, and it
closes exactly the row for which it is constructed.  It is not a softer
consequence of twofold mixing.  At a least bad order, the remote-role product
has a nonconstant bounded weak \(L^2\) cluster.  Individual deletion
approximation, the bounded Leibniz inequality, and weak closedness of every
deletion range put that cluster in the common fixed space, where a genuine
product chart permits only constants.  Conversely, every nonconstant bounded
weak cluster is detected by one fixed bounded anchor, by a fixed simple
anchor, and even by a centered indicator.  Thus the weak orbit-product
cluster is the exact rowwise obstruction, not an analogy with the target.

There are useful finite statements, but they do not cross this boundary.
Every finite family admits an explicitly quantified diffuse Gaussian
recoding with arbitrarily small maximum deletion defect.  In the parity
stress \(C=AB\), each role is independent of the control \(C\), while their
join has total-variation dependence \(1/2\).  Consequently a correction can
freshen either role at zero control cost, but exact joint freshening must move
the control on probability at least \(1/2\).  Any iterative construction
which really preserves the individual role estimates also preserves every
fixed bounded product, so calling the repairs “rolewise” does not evade the
weak-cluster obstruction.

The classical \(r_n,r_0r_n\) key is genuinely nonstationary in its second
role.  Under mixing, same-time packets have no nonconstant strong
subsequential key.  Under weak mixing, finite fixed-offset affine slope
catalogues have no nonconstant **full-sequence** strong (or in-probability)
unimodular key.
This does **not** control a nonconstant weak cluster and is not progress
toward row closure.  Arbitrary growing offsets remove the finite-difference
cancellation, while growing arity removes the bounded Leibniz ledger; those
are the exact surviving sectors.

---

## 1. The exact row-specific assertion

Let \(T\) be an invertible probability-preserving transformation of a
standard atomless probability space \((X,\mathcal B,\mu)\), and let

\[
 Uf=f\circ T .
\]

There is no loss in the atomless assumption.  Mixing implies ergodicity,
and an ergodic standard probability space with an atom is a finite cyclic
orbit of equal atoms.  Mixing forces that cycle to have period one.  The
resulting one-point system has only constant readers and every assertion
below is vacuous; every nontrivial mixing system is therefore atomless.

A **countable atomless product chart** is a family of iid uniform random
variables

\[
 (\xi_i)_{i\geq 1},\qquad
 \mathcal B=\sigma(\xi_i:i\geq1) \pmod 0 .          \tag{1.1}
\]

Its \(i\)-th deletion algebra and expectation are

\[
 \mathcal A_i=\sigma(\xi_k:k\ne i),\qquad
 E_i=E(\,\cdot\mid\mathcal A_i).                    \tag{1.2}
\]

Every \(E_i\) is a self-adjoint Markov projection on \(L^2\).  Moreover

\[
 \bigcap_{i\ge1}\operatorname {ran}E_i=\mathbb C1.  \tag{1.3}
\]

For completeness, (1.3) follows by finite-coordinate approximation.  A
function fixed by all \(E_i\) has no nonempty finite Hoeffding component;
equivalently, its conditional expectation on every finite coordinate head
is constant.  Those head expectations converge to the function in \(L^2\).

Fix \(s\ge1\), bounded functions \(f_1,\ldots,f_s\), and integers
\(d_{j,m}\) such that

\[
 |d_{j,m}|\longrightarrow\infty,
 \qquad
 |d_{j,m}-d_{k,m}|\longrightarrow\infty\quad(j\ne k).          \tag{1.4}
\]

### Definition 1.1 (row-specific Boolean chart, RSB)

The datum \((f_j,d_{j,m})\) has **RSB** if there is one product chart,
allowed to depend on precisely this datum, such that

\[
 \delta_{i,j,m}
 :=\|(I-E_i)U^{d_{j,m}}f_j\|_2\longrightarrow0
 \quad\text{for every fixed }i,j,                  \tag{1.5}
\]

and (1.3) holds.  Quantifiers in (1.5) are

\[
 \exists (\xi_i)_i\ \forall i\ \forall j\ \forall\varepsilon>0\
 \exists M(i,j,\varepsilon)\ \forall m\ge M:
 \delta_{i,j,m}<\varepsilon .                       \tag{1.6}
\]

There is no supremum over \(i\), no common rate, and no requirement on a
second row.  The limit is nevertheless over the complete tail of this row,
not a selected subsequence or a collection of good finite windows.

Put

\[
 g_{j,m}=U^{d_{j,m}}f_j,
 \qquad G_m=\prod_{j=1}^s g_{j,m},
 \qquad M_j=\|f_j\|_\infty,
 \qquad C_j=\prod_{k\ne j}M_k.                     \tag{1.7}
\]

The separation assumptions in (1.4) are needed when this datum comes from
a mixing row.  The Boolean lemmas below use only boundedness and (1.5).

---

## 2. Individual roles automatically preserve every fixed product

For a probability subalgebra \(\mathcal A\), write

\[
 d_{\mathcal A}(f)=\|f-E_{\mathcal A}f\|_2.         \tag{2.1}
\]

### Lemma 2.1 (bounded Leibniz ledger)

For bounded \(u_1,\ldots,u_q\),

\[
 d_{\mathcal A}\!\left(\prod_{j=1}^q u_j\right)
 \le
 \sum_{j=1}^q
 \left(\prod_{k\ne j}\|u_k\|_\infty\right)
 d_{\mathcal A}(u_j).                               \tag{2.2}
\]

In particular, under RSB,

\[
 d_{\mathcal A_i}(G_m)
 \le\sum_{j=1}^s C_j\delta_{i,j,m}\longrightarrow0
 \quad(i\text{ fixed}).                            \tag{2.3}
\]

#### Proof

The \(q=2\) case follows by using the \(\mathcal A\)-measurable candidate
\((E_{\mathcal A}u)(E_{\mathcal A}v)\):

\[
 \begin{aligned}
 d_{\mathcal A}(uv)
 &\le \|uv-(E_{\mathcal A}u)(E_{\mathcal A}v)\|_2\\
 &\le \|v\|_\infty d_{\mathcal A}(u)
      +\|u\|_\infty d_{\mathcal A}(v),
 \end{aligned}                                      \tag{2.4}
\]

where conditional expectation is an \(L^\infty\)-contraction.  Induction
gives (2.2), and (2.3) is (2.2) applied to (1.7).  \(\square\)

The same argument controls every fixed polynomial on a bounded polydisc.
More generally, a fixed coordinatewise Lipschitz decoder \(\Phi\) has a
constant \(L_\Phi<\infty\) for which its deletion defect is bounded by
\(L_\Phi\sum_jd_{\mathcal A}(u_j)\).  What is not controlled is a decoder
whose arity or Lipschitz constant grows with \(m\).

### Theorem 2.2 (quantitative weak-cluster obstruction)

Suppose \(G_{m_\ell}\rightharpoonup h\) weakly in \(L^2\).  For every
deletion \(i\),

\[
 \|(I-E_i)h\|_2
 \le \liminf_{\ell\to\infty}d_{\mathcal A_i}(G_{m_\ell})
 \le \liminf_{\ell\to\infty}
       \sum_{j=1}^s C_j\delta_{i,j,m_\ell}.         \tag{2.5}
\]

Consequently RSB forces every weak cluster of \(G_m\) to be constant.  In
the contrapositive, if \(h\) is a nonconstant weak cluster, then every
product chart has an index \(i\) with

\[
 \eta_i:=\|(I-E_i)h\|_2>0                           \tag{2.6}
\]

and

\[
 \liminf_{\ell\to\infty}
 \sum_j C_j\delta_{i,j,m_\ell}\ge\eta_i.           \tag{2.7}
\]

If \(A:=\sum_jC_j>0\), then for all sufficiently large \(\ell\),

\[
 \max_j\delta_{i,j,m_\ell}
 \ge {\eta_i-o(1)\over A}.                          \tag{2.8}
\]

Since there are finitely many roles, one fixed \(j\) satisfies the
corresponding positive limsup along a further subsequence.

#### Proof

The bounded operator \(I-E_i\) preserves weak convergence.  Norm is weakly
lower semicontinuous, giving the first inequality in (2.5); Lemma 2.1 gives
the second.  If (1.5) holds, (2.5) says \(E_ih=h\) for every \(i\), and
(1.3) makes \(h\) constant.  If \(h\) is nonconstant, (1.3) supplies an
\(i\) satisfying (2.6).  Equations (2.7)--(2.8) are then immediate.  \(\square\)

This is the central nonlinear point.  Preserving “only the individual
roles” is impossible for a fixed finite bounded row: their product is
preserved for free.  For finite-valued roles, controlling all role-atom
indicators similarly controls every atom of their join.  For general scalar
roles it controls fixed continuous/polynomial recodings, but not a moving
discontinuous decoder of unbounded complexity.

---

## 3. The weak orbit-product boundary is exactly the row defect

Define the anchor-decoupling defect for \(a\in L^\infty\) by

\[
 D_m(a)
 :=\int aG_m\,d\mu
   -\left(\int a\,d\mu\right)\left(\int G_m\,d\mu\right).       \tag{3.1}
\]

The products \(G_m\) are uniformly bounded.  Hence every subsequence has a
further weak-* \(L^\infty\) cluster \(h\), which is also a weak \(L^2\)
cluster and satisfies

\[
 \|h\|_\infty\le\prod_jM_j.                         \tag{3.2}
\]

### Proposition 3.1 (exact cluster/anchor equivalence)

The following are equivalent for the fixed remote datum:

1. \(D_m(a)\to0\) for every fixed bounded anchor \(a\);
2. every weak-* cluster of \(G_m\) is a scalar function.

RSB implies both conditions.

#### Proof

If (1) holds and \(G_{m_\ell}\overset{w*}{\longrightarrow}h\), then for
every bounded \(a\),

\[
 \int ah=\left(\int a\right)\left(\int h\right),    \tag{3.3}
\]

so \(h=(\int h)1\).  Conversely, if (1) fails, take a subsequence on which
\(|D_m(a)|\) stays positive and then a weak-* cluster \(h\).  The limit of
(3.1) is \(\int a(h-\int h)\), so \(h\) is nonconstant.  The final assertion
is Theorem 2.2.  \(\square\)

There is also an exact converse with one newly selected fixed reader.  Let

\[
 c=\int h,\qquad z=h-c,qquad v=\|z\|_2>0.          \tag{3.4}
\]

The bounded anchor

\[
 a=\overline z                                      \tag{3.5}
\]

has mean zero and, along the cluster subsequence,

\[
 D_{m_\ell}(a)\longrightarrow\int\overline z h=v^2.              \tag{3.6}
\]

Thus a nonconstant weak cluster is itself an exact fixed-anchor witness,
not merely a secret obtainable by an \(m\)-dependent test.

### Lemma 3.2 (simple and indicator anchors)

In (3.4), a bounded simple mean-zero function \(a_{\rm simp}\) can be
chosen so that

\[
 \left|\lim_\ell D_{m_\ell}(a_{\rm simp})\right|
 \ge {v^2\over2}.                                   \tag{3.7}
\]

There is also a measurable set \(B\) for which the centered indicator
\(a_B=1_B-\mu(B)\) satisfies

\[
 \left|\lim_\ell D_{m_\ell}(a_B)\right|
 =\left|\int_Bz\right|
 \ge {v^2\over4\|z\|_\infty}.                     \tag{3.8}
\]

#### Proof

Approximate \(\overline z\) in \(L^2\) by a bounded simple function \(b\) within
\(v/4\), and put \(a_{\rm simp}=b-\int b\).  Since \(\int z=0\) and
\(\int\overline z=0\),

\[
 \|a_{\rm simp}-\overline z\|_2
 \le \|b-\overline z\|_2+\left|\int(b-\overline z)\right|
 \le v/2.                                           \tag{3.7a}
\]

Its pairing with \(z\) therefore differs from \(v^2\) by at most \(v^2/2\),
proving (3.7).

For (3.8), choose \(\theta\in\{1,-1,i,-i\}\) so that
\(w=\operatorname {Re}(\theta z)\) obeys

\[
 \|w\|_2^2\ge v^2/2.                                \tag{3.9}
\]

It has mean zero.  With \(B=\{w>0\}\),

\[
 \int_Bw={1\over2}\|w\|_1
 \ge {\|w\|_2^2\over2\|w\|_\infty}
 \ge {v^2\over4\|z\|_\infty}.                    \tag{3.10}
\]

The real part of \(\theta\int_Bz\) is \(\int_Bw\), and centering \(1_B\)
does not change its pairing with mean-zero \(z\).  \(\square\)

### Corollary 3.3 (a bad row produces exactly this \(h\))

Let \(f_0\in L^\infty\).  If along a subsequence

\[
 \left|
 \int f_0G_m
 -\left(\int f_0\right)\left(\int G_m\right)
 \right|\not\longrightarrow0,                      \tag{3.11}
\]

then a further subsequence has a nonconstant bounded weak-* cluster \(h\)
of \(G_m\).  Conversely every such \(h\) yields a bad fixed bounded anchor,
a bad simple anchor, and a bad indicator by (3.5), (3.7), and (3.8).

If mixing is already known through order \(s\), then (1.4) gives

\[
 \int G_m\longrightarrow\prod_{j=1}^s\int f_j.     \tag{3.12}
\]

Hence failure of the \((s+1)\)-role row is equivalent, after passage to a
subsequence, to the nonconstant weak orbit-product cluster above.  At a
least failed mixing order the hypothesis of (3.12) is automatic.  This is
why proving RSB from twofold mixing would already prove the target row.

---

## 4. The shared-source telescope closes this one signed row

The preceding weak-closedness proof is shortest.  The shared-source
calculation records the exact coupling needed in the usual closing proof.

For \(E_i\), let \(q_i(x,dy)\) be conditional resampling of the deleted
coordinate.  It is a reversible Markov kernel with stationary marginal
\(\mu\).  For bounded \(a\) and \(g_1,\ldots,g_s\), write
\(G=\prod_jg_j\).  Using the same sampled point \(y\) for every role gives

\[
 \int aG\,d\mu
 =\int\mu(dx)q_i(x,dy)a(y)\prod_jg_j(y).             \tag{4.1}
\]

Telescope the factors from \(g_j(y)\) to \(g_j(x)\).  Since

\[
 \int\mu(dx)q_i(x,dy)|g_j(y)-g_j(x)|^2
 =2\|(I-E_i)g_j\|_2^2,                              \tag{4.2}
\]

Cauchy--Schwarz gives the fully quantified bound

\[
 \left|
 \int aG-\int (E_i a)G
 \right|
 \le \sqrt2\,\|a\|_\infty
      \sum_{j=1}^s
      \left(\prod_{k\ne j}\|g_k\|_\infty\right)
      \|(I-E_i)g_j\|_2.                             \tag{4.3}
\]

Indeed, after the telescope the integral with all remote factors evaluated
at \(x\) is

\[
 \int\mu(dx)q_i(x,dy)a(y)G(x)=\int(E_i a)(x)G(x)d\mu(x).         \tag{4.4}
\]

The use of one \(y\) in (4.1) is essential.  Independent resampling for the
different roles would not equal the original graph integral.

### Theorem 4.1 (one-row closing theorem)

Assume RSB for the datum in (1.4).  Then for every bounded anchor \(a\),

\[
 \int aG_m
 -\left(\int a\right)\left(\int G_m\right)
 \longrightarrow0.                                 \tag{4.5}
\]

If in addition (3.12) holds, then

\[
 \int a\prod_{j=1}^sU^{d_{j,m}}f_j
 \longrightarrow
 \left(\int a\right)\prod_{j=1}^s\int f_j.        \tag{4.6}
\]

#### Proof

Take any subsequence and then a weak-* cluster \(h\) of \(G_m\).  Equation
(4.3) and RSB imply

\[
 \int(a-E_i a)h=0\quad\text{for every bounded }a\text{ and every }i. \tag{4.7}
\]

Self-adjointness gives \(E_ih=h\).  The common fixed space makes \(h\)
constant.  Therefore every subsequence has a further subsequence on which
(4.5) tends to zero, proving (4.5) for the full row.  Equation (3.12) then
gives (4.6).  \(\square\)

Now start with arbitrary signed times \(n_{0,m},\ldots,n_{s,m}\) satisfying
pairwise separation.  Invariance translates the anchor time to zero:

\[
 \int\prod_{j=0}^sU^{n_{j,m}}f_j
 =\int f_0\prod_{j=1}^sU^{d_{j,m}}f_j,
 \qquad d_{j,m}=n_{j,m}-n_{0,m}.                   \tag{4.8}
\]

These \(d_{j,m}\) obey (1.4), with arbitrary signs.  If all proper lower
orders mix, (3.12) holds.  An RSB chart made only for the remote datum in
(4.8) therefore closes this signed row by (4.6).  Induction shows:

\[
 \text{rowwise RSB for every finite separated datum}
 \quad\Longrightarrow\quad
 \text{mixing of every finite order}.               \tag{4.9}
\]

No common chart for different rows is used in this implication.

Conversely, a least-order bad row supplies the nonconstant \(h\) in
Corollary 3.3 and hence admits no RSB chart by Theorem 2.2.  This is the
precise strength audit.

---

## 5. What finite diffuse recoding really proves

Finite fragments are completely flexible.  This fact is useful for
checking proposed fusions, but finite satisfiability is not a diagonal
limit theorem.

### Lemma 5.1 (quantified finite low-influence recoding)

Let \(Y_1,\ldots,Y_L\) be bounded functions with
\(\|Y_\ell\|_\infty\le B\).  Fix a quantization error \(\tau>0\).  There is
a joint finite partition \(Q\), with at most

\[
 M\le\left(1+\left\lceil{2\sqrt2B\over\tau}\right\rceil\right)^{2L} \tag{5.1}
\]

atoms, and \(Q\)-measurable \(Y_\ell^{Q}\) such that

\[
 \|Y_\ell-Y_\ell^Q\|_2\le\tau.                    \tag{5.2}
\]

For every integer \(D\ge2\), there is a generating atomless product chart
in which, for every deletion coordinate \(i\),

\[
 d_{\mathcal A_i}(Y_\ell)
 \le \tau+2B\sqrt{\delta_D},
 \qquad
 \delta_D=\min\left\{1,{M-1\over\pi\sqrt{D-1}}\right\}.          \tag{5.3}
\]

For \(i>D\), the second term in (5.3) is actually zero.

#### Proof

Quantize the real and imaginary parts on a square grid of mesh at most
\(\tau/\sqrt2\).  On each nonnull joint cell put

\[
 Y_\ell^Q=E(Y_\ell\mid Q).                           \tag{5.2a}
\]

The closed disk of radius \(B\) is convex, so \(\|Y_\ell^Q\|_\infty\le B\);
each cell has diameter at most \(\tau\), giving (5.1)--(5.2).  Code the exact
atom law of \(Q\) by
thresholding

\[
 V=D^{-1/2}\sum_{k=1}^DZ_k                            \tag{5.4}
\]

for iid standard Gaussians \(Z_k\).  Deleting \(Z_i\), threshold the partial
sum at the same \(M-1\) cuts.  Here is the exact one-cut bound.  Put

\[
 W={1\over\sqrt{D-1}}\sum_{k\ne i}Z_k,\qquad
 \sigma=\sqrt{{D-1\over D}}.
\]

Then \(V,W\) are standard Gaussians of correlation \(\sigma\), while the
partial sum used by the decoder is \(\sigma W\).  If

\[
 F_D(a)=P\{1_{\{V\le a\}}\ne1_{\{\sigma W\le a\}}\},
\]

differentiating the bivariate-normal distribution function on the two
boundary faces gives

\[
 F_D'(a)=\varphi(a)
 \left[1-2\Phi\!\left({a\over\sqrt{D-1}}\right)\right].          \tag{5.4a}
\]

Thus \(F_D\) is maximized at zero, and the standard Gaussian sign formula
gives

\[
 F_D(0)={\arccos\sigma\over\pi}
 ={1\over\pi}\arcsin{1\over\sqrt D}
 \le {1\over\pi\sqrt{D-1}}.                         \tag{5.4b}
\]

The last inequality follows by integrating
\((1-t^2)^{-1/2}\le(1-D^{-1})^{-1/2}\) from \(0\) to \(D^{-1/2}\).
Union over the \(M-1\) cuts gives the category-change probability in
(5.3).  Extend the \(Z_k\)'s to a countable iid Gaussian family.  An atomwise
measure-space isomorphism sends the original \(Q\) exactly to this category
on the canonical Gaussian product.  Pulling back
\(\xi_k=\Phi(Z_k)\) gives the required generating iid-uniform product chart,
with the same deletion algebras.  The decoded \(Y_\ell^Q\) changes by at most
\(2B\), proving (5.3).
Coordinates outside the code do not affect \(Q\).  \(\square\)

Thus every finite collection of row entries can be made simultaneously
low-influence for **all** deletion coordinates.  As more entries are added,
the atom count \(M\), code dimension \(D\), and chart may all change.  No
compactness statement retains invertibility, generation, and the named
deletions.

### Proposition 5.2 (the exact individual-versus-join parity stress)

Let \(A,B\) be independent fair signs and \(C=AB\).  Then each of
\((C,A)\) and \((C,B)\) is independent, but

\[
 \operatorname {TV}
 \bigl(\mathcal L(C,A,B),\mathcal L(C)\otimes\mathcal L(A,B)\bigr)
 ={1\over2}.                                        \tag{5.5}
\]

Equivalently, put \(Q=(A,B)\), and let \(\mathcal C=\sigma(C)\) and
\(\mathcal Q=\sigma(Q)\).  The control/target dependence number

\[
 \eta(\mathcal C,\mathcal Q)
 ={1\over2}\sum_{c,q}
 |P(C=c,Q=q)-P(C=c)P(Q=q)|                         \tag{5.6}
\]

equals \(1/2\), while

\[
 \eta(\mathcal C,\sigma(A))
 =\eta(\mathcal C,\sigma(B))=0.                    \tag{5.6a}
\]

Precisely, if \(R\) is a measure-preserving automorphism and
\(Q\circ R\) is independent of \(C\), then

\[
 P\{C\circ R\ne C\}\ge {1\over2}.                  \tag{5.6b}
\]

On an atomless space this lower bound is attained by a maximal coupling.

#### Proof

The four triples satisfying \(c=ab\) have probability \(1/4\); under the
product law all eight triples have probability \(1/8\).  The total
variation is

\[
 {1\over2}\left(4\left|{1\over4}-{1\over8}\right|
                 +4\left|0-{1\over8}\right|\right)={1\over2}. \tag{5.7}
\]

Each two-variable marginal is uniform.  If \(R\) is as above, then

\[
 \mathcal L(C\circ R,Q\circ R)=\mathcal L(C,Q),
 \qquad
 \mathcal L(C,Q\circ R)=
 \mathcal L(C)\otimes\mathcal L(Q).
\]

These laws are coupled on the same point with the \(Q\circ R\)
label held fixed, so their total variation is at most
\(P\{C\circ R\ne C\}\), proving (5.6b).  For attainment, split each of the
four source atoms into four equal pieces, assign their images equally among
the four target atoms, and use atomwise measure-space isomorphisms.  Then
\(Q\circ R\) is independent of \(C\), while \(C\circ R\) and \(C\)
disagree with probability \(1/2\).  \(\square\)

This is the exact diagonal-correction wall.  Twofold mixing makes each
remote role asymptotically independent of a fixed finite control.  It does
not make the **moving join** of the roles independent of that control.
Freshening the whole join requires precisely the higher-order quantity in
(5.6).  Freshening roles one at a time while retaining all their eventual
deletion estimates cannot help: Lemma 2.1 then retains their product and
runs into Theorem 2.2.

There is no finite contradiction.  On two disjoint odd blocks of \(D\)
fair signs, let

\[
 C=\operatorname {Maj}(x_1,\ldots,x_D),\qquad
 A=\operatorname {Maj}(y_1,\ldots,y_D),\qquad B=CA. \tag{5.8}
\]

The signs \(C,A\) are independent and fair.  Every coordinate deletion
defect of \(A,B,C\) is at most

\[
 \left({\binom{D-1}{(D-1)/2}\over2^{D-1}}\right)^{1/2}
 =O(D^{-1/4}).                                      \tag{5.9}
\]

The relation \(C=AB\) remains exact.  As \(D\to\infty\), the key is spread
over more coordinates; an alleged standard infinite limit with every fixed
defect zero would put \(C\) in the common core.  The limit must therefore
lose the key, lose generation, or fail to be one convergent chart.

---

## 6. Exact audit of the \(r_n,r_0r_n\) key

Let \((r_k)_{k\in\mathbb Z}\) be iid fair signs and let \(U\) be the
Bernoulli shift.  The classical weak-null obstruction uses

\[
 m_n=r_n=U^nr_0,
 \qquad p_n=r_0r_n,
 \qquad m_np_n=r_0.                                 \tag{6.1}
\]

The first sequence is stationary.  The second is not a sampling of one
fixed orbit observable at moving times.

### Lemma 6.1 (the pad sequence is not one orbit sampling)

There are no \(F\in L^2\) and integers \(e_n\) such that

\[
 \|U^{e_n}F-r_0r_n\|_2\longrightarrow0.             \tag{6.2}
\]

#### Proof

Equation (6.2) would make the Walsh characters

\[
 U^{-e_n}(r_0r_n)=r_{-e_n}r_{n-e_n}                 \tag{6.3}
\]

converge strongly to \(F\).  Two distinct Walsh characters are orthogonal
and have \(L^2\)-distance \(\sqrt2\), so (6.3) must eventually be the same
character.  Its two-point support has diameter \(n\), which cannot be
eventually constant.  \(\square\)

More invariantly, a same-time polynomial packet obeys

\[
 P(U^nf_1,\ldots,U^nf_q)=U^nP(f_1,\ldots,f_q).      \tag{6.4}
\]

If the right side converges strongly along any sequence \(n_\ell\) with
\(|n_\ell|\to\infty\), mixing forces it weakly to the mean, so the strong
limit is constant.  Fixed offsets are absorbed into the \(f_j\)'s.  Thus the
original fixed key keeps \(r_0\) at time zero while translating only the
mask; that is exactly the covariance violation.

### Theorem 6.2 (finite affine-slope full-sequence strong-key rigidity)

Assume \(U\) is weakly mixing.  Let \(c_1,\ldots,c_q\) be distinct nonzero
integers and let \(F_1,\ldots,F_q\) be unimodular.  If

\[
 X_m=\prod_{j=1}^qU^{c_jm}F_j\longrightarrow S\quad(m\to\infty)
 \quad\text{strongly in }L^2,                       \tag{6.5}
\]

then \(S\) is constant.

More generally, take a finite catalogue

\[
 X_m=\prod_{\ell=1}^LU^{c_{\sigma(\ell)}m+a_\ell}H_\ell,       \tag{6.6}
\]

where the \(a_\ell\) are fixed integers and the \(H_\ell\) are unimodular.
Group equal slopes by

\[
 F_j=\prod_{\ell:\sigma(\ell)=j}U^{a_\ell}H_\ell. \tag{6.7}
\]

Then every full-sequence strong, or merely full-sequence in-probability,
limit of (6.6) is constant.  If a zero-slope group \(F_0\) is present, the
exact conclusion is \(S=\lambda F_0\).

#### Proof

Strong and in-probability convergence agree here after passage to \(L^2\),
because all variables are unimodular.  Induct on \(q\).  For \(q=1\),
applying \(U^{c_1}\) to the limit and shifting the full sequence by one index
gives \(U^{c_1}S=S\); weak mixing makes \(S\) constant.

For the induction step, form

\[
 Y_m=U^{c_1}X_m\,\overline{X_{m+1}}
 \longrightarrow U^{c_1}S\,\overline S.            \tag{6.8}
\]

The first factor cancels, while for \(j\ge2\) the new reader is

\[
 U^{c_jm}\bigl(U^{c_1}F_j\,\overline{U^{c_j}F_j}\bigr).         \tag{6.9}
\]

The induction hypothesis makes the limit in (6.8) constant.  Thus \(S\)
is an eigenfunction of the nonzero power \(U^{c_1}\), and weak mixing makes
it constant.  Equations (6.6)--(6.7) reduce the fixed-offset catalogue to
(6.5).  A fixed zero-slope unimodular group can be divided out.  \(\square\)

This theorem excludes only a **full-sequence strong/in-probability** key in
a fixed affine catalogue.  It does not exclude subsequential strong clusters:
weakly mixing transformations can be rigid.  It also says nothing about the
nonconstant **weak** cluster \(h\) in Section 3.  Excluding that weak cluster
is the multiple-mixing row itself, so Theorem 6.2 is not progress toward
closure.

The following cases are not covered by the finite-difference proof:

* arbitrary arrays \(d_{j,m}\) with growing, irregular increments;
* catalogues \(c_jm+a_{j,m}\) with unbounded moving offsets;
* non-unimodular products, for which the cancellation in (6.8) leaves a
  modulus factor;
* subsequential strong or in-probability clusters;
* weak rather than strong orbit-product clusters;
* a number of roles or decoder Lipschitz constant tending to infinity.

For \(s\ge2\), a nonconstant strong limit along an arbitrary separated
array would be a particularly rigid failure of \((s+1)\)-mixing: choosing
the fixed anchor \(\overline{S-\int S}\) detects it.  Twofold mixing by
itself supplies no estimate of that \((s+1)\)-point coefficient.  The parity
law in Proposition 5.2 is the exact finite marginal stress: all two-point
independences hold while the joint pair deterministically carries the key.
This is a stress test, not a claimed mixing \(\mathbb Z\)-counterexample.

---

## 7. Growing arity survives even all fixed-order tests

The bounded Leibniz ledger becomes

\[
 d_{\mathcal A}\bigl(\Phi_m(Y_{1,m},\ldots,Y_{k_m,m})\bigr)
 \le L_m\sum_{j=1}^{k_m}d_{\mathcal A}(Y_{j,m})     \tag{7.1}
\]

for a coordinatewise \(L_m\)-Lipschitz decoder.  Pointwise convergence of
each listed influence says nothing when \(k_mL_m\to\infty\).

There is an exact stationary source of such decoders.  Let \(T\) have zero
entropy and let \(\mathcal P\) be a finite two-sided generator.  For every
integer \(N\),

\[
 \sigma(T^n\mathcal P:n\ge N)=\mathcal B\pmod0.     \tag{7.2}
\]

Indeed, zero entropy gives
\(H(\mathcal P\mid\bigvee_{n\ge1}T^n\mathcal P)=0\); shifting and iterating
shows that deleting any finite prefix of the future does not change its
sigma-field, and the two-sided generator then puts every past symbol in it.

Consequently, for every bounded nonconstant secret \(S\), every
\(\varepsilon_m\downarrow0\), and every \(N_m\to\infty\), there are finite
\(L_m\) and finite-table decoders \(\Phi_m\) such that

\[
 \left\|S-
 \Phi_m(\mathcal P\circ T^{N_m},\ldots,
        \mathcal P\circ T^{N_m+L_m})\right\|_2
 <\varepsilon_m.                                   \tag{7.3}
\]

This remains compatible with mixing zero-entropy systems.  It escapes RSB
because the arity and usually the window length grow, and the sites in the
decoder need not be pairwise separated.  No fixed-arity contradiction may
silently be applied to (7.3).

---

## 8. Final classification

For the prescribed datum, the proved implications are

\[
 \begin{array}{c}
 \text{row-specific product chart (RSB)}\\
 \Downarrow\quad\text{bounded Leibniz or shared-source telescope}\\
 \text{every weak cluster of }G_m\text{ is scalar}\\
 \Updownarrow\\
 \text{every fixed anchor decouples from this remote row}.
 \end{array}                                        \tag{8.1}
\]

At a least bad order, the negation is witnessed by one nonconstant bounded
weak cluster \(h\), quantitatively by (2.5)--(2.8) and in event language by
(3.8).  Therefore a sequence-specific fusion or Boolean decomposition that
derives RSB from twofold mixing would close the arbitrary signed row after
normalizing one time to zero.  Dependence of the chart on that single row
does not weaken this conclusion.

Finite low-influence recoding, individual-role independence from a fixed
control, and affine-slope full-sequence strong-key rigidity are all exact but
stop before the weak-cluster boundary.  The parity total-variation gap (5.5)
locates the missing diagonal correction: pairwise mixing controls each moving
role against an old control, whereas preserving their join requires the very
higher-order information encoded by \(h\).

The companion checker `verify_r647_row_specific_boolean.py` verifies the
finite parity TV ledger, the exact majority deletion defects for
\(D=3,5,7\), and their coordinatewise product bound.  The formula in (5.9),
rather than the finite checker alone, gives the decay as the code dimension
tends to infinity.
