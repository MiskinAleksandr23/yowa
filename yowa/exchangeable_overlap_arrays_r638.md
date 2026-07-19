# R-638 — Exchangeable overlap arrays and one-source incidence consistency

**Status.** Completed/registered after independent line-by-line, quantifier,
provenance, and circularity audit. The translated-packing, incidence,
exchangeability, Laurent-boundary, and finite-memory stress audits are
complete. No unrestricted order descent or counterexample is claimed. The
exact finite checks are in `verify_r638_exchangeable_overlap.py`.

## 0. Outcome

Let \(T\) be an invertible probability-preserving transformation which first
fails ordinary mixing at the finite order \(r\geq3\). Normalize an arbitrary
signed pairwise-separated bad row by one common shift and a finite
temporal-order subsequence. A fixed finite name \(Z\), containing every role
reader, then has a nonproduct cluster law

\[
 \lambda=\lim_m {\cal L}
   (Z_{p_0(m)},\ldots,Z_{p_{r-1}(m)}),
 \qquad p_0(m)=0,                                    \tag{0.1}
\]

whose every proper marginal is product. All limits in this report are
ordinary subsequential limits.

The exact conclusions are as follows.

1. **Disjoint translated copies give only iid bad blocks.** Fix \(m\) before
   choosing any new translations. For every finite \(K\), every
   \(\varepsilon>0\), and every prescribed lower gap, qualitative twofold
   mixing recursively gives disjoint centers \(c_1<\cdots<c_K\) with

   \[
    d_{\rm TV}\!\left(
      {\cal L}(B_m\circ T^{c_1},\ldots,B_m\circ T^{c_K}),
      {\cal L}(B_m)^{\otimes K}\right)\leq\varepsilon, \tag{0.2}
   \]

   where \(B_m=(Z_{p_i(m)})_{i<r}\). If \(m\to\infty\) first with fixed
   \(K\), the limit is exactly \(\lambda^{\otimes K}\). A common random
   permutation makes the blocks exchangeable, but its de Finetti directing
   law is the deterministic point \(\lambda\). There is no new scalar or
   rolewise exchangeability. Independent role rematching instead attenuates
   the aligned cluster by the exact factor \(K^{1-r}\).

2. **Literal overlap is an integer-potential condition.** A typed finite
   incidence pattern is realizable by translates of one shape
   \(P=(p_0,\ldots,p_{r-1})\) precisely when every identified pair of flags
   imposes

   \[
     c_f-c_e=p_i-p_j,                                 \tag{0.3}
   \]

   the sum of these labels is zero around every cycle of the edge-overlap
   graph, and no unintended flag equality occurs. Random relabeling cannot
   create an incidence which fails these equations.

3. **Sidon geometry leaves one-site wedges and linear triangles.** If the
   ordered nonzero differences of \(P\) are unique, two distinct translates
   meet in at most one site. The first surviving overlap is a two-edge wedge.
   If \(0,a,b\in P\), the three translates \(P,P+a,P+b\) form a linear
   triangle with pairwise intersection sites \(a,b,a+b\). Their sign-parity
   boundaries have sizes

   \[
      |P\mathbin\triangle(P+a)|=2r-2,
      \qquad
      |P\mathbin\triangle(P+a)\mathbin\triangle(P+b)|=3r-6. \tag{0.4}
   \]

   For \(r=3\), \(P=\{0,a,b\}\), the triangle boundary is exactly
   \(\{0,2a,2b\}\). Thus the first cycle returns another three-site row; it
   does not lower arity.

4. **The exact wedge and triangle laws leave the edge-product free.** For
   uncoloured fair signs and the wedge or triangle above,

   \[
     P_\rho(x)=2^{-|V|}\prod_{e\in E}(1+\rho\chi_e(x)),
     \qquad \chi_e(x)=\prod_{v\in e}x_v,              \tag{0.5}
   \]

   is a probability law. Every set of fewer than \(r\) vertices is uniform
   product, every edge has noisy-parity bias \(\rho\), and the edge syndromes
   are independent. Consequently the wedge and triangle boundary biases are
   \(\rho^2\) and \(\rho^3\). More generally, if \(k\geq2\) and
   \(A_1,\ldots,A_k\) are signs with the same oriented mean
   \(\rho\in[0,1]\), then sharply

   \[
     \max\{-1,k\rho-(k-1)\}
       \leq E\prod_{j=1}^k A_j\leq1.                 \tag{0.6}
   \]

   The product may be zero whenever \(\rho\leq1-1/k\). Individual nonzero
   edge defects therefore do not force any nonzero overlap-boundary defect.

5. **Uncoloured hard parity has a genuine two-endpoint certificate.** Put
   \(\min P=0\), \(D=\max P\), and

   \[
     p(z)=\sum_{u\in P}z^u\in\mathbb F_2[z].          \tag{0.7}
   \]

   Since \(p(0)=1\), the class of \(z\) is a unit of finite order in the
   finite ring \(\mathbb F_2[z]/(p)\), even when \(p\) is non-squarefree.
   Hence \(p\mid 1+z^N\) for some \(N\). If
   \(q=(1+z^N)/p\) and \(k=|\operatorname {supp}q|\), then

   \[
      \prod_{c\in\operatorname {supp}q}
        \prod_{u\in P}X_{c+u}=X_0X_N,
      \qquad N\leq kD.                               \tag{0.8}
   \]

   Thus an asymptotically hard uncoloured constraint with row error
   \(\epsilon_m\) contradicts mixing whenever \(k_m\epsilon_m\to0\).
   Mere \(\epsilon_m\to0\) supplies no such load estimate.

6. **The actual witness is role-coloured and soft.** Its translated top
   product is

   \[
      C_c=\prod_{i<r}f_i(Z_{c+p_i}).                  \tag{0.9}
   \]

   At a shared site the factors are generally \(f_i(Z)f_j(Z)\), not
   \(f_i(Z)^2=1\). The typed boundary of a center set \(Q\) is

   \[
      \beta_Q(t)=({\bf1}_Q(t-p_i))_{i<r}\in\mathbb F_2^r, \tag{0.10}
   \]

   and has exactly \(r|Q|\) typed incidences. The scalar support in (0.8)
   can shrink to two while nontrivial role products remain at all internal
   sites. No role alignment or polarization identity follows from the bad
   row. Even in the uncoloured case, soft edge means do not control their
   product by (0.6).

7. **Dense exchangeability loses the incidence.** For \(K\) distinct
   translates, the union \(P+Q\) has at least \(K+r-1\) sites. After a
   uniform vertex relabeling, the untyped edge density is at most

   \[
      {K r!\over(K+r-1)_r}=O_r(K^{1-r}).              \tag{0.11}
   \]

   Every dense Aldous--Hoover limit therefore has an empty incidence
   relation. Under the product two-vertex marginal it also has iid vertex
   marks. The conditional bad edge law survives only on an event whose
   probability tends to zero; its normalized incidence kernel has
   \(L^\infty\)-norm \(q_K^{-1}\) and \(L^2\)-norm \(q_K^{-1/2}\).

8. **Scalar one-source origin does not kill complete-edge information.** It
   does make every edge record measurable from its incident site marks; in
   particular, no additional independent Aldous--Hoover top-cell latent is
   needed after all vertex marks are retained. But a
   finite-memory quasigroup recurrence with full-support iid innovation has
   a primitive uniform-register Markov completion, is mixing of all orders,
   and has a proper-product noisy-quasigroup law at every translate of one
   fixed shape. Its edge innovation is iid and exactly recoverable from the
   scalar incident marks. Thus scalar origin eliminates external top-cell
   randomness conditional on the full incident tuple, but it does not
   eliminate complete-edge or top-Hoeffding information carried
   deterministically by that tuple. The construction is a fixed-shape
   stress, not an infinite bad row.

The first missing statement is therefore origin-sensitive and
noncontracting: one must convert the role-coloured soft top response of an
infinite escaping catalogue into a bounded-load translate complex whose
physical boundary has fewer than \(r\) separated sites and whose correlation
stays uniformly separated from the product of its local means. Such a
statement would itself perform the missing mixing-order descent.
Exchangeability, incidence consistency, and scalar origin do not supply it.

---

## 1. Least-order input and a common scalar name

Assume \(T\) mixes at all orders below \(r\) but not at order \(r\). There
are fixed bounded readers, an arbitrary signed integer row \(a_i(m)\), and
an ordinary subsequence on which

\[
 \min_{i\ne j}|a_i(m)-a_j(m)|\longrightarrow\infty       \tag{1.1}
\]

while one \(r\)-fold correlation does not factor. There are only \(r!\)
temporal orders. Pass to a subsequence with one order, carry the role readers
with that permutation, and subtract the earliest time. Thus

\[
 0=p_0(m)<p_1(m)<\cdots<p_{r-1}(m),
 \qquad
 \min_{i\ne j}|p_i(m)-p_j(m)|\longrightarrow\infty.     \tag{1.2}
\]

This uses only a common translation and a finite subsequence. It does not
replace the original signed row by a positive-time hypothesis.

Bundle finite approximations to all role readers into one fixed finite name
\(Z:X\to\mathcal A\). Write \(Z_n=Z\circ T^n\) and

\[
 B_m=(Z_{p_0(m)},\ldots,Z_{p_{r-1}(m)}),
 \qquad \nu_m={\cal L}(B_m).                            \tag{1.3}
\]

After a finite-simplex subsequence, \(\nu_m\to\lambda\) in total variation.
The approximation can be chosen so that \(\lambda\ne\mu_Z^{\otimes r}\).
Least-order mixing gives

\[
  \lambda^I=\mu_Z^{\otimes I}
  \quad\text{for every }I\subsetneq[r].                \tag{1.4}
\]

Using one common name is important for overlap. If role \(i\) originally
uses \(f_i(Z)\), then two flags which land at the same orbit time use the
same underlying \(Z_n\), but their visible values are \(f_i(Z_n)\) and
\(f_j(Z_n)\). They need not be equal.

---

## 2. What qualitative mixing really packs

### Lemma 2.1 (finite translated-block packing)

Fix \(m\). Given \(K<\infty\), \(\varepsilon>0\), and arbitrary lower bounds
on all new center gaps and all cross-block site gaps, there are centers
\(c_1<\cdots<c_K\) satisfying those bounds, with pairwise disjoint
translated supports \(c_j+P_m\), such that

\[
 d_{\rm TV}\!\left(
  {\cal L}(B_m\circ T^{c_1},\ldots,B_m\circ T^{c_K}),
  \nu_m^{\otimes K}\right)\leq\varepsilon.             \tag{2.1}
\]

Here \(P_m=\{p_i(m):i<r\}\). No mixing rate is assumed.

#### Proof

Choose positive numbers \(\varepsilon_2,\ldots,\varepsilon_K\) with sum at
most \(\varepsilon\), and set \(c_1=0\). Suppose
\(c_1,\ldots,c_{j-1}\) have been chosen. The past block tuple

\[
 A_j=(B_m\circ T^{c_1},\ldots,B_m\circ T^{c_{j-1}})     \tag{2.2}
\]

is now one fixed finite-valued observable, as is \(B_m\). Twofold mixing,
tested atom by atom, gives

\[
 d_{\rm TV}\bigl({\cal L}(A_j,B_m\circ T^c),
       {\cal L}(A_j)\otimes\nu_m\bigr)\longrightarrow0
 \quad(c\to+\infty).                                   \tag{2.3}
\]

Choose \(c_j\) beyond this threshold and beyond the requested geometric
gaps. If \(P_{1:j}\) denotes the resulting \(j\)-block law, then

\[
 d_{\rm TV}(P_{1:j},\nu_m^{\otimes j})
 \leq d_{\rm TV}(P_{1:j},P_{1:j-1}\otimes\nu_m)
     +d_{\rm TV}(P_{1:j-1},\nu_m^{\otimes(j-1)}).        \tag{2.4}
\]

Iteration proves (2.1). \(\square\)

The quantifier order is

\[
 \boxed{m\text{ fixed}\ \longrightarrow\ K,\varepsilon
   \text{ fixed}\ \longrightarrow\ c_1,\ldots,c_K\text{ chosen}.} \tag{2.5}
\]

Mixing supplies no center threshold uniform in the moving internal shape
\(P_m\).

### Corollary 2.2 (the exchangeable limit is only iid bad blocks)

For fixed \(K\), choose the centers in Lemma 2.1 with
\(\varepsilon_m\to0\). Along (1.3),

\[
 {\cal L}(B_m\circ T^{c_{m,1}},\ldots,
          B_m\circ T^{c_{m,K}})\longrightarrow\lambda^{\otimes K}. \tag{2.6}
\]

Indeed

\[
 d_{\rm TV}(\nu_m^{\otimes K},\lambda^{\otimes K})
 \leq Kd_{\rm TV}(\nu_m,\lambda).                     \tag{2.7}
\]

Apply an independent uniform common permutation to the \(K\) block labels.
This Markov randomization cannot increase TV distance and leaves
\(\lambda^{\otimes K}\) unchanged. Projectively, the block sequence is iid
with state space \(\mathcal A^r\) and deterministic directing law
\(\lambda\). De Finetti exposes the same nonproduct block joining; it does
not act inside a block.

### Proposition 2.3 (independent role rematching and its finite error)

Let

\[
 \eta_m=\max_{I\subsetneq[r]}
 d_{\rm TV}(\nu_m^I,\mu_Z^{\otimes I}).                \tag{2.8}
\]

Start with a \(K\)-block law within \(\varepsilon\) of
\(\nu_m^{\otimes K}\). Independently choose a uniform permutation of the
block labels in each role, and inspect one fixed output label. Its role
tuple law \(R_{m,K}\) satisfies

\[
 d_{\rm TV}\!\left(R_{m,K},
    K^{1-r}\nu_m+(1-K^{1-r})\mu_Z^{\otimes r}\right)
 \leq\varepsilon+r\eta_m.                              \tag{2.9}
\]

#### Proof

For the ideal product of blocks, the \(r\) selected source labels are iid
uniform on \([K]\). They are all equal with probability

\[
 {K\over K^r}=K^{1-r}.                                 \tag{2.10}
\]

On that event the output law is \(\nu_m\). Otherwise, partition the role
set according to equal source labels. Every block of this partition is a
proper role set, and distinct source blocks are independent. Replacing each
proper marginal by its product law costs at most one \(\eta_m\) per
partition block and hence at most \(r\eta_m\). The initial physical packing
error remains at most \(\varepsilon\) by data processing. \(\square\)

Since \(\eta_m\to0\), the limiting formula is exact with \(\lambda\). Full
separate role symmetry is obtained only by sending its aligned top
interaction to zero as \(K^{1-r}\).

### 2.4 Packing an overlap complex does not factor its edges

Fix \(m\) and a finite center template \(Q_m\subset\mathbb Z\), possibly
chosen from differences of \(P_m\). Let

\[
 W_m=(Z_t)_{t\in P_m+Q_m}.                             \tag{2.11}
\]

Lemma 2.1 applies verbatim to the one finite observable \(W_m\). It creates
nearly iid *superblocks* containing the entire overlap complex. It does not
make the edge occurrences inside one \(W_m\) independent. Their internal
law is precisely the unknown object to be audited below.

---

## 3. Exact one-source incidence consistency

### 3.1 Flags, potentials, and cycle equations

Let \(E\) be a finite set of edge occurrences. A typed incidence template
is an equivalence relation on the flags \(E\times[r]\); equivalent flags are
intended to be one physical orbit site. For edge \(e\), let \(c_e\) be its
unknown common translation. Identifying flags \((e,i)\) and \((f,j)\)
requires

\[
 c_e+p_i=c_f+p_j,
 \qquad\text{or equivalently}\qquad
 c_f-c_e=p_i-p_j.                                     \tag{3.1}
\]

Orient an edge of the overlap graph from \(e\) to \(f\) and label it by
\(p_i-p_j\).

### Proposition 3.1 (incidence-potential criterion)

The prescribed flag equalities admit integer centers \(c_e\) if and only if
the sum of the labels in (3.1), with orientation, is zero around every cycle
of every component of the edge-overlap graph. Once a root center is chosen
in each component, all other centers are forced. The template is realized
*exactly* when, in addition,

\[
 c_e+p_i\ne c_f+p_j                                  \tag{3.2}
\]

for every pair of flags not declared equivalent.

#### Proof

If centers exist, summing the differences \(c_f-c_e\) around a cycle
telescopes to zero. Conversely, fix one root center and define every other
center by summing labels along a path from the root. The cycle condition
makes this independent of the path and restores every equation (3.1).
Equivalent flags then have a common site potential \(t_v=c_e+p_i\).
Condition (3.2) is exactly the exclusion of unintended identifications.
\(\square\)

For heterogeneous stages \(P_{m_e}\), the same statement holds with label
\(p_i(m_e)-p_j(m_f)\). Thus every proposed exchangeable overlap array must
first satisfy a finite system of literal integer equations. Equality in
law of two role coordinates is not a substitute for (3.1).

### 3.2 Translated incidence is sparse under every vertex relabeling

Let \(P\subset\mathbb Z\) have \(r\) elements and let \(Q\subset\mathbb Z\)
have \(K\) centers. The vertex set of the translate complex is the sumset
\(V=P+Q\). The elementary integer sumset bound gives

\[
 |V|\geq |P|+|Q|-1=K+r-1.                             \tag{3.3}
\]

For completeness, order both sets. The \(K+r-1\) sums obtained by walking
monotonically from the smallest-sum corner to the largest-sum corner are
strictly increasing.

Let \(N=|V|\), uniformly relabel \(V\) by \([N]\), and retain the untyped
\(r\)-uniform relation saying which vertex sets are translates \(c+P\) for
\(c\in Q\). The law is finitely jointly exchangeable, and a fixed ordered
tuple of distinct labels forms one of these edges with probability

\[
 q_{K,P}={K r!\over(N)_r}
 \leq {K r!\over(K+r-1)_r}=O_r(K^{1-r}).              \tag{3.4}
\]

For every fixed \(L\),

\[
 P(\text{the first }L\text{ labels contain an edge})
 \leq {L\choose r}q_{K,P}\longrightarrow0.            \tag{3.5}
\]

Thus every dense projective/Aldous--Hoover limit has the empty incidence
relation. This remains true for maximally overlapping translate chains, not
only for disjoint blocks.

If the randomized vertex marks have product two-coordinate marginal, every
infinite exchangeable vertex-mark limit is iid: de Finetti makes the pair
covariance of every bounded test the variance of its directing mean, hence
zero. The bad conditional edge law is still allowed because it lives on the
event in (3.4), whose probability vanishes. Normalizing its indicator has

\[
 \|{\bf1}_{\rm edge}/q_{K,P}\|_\infty=q_{K,P}^{-1},
 \qquad
 \|{\bf1}_{\rm edge}/q_{K,P}\|_2=q_{K,P}^{-1/2}.        \tag{3.6}
\]

Dense exchangeability loses the incidence by non-uniform integrability.

### 3.3 Sidon rigidity and the first surviving patterns

Call \(P\) oriented Sidon if

\[
 p_i-p_j=p_k-p_l\ne0
 \quad\Longrightarrow\quad(i,j)=(k,l).               \tag{3.7}
\]

If two distinct translates \(P+c\) and \(P+d\) shared two sites, subtracting
the two equality equations would repeat a nonzero ordered difference.
Therefore

\[
 |(P+c)\cap(P+d)|\leq1\quad(c\ne d).                  \tag{3.8}
\]

Nevertheless, for any distinct roles \(i,j\), the shifts \(0\) and
\(p_i-p_j\) create one shared site. The first surviving pattern is a
two-edge, one-vertex wedge.

Choose three elements \(0,a,b\in P\). The translates

\[
 E_0=P,\qquad E_a=P+a,\qquad E_b=P+b                 \tag{3.9}
\]

have pairwise intersections

\[
 E_0\cap E_a=\{a\},\qquad
 E_0\cap E_b=\{b\},\qquad
 E_a\cap E_b=\{a+b\}.                                \tag{3.10}
\]

Sidon uniqueness excludes every extra or triple intersection. This is the
first linear overlap cycle. A scaled globally-Sidon family, for example

\[
 P_m=\{2^{rm+i}-2^{rm}:0\leq i<r\},                  \tag{3.11}
\]

makes all distinct sites in any fixed wedge or triangle pairwise separated
as \(m\to\infty\). Lower-order mixing then controls every selection of fewer
than \(r\) sites, but not the complete edge characters or their products.

---

## 4. Exact wedge and triangle cluster laws

### 4.1 The abstract fiber law is not fixed by the edge marginals

Let \(\lambda\) be the proper-product law in (1.4). A wedge cluster is a law
on \(2r-1\) site marks whose two edge projections are \(\lambda\) and whose
shared flag is literally one variable. At least one such law exists
abstractly: disintegrate both copies of \(\lambda\) over their designated
shared coordinate and take their relative independent product over its
common \(\mu_Z\)-law.

Literal one-source origin does not say that the actual wedge cluster is
this relative product. It may be any compatible coupling of the two
conditional edge laws. Sequential block packing cannot be applied inside
the wedge because its center difference is an internal moving row
difference and the block observable moves with \(m\).

The same issue is sharper on the triangle. Three \(\lambda\)-edge marginals
and their three shared site marks define a cyclic marginal problem. A
literal orbit array supplies a solution, but neither pairwise consistency
nor lower-order product marginals determine it.

### 4.2 Uncoloured signs and the canonical noisy-parity laws

Let the site alphabet be \(\{-1,1\}\), let \(E\) be the wedge or triangle
from Section 3.3, and put

\[
 \chi_e(x)=\prod_{v\in e}x_v.                         \tag{4.1}
\]

The incidence vectors of the wedge edges are linearly independent over
\(\mathbb F_2\). The same is true for the triangle: no one or two edge
vectors sum to zero, while the sum of all three has the nonempty boundary
in (4.5) below. Hence the map from uniform vertex bits to the vector of edge
syndromes is onto and uniform.

For \(|\rho|\leq1\), define

\[
 P_\rho(x)=2^{-|V|}\prod_{e\in E}(1+\rho\chi_e(x)).    \tag{4.2}
\]

Expanding the product, every nonempty edge subset gives a nontrivial
character because of incidence-vector independence. Uniform summation
kills it, so (4.2) normalizes to one. It is nonnegative term by term. Under
the uniform base law the syndrome vector is iid fair; the product tilt makes
the syndromes iid with

\[
 P_\rho(\chi_e=s)={1+\rho s\over2}.                   \tag{4.3}
\]

Every nonzero character in the expansion has support of size at least
\(r\): an individual edge has size \(r\), a wedge pair has size \(2r-2\),
and in the triangle the three-edge boundary has size \(3r-6\geq r\).
Therefore every vertex marginal of size less than \(r\) is uniform product.
For these wedge and triangle templates, every edge has a vertex belonging to
no other edge: a wedge edge has \(r-1\) private vertices, and a triangle edge
has \(r-2\geq1\). Hence any character involving an edge other than \(e\)
contains that other edge's private vertex outside \(e\), regardless of which
additional edge characters occur. Summing over that vertex kills the term.
Consequently the \(e\)-vertex marginal is exactly the noisy-parity law

\[
 2^{-r}(1+\rho\chi_e).                                \tag{4.4}
\]

This support verification is special to the displayed linear templates; no
such assertion is made for an arbitrary translate complex.

For the wedge, multiplying its two edge characters cancels the shared site
and leaves \(2r-2\) sites. For the triangle,

\[
 \operatorname {supp}(\chi_{E_0}\chi_{E_a}\chi_{E_b})
 =E_0\mathbin\triangle E_a\mathbin\triangle E_b,
 \qquad |\cdot|=3r-6.                                 \tag{4.5}
\]

When \(r=3\) and \(P=\{0,a,b\}\), direct cancellation gives

\[
 \chi_{E_0}\chi_{E_a}\chi_{E_b}=X_0X_{2a}X_{2b}.    \tag{4.6}
\]

Under (4.2),

\[
 E(\chi_{E_0}\chi_{E_a})=\rho^2,
 \qquad
 E(\chi_{E_0}\chi_{E_a}\chi_{E_b})=\rho^3.          \tag{4.7}
\]

For \(r=3\), the marginal on \((X_0,X_{2a},X_{2b})\) is exactly noisy
parity with bias \(\rho^3\). This is another order-three interaction, not a
two-site correlation.

### Lemma 4.1 (sharp product range from equal edge means)

Let \(k\geq2\), and let \(A_1,\ldots,A_k\in\{-1,1\}\) have
\(EA_j=\rho\in[0,1]\) for every \(j\). Then

\[
 \max\{-1,k\rho-(k-1)\}
 \leq E\prod_{j=1}^kA_j\leq1.                        \tag{4.8}
\]

Both endpoints are sharp.

#### Proof

Put \(q=P(A_j=-1)=(1-\rho)/2\). Since a negative product requires at least
one negative factor,

\[
 P\!\left(\prod_jA_j=-1\right)
 \leq P(\exists j:A_j=-1)\leq kq.                    \tag{4.9}
\]

After truncating the right side at one, (4.8) follows from
\(E\prod_jA_j=1-2P(\prod_jA_j=-1)\). The upper bound is immediate.

For \(kq\leq1\), make the \(k\) single-negative events disjoint, each with
probability \(q\); this attains the lower bound. For \(kq\geq1\), the convex
hull of the available odd negative counts contains \([1,k/2]\), so an
exchangeable mixture of odd-count configurations can have expected negative
count \(kq\) and product mean \(-1\). The convex hull of the even counts
contains \([0,k/2]\), giving product mean \(1\) with the same marginals.
Convex interpolation fills the interval.
\(\square\)

For a wedge, a nonzero boundary is forced from the two individual edge
means only when \(\rho>1/2\). For a triangle, the threshold is
\(\rho>2/3\). Even above those thresholds, the boundaries in (4.5) have not
lowered the order. For every softer defect below the threshold, zero is an
admissible boundary expectation.

The scalar-vertex incidence identities alone impose no stronger inequality.
The wedge and triangle incidence maps have full row rank and each edge has
a private vertex. Prescribe any joint syndrome law with the desired
one-syndrome marginals, then sample vertex signs uniformly in the
corresponding incidence-map fiber. The edge tuple conditional on its own
syndrome is uniform on that parity class, while the other syndrome values
can be changed through private vertices. Thus every edge retains its
noisy-parity marginal. Every nontrivial Fourier character of the syndrome
law lifts to a symmetric-difference boundary of at least \(r\) vertices for
these two templates, so all \(<r\) vertex marginals remain product.

### 4.3 Soft hardening does not create a local Laurent factor

Suppose \(N\) iid lanes have the three-role noisy-parity law

\[
 P(x,y,z)=2^{-3}(1+\rho xyz).                          \tag{4.10}
\]

For bounded functions \(F,G,H\) of the three separate lane strings, Walsh
expansion gives

\[
 E[F(X)G(Y)H(Z)]-EF\,EG\,EH
 =\sum_{\varnothing\ne S\subseteq[N]}
   \rho^{|S|}\widehat F(S)\widehat G(S)\widehat H(S). \tag{4.11}
\]

If \(|F|,|G|,|H|\leq1\), then

\[
\begin{aligned}
 \left|\sum_{S\ne\varnothing}
   \rho^{|S|}\widehat F(S)\widehat G(S)\widehat H(S)\right|
 &\leq |\rho|\,\max_S|\widehat H(S)|
       \sum_S|\widehat F(S)\widehat G(S)|\\
 &\leq|\rho|\,\|H\|_2\|F\|_2\|G\|_2
 \leq|\rho|.
\end{aligned}                                          \tag{4.12}
\]

Dictators attain equality. The same proof works for more roles by applying
Cauchy--Schwarz to two Fourier sequences and bounding every remaining
coefficient by its \(L^2\)-norm. Hence tensor powers do not harden the
locally decomposable rank-one top correlation.

A Neyman--Pearson or majority classifier on \(\lambda^{\otimes N}\) may
distinguish the full edge law from product with high confidence. It is a
joint function of all roles and all lanes, not a product of fixed one-site
readers. It therefore cannot be inserted as one factor at every translated
site in the Laurent cancellation of Section 5. Nonlinear edge decoding and
local character composition are different operations.

---

## 5. The GF(2) incidence-boundary operator

### 5.1 Laurent multiplication is exact for one uncoloured sign reader

Normalize a finite shape \(P\subset\mathbb Z\) by \(\min P=0\), assume
\(|P|\geq2\), and put \(D=\max P>0\). For a finite center set \(Q\), write

\[
 p(z)=\sum_{u\in P}z^u,
 \qquad q(z)=\sum_{c\in Q}z^c                         \tag{5.1}
\]

over \(\mathbb F_2\), after a common shift making \(\min Q=0\). If
\(X_t\in\{-1,1\}\) is the same reader at every role, then

\[
 \prod_{c\in Q}\prod_{u\in P}X_{c+u}
 =\prod_{v\in\operatorname {supp}(p q)}X_v.          \tag{5.2}
\]

Indeed the coefficient of \(z^v\) in \(pq\) is the parity of the number of
translated edges containing \(v\). Equation (5.2) is the exact GF(2)
incidence-boundary operator.

### Lemma 5.1 (every finite uncoloured shape has a two-endpoint complex)

There are \(N\geq D\) and a nonzero \(q\in\mathbb F_2[z]\) such that

\[
 p(z)q(z)=1+z^N.                                      \tag{5.3}
\]

If \(k=|\operatorname {supp}q|\), then

\[
 N\leq kD.                                            \tag{5.4}
\]

#### Proof

Because \(p(0)=1\), the class of \(z\) is a unit in

\[
 R=\mathbb F_2[z]/(p).                                \tag{5.5}
\]

The ring \(R\) has \(2^D\) elements. Its unit group is finite, so the class
of \(z\) has some finite order \(N\): \(z^N=1\) in \(R\). This argument is
inside the finite unit group and does not require \(p\) to be squarefree.
Thus \(p\mid z^N+1\), proving (5.3). Degree comparison gives \(N\geq D\).

Write the exponents of \(q\) as

\[
 0=c_1<c_2<\cdots<c_k=N-D.                            \tag{5.6}
\]

The first and last equalities follow because the extreme terms of a product
cannot cancel. Suppose some gap \(c_{j+1}-c_j>D\). Split
\(q=q_-+q_+\) at that gap. The exponent supports of \(pq_-\) and \(pq_+\)
are disjoint. Since their sum has support only \(\{0,N\}\), each would have
to be a monomial. But in the Laurent polynomial domain a nonmonomial
\(p\), with nonzero constant term and positive degree, times a nonzero
polynomial cannot be a monomial: otherwise \(p\) would divide a power of
\(z\), whereas \(\gcd(p,z)=1\). Hence every consecutive gap is at most
\(D\). Therefore

\[
 N-D=c_k-c_1\leq(k-1)D,
\]

which is (5.4). \(\square\)

The minimum possible nonzero uncoloured boundary arity is therefore two.
It cannot be one, since the same argument shows that a nonconstant
\(p\) cannot divide a monomial.

### Proposition 5.2 (controlled-load hard parity would close)

Let \(X_t=f\circ T^t\in\{-1,1\}\) for a fixed nonconstant \(f\), and use
moving shapes \(P_m\), normalized as above. Let

\[
 C_{m,c}=\prod_{u\in P_m}X_{c+u},
 \qquad \epsilon_m=P(C_{m,0}\ne1).                   \tag{5.7}
\]

Choose \(N_m,q_m,k_m\) from Lemma 5.1. Then

\[
 P(X_0\ne X_{N_m})\leq k_m\epsilon_m.                \tag{5.8}
\]

Since \(N_m\geq D_m\to\infty\), twofold mixing gives

\[
 P(X_0\ne X_{N_m})\longrightarrow
 P(X\ne X'),                                         \tag{5.9}
\]

where \(X,X'\) are independent copies. Consequently

\[
 \liminf_m k_m\epsilon_m\geq P(X\ne X')>0.           \tag{5.10}
\]

#### Proof

Equation (5.2)--(5.3) says that if all \(k_m\) translated edge constraints
equal one, then \(X_0X_{N_m}=1\). A union bound and stationarity give (5.8).
The remaining claims are mixing and nonconstancy. \(\square\)

Thus an exact hard uncoloured constraint, or an approximate one with
\(k_m\epsilon_m\to0\), is impossible. An asymptotically hard cluster gives
only \(\epsilon_m\to0\); qualitative mixing contains no comparison with the
moving certificate weight \(k_m\).

### 5.3 Why a soft mean does not multiply

If \(EC_{m,c}=\rho_m\to\rho\ne0\), stationarity gives the same one-edge
mean at every center in \(q_m\). It gives no independence or positive
association among these moving edge characters. Lemma 4.1 is the entire
unconditional marginal-mean bound, and its nonzero threshold approaches one
as \(k_m\to\infty\). Replacing the unknown product by
\(\rho_m^{k_m}\) would assume the incidence independence which is not
available.

---

## 6. Role colours survive scalar-site cancellation

Let the actual top witness use fixed sign readers \(f_i\) of the common
site name:

\[
 C_c=\prod_{i=0}^{r-1} f_i(Z_{c+p_i}).                \tag{6.1}
\]

For a center set \(Q\), multiplication gives exactly

\[
 \prod_{c\in Q}C_c
 =\prod_t\prod_{i:\,t-p_i\in Q} f_i(Z_t).            \tag{6.2}
\]

The typed parity boundary is

\[
 \beta_Q(t)=\sum_{i<r}{\bf1}_Q(t-p_i)e_i
 \in\mathbb F_2^r.                                   \tag{6.3}
\]

For each fixed role \(i\), the sites \(c+p_i\), \(c\in Q\), are distinct.
Therefore

\[
 \sum_t |\beta_Q(t)|=r|Q|.                            \tag{6.4}
\]

Physical sites may carry several role colours, but those colours do not
cancel in the free module. If \(f_i=f_j=f\), two copies at one site cancel
as \(f(Z_t)^2=1\). In general they form the new local reader
\(f_i(Z_t)f_j(Z_t)\), which can be nonconstant. Hence the scalar polynomial
\(pq=1+z^N\) records only the parity of the *number* of incidences and does
not reduce (6.2) to two endpoints.

The three-edge triangle makes this visible already at \(r=3\). With
\(P=\{0,a,b\}\), the product of the three coloured edge witnesses is

\[
\begin{aligned}
 &f_0(Z_0)\,[f_1f_0](Z_a)\,[f_2f_0](Z_b)\\
 &\qquad\cdot f_1(Z_{2a})\,[f_2f_1](Z_{a+b})\,f_2(Z_{2b}).
\end{aligned}                                           \tag{6.5}
\]

All six sites remain unless special reader identities are proved. The
uncoloured doubled triangle in (4.6) is a genuine special sector.

Permuting the role labels does not repair this. The known edge correlation
attaches \(f_i\) to the physical offset \(p_i\). Reassigning \(f_i\) to a
different offset is a new, unproved row correlation. Tensoring over role
permutations places the readers in independent product coordinates, whose
values at a common time are not equal and do not cancel. Ordinary
polarization of a multilinear form also sums different time-reader
assignments; it does not retain one certified term with controlled sign.

Thus a role-colour alignment theorem would be substantive. No such theorem
is assumed here.

---

## 7. Exchangeable and separately exchangeable limits

### 7.1 Three randomizations which must not be conflated

There are three natural finite arrays.

1. **Common block labels.** Permute \(K\) complete row blocks by the same
   permutation in every role. Corollary 2.2 gives iid \(\lambda\)-blocks.
2. **Independent role labels.** Permute block labels separately in each
   role. Proposition 2.3 gives separate exchangeability, while the aligned
   incidence has density \(K^{1-r}\) and its defect vanishes.
3. **Uniform physical vertex labels.** Randomly relabel the actual union
   \(P+Q\). Equation (3.4) gives joint vertex exchangeability, while the
   translated-edge relation has density \(O(K^{1-r})\) and disappears.

Only the first retains the full defect, and it retains it as the internal
law of one block. The other two achieve stronger symmetry by losing the
aligned incidence.

Finite randomization is a Markov kernel applied after an ordinary row law
is formed. A convex average of finitely many relabeled graph laws is not
silently called one deterministic off-diagonal graph row. Every formula
above is valid at the law level without making that replacement.

### 7.2 The Aldous--Hoover latent ledger

A jointly exchangeable \(r\)-array has a representation of the form

\[
 Y_{i_1,\ldots,i_r}
 =F\bigl(U_\varnothing,
         (U_A)_{\varnothing\ne A\subseteq\{i_1,\ldots,i_r\}}\bigr), \tag{7.1}
\]

with the appropriate symmetry. Dissociation removes the global variable
\(U_\varnothing\); it does not remove vertex, lower-face, or top-cell
variables. A separately exchangeable \(r\)-partite array similarly has
independent latents indexed by every nonempty subset of the role set,
including a top cell \(U_{i_1,\ldots,i_r}\).

Lower-order product marginals do not force these latents to be trivial.
For iid role-vertex signs \(A^{(j)}_i\) and iid cell errors
\(\Xi_{i_1,\ldots,i_r}\),

\[
 Y_{i_1,\ldots,i_r}
 =\Xi_{i_1,\ldots,i_r}\prod_{j=1}^r A^{(j)}_{i_j}      \tag{7.2}
\]

is separately exchangeable and dissociated. Choosing a biased error gives
a noisy top interaction; choosing a deterministic error gives hard
hypergraph XOR. All global randomness is absent, while singleton and top
latents remain.

For a finite group \(G\), replace multiplication in (7.2) by an
\((r+1)\)-ary quasigroup law with an iid cell syndrome. The tuple consisting
of one cell output and its incident role-vertex inputs can have every proper
coordinate marginal uniform product while the full tuple retains its
syndrome. Thus the survival of \(U_{i_1,\ldots,i_r}\) is not a peculiarity
of binary parity.

In the dense randomization of Section 3.2, the incidence coordinate in
(7.1) is simply zero almost surely. One may say that its top-cell noise has
vanished, but only after the event carrying the bad edge law has vanished.
Conditioning on that null event is not continuous under the dense limit.

### 7.3 What scalar \(Z\)-origin really removes

Retain the incidence structure and the scalar mark \(Z_v\) at every
physical vertex. The edge record is

\[
 R_e=(f_i(Z_{v(e,i)}))_{i<r}.                         \tag{7.3}
\]

Therefore

\[
 H(R_e\mid (Z_v)_{v\in e},\text{ incidence})=0       \tag{7.4}
\]

for finite alphabets. An Aldous--Hoover representation of this *record*
can be chosen without an additional independent top-cell variable once all
incident vertex marks are retained.

Equation (7.4) does not say that a derived edge syndrome is constant,
independent of other syndromes, or determined by a proper face. A top
innovation can be encoded as a deterministic function of the complete
incident vertex tuple and still be iid across overlapping edges. Section 8
gives a literal scalar one-source example. Thus scalar origin removes
external randomness conditional on the full edge; it does not remove pure
top information from the edge law.

### 7.4 Rooted sparse limits retain exactly the dangerous latents

Choosing uniform vertices leads to the empty dense limit. Choosing a
uniform translated edge instead gives a rooted sparse/local limit. In that
limit the incident vertex marks, the shared lower faces of neighboring
edges, and the complete-edge innovation all remain visible. Dissociation
controls only subcomplexes on disjoint vertex sets. Wedges share a vertex
latent; triangles can carry a cyclic syndrome law; neither is governed by
the iid-block conclusion of Section 2.

Thus there is no single exchangeability theorem which both retains a
positive-density sample of the translated edges and turns their overlapping
faces into independent role replicas. The choice of sampling scheme either
loses the edges or retains their lower-face/top innovation structure.

---

## 8. Canonical finite-memory quasigroup completions

### Theorem 8.1 (one fixed shape with iid recoverable innovations)

Let \(G\) be a finite set, let

\[
 P=\{0=s_0<s_1<\cdots<s_{r-2}<s_{r-1}=D\},           \tag{8.1}
\]

and let \(q:G^r\to G\) be an \(r\)-ary quasigroup: fixing all but any one
input makes the remaining-input map a bijection of \(G\). Let
\(\vartheta\) be a full-support probability on \(G\). Define a \(D\)-register
Markov chain by

\[
 P(X_{t+D}=z\mid X_t,\ldots,X_{t+D-1})
 =\vartheta\!\left(q(X_{t+s_0},\ldots,
                   X_{t+s_{r-2}},z)\right).           \tag{8.2}
\]

Then:

1. the uniform law on \(G^D\) is stationary;
2. the register chain is primitive and its two-sided shift mixes at all
   finite orders;
3. every translated \(P\)-row has law

   \[
    P(x_0,\ldots,x_{r-1})
     =|G|^{-(r-1)}\vartheta(q(x_0,\ldots,x_{r-1}));    \tag{8.3}
   \]

4. every proper marginal in (8.3) is uniform product; and
5. the syndromes

   \[
      \Xi_t=q(X_{t+s_0},\ldots,X_{t+s_{r-1}})         \tag{8.4}
   \]

   are iid with law \(\vartheta\) and are recoverable from the scalar
   vertex process.

#### Proof

For fixed earlier inputs, the map \(z\mapsto q(\cdots,z)\) is bijective, so
(8.2) sums to one. For a target register
\((x_1,\ldots,x_{D-1},z)\), sum its incoming transition probabilities over
the missing predecessor \(x_0\). The map
\(x_0\mapsto q(x_0,\ldots,z)\) is also bijective, so the column sum is one.
The transition matrix is doubly stochastic and the uniform register law is
stationary.

Full support means that every possible appended symbol has positive
probability. The de Bruijn register graph is strongly connected, and every
constant register has a positive self-loop. Hence the finite chain is
primitive. A primitive finite-state Markov shift is exponentially mixing
and therefore mixing of every finite order.

Under the uniform register law, the first \(r-1\) selected coordinates in
(8.1) are uniform independent. Multiplying by the transition in (8.2)
gives (8.3). Summing over any omitted coordinate uses the corresponding
quasigroup bijection and gives a uniform proper marginal.

Equivalently, generate fresh iid \(\Xi_t\sim\vartheta\) and use the unique
solution \(z\) of \(q(\cdots,z)=\Xi_t\) as the appended symbol. Finite path
probabilities factor into the uniform initial-register mass and
\(\prod_t\vartheta(\Xi_t)\), proving iid-ness. Equation (8.4) recovers each
innovation from the output path. \(\square\)

At the hard endpoint \(\vartheta\) is a point mass, the register transition
is a permutation of the finite state space. Its invariant system is
periodic/nonmixing unless trivial. Full support is a simple uniform
sufficient condition making the register chain primitive and hence making
the completion an all-orders-mixing stress; it is not necessary for
primitivity, since a proper support can still generate a strongly connected
aperiodic register graph.

### 8.2 Binary parity, overlap triangles, and long boundaries

Take \(G=\mathbb F_2\), \(q(x)=\sum_i x_i\), and write sign variables. If

\[
 \rho=E(-1)^{\Xi_t},                                  \tag{8.5}
\]

then every shape edge has noisy-parity bias \(\rho\). Distinct edge
syndromes are iid even when the translated shapes share scalar sites.
For the Sidon shape \(P=\{0,a,b\}\), the triangle syndromes at centers
\(0,a,b\) give exactly

\[
 E(X_0X_{2a}X_{2b})=\rho^3.                           \tag{8.6}
\]

For any Laurent certificate \(p q=1+z^N\),

\[
 E(X_0X_N)=\rho^{|\operatorname {supp}q|}.             \tag{8.7}
\]

In one fixed recurrence, taking longer certificate multiples makes the
endpoint gap grow and the number of innovations grow. Equation (5.4) gives
the geometric load, while (8.7) shows exact soft contraction. This is fully
compatible with mixing.

The construction realizes one fixed shape. Different endpoint equations can
conflict, so no simultaneous completion of an arbitrary finite catalogue is
claimed. Changing \(P\) changes the Markov source. The construction is not
an infinite pairwise-separated bad-row counterexample for one fixed
transformation. Its role is to disprove every fixed-incidence overlap lemma
which claims that scalar origin alone removes top innovations.

---

## 9. Adversarial model and realizability audit

| model | exchangeability/incidence property | what survives | why it is not an unrestricted counterexample |
|---|---|---|---|
| iid bad blocks \(\lambda^{\otimes K}\) | exact block exchangeability and dissociation | full top law inside each block | product-system or adaptive packing gives only common block labels |
| independently rematched roles | finite separate exchangeability | aligned defect multiplied by \(K^{1-r}\) | alignment has zero limiting density |
| hard/noisy hypergraph XOR | jointly or separately exchangeable AH array | vertex and top-cell latents | arbitrary dense cells lack one-dimensional translate incidence |
| wedge/triangle law (4.2) | exact scalar-site overlap and all \(<r\) product marginals | arbitrary compatible syndrome coupling; iid choice gives \(\rho^2,\rho^3\) | finite incidence law has no fixed mixing-\(\mathbb Z\) catalogue |
| quasigroup secret sharing | every proper edge marginal product | full edge syndrome | no algebraic GF(2) boundary in general |
| primitive quasigroup recurrence | literal overlapping translates in one scalar source; all-order mixing | iid recoverable edge innovations | fixed shape/finite register, not an escaping bad row |
| Bernoulli scalar source | all distinct site marks iid | only deterministic identities caused by repeated sites | no nonzero top defect on a separated site row |
| superlacunary Sidon shapes | only one-site overlaps; triangle still exists | wedge/triangle high-arity boundaries | full-face and bounded repeated overlaps are absent |
| hypothetical least-order source | all finite incidence potentials and common translations coexist | nonzero cluster top response | exactly the unresolved object |

Hard parity demonstrates that a bounded-load two-endpoint boundary would be
decisive. Noisy parity demonstrates that valid cancellation can attenuate to
zero. Quasigroup sharing shows that group linearity cannot be assumed.
Bernoulli and primitive Markov systems separate all-orders mixing from the
stronger, false assertion that every finite overlap innovation vanishes.

---

## 10. Exact theorem-strength classification

### 10.1 Unconditional finite lemmas proved here

Starting from a least failed order and an arbitrary signed row, the report
proves:

1. the fully quantified adaptive translated-block packing bound (2.1),
   using qualitative twofold mixing only;
2. the iid-block cluster conclusion (2.6) and the finite-error independent
   role-rematching formula (2.9);
3. the exact integer incidence-potential/cycle criterion (3.1)--(3.2);
4. the translate-sumset and dense-edge bounds (3.3)--(3.5);
5. Sidon one-overlap rigidity and the first wedge/triangle incidence;
6. the exact scalar-vertex wedge and triangle laws (4.2), their support
   audit, and their \(\rho^2,\rho^3\) boundary biases;
7. the sharp equal-mean edge-product interval (4.8);
8. the exact noisy-parity tensor bound (4.12), excluding locally factorized
   hardening beyond the one-lane bias;
9. the GF(2) boundary identity, finite-ring two-endpoint certificate, and
   certificate-load bound (5.2)--(5.4);
10. the controlled-load hard-parity contradiction (5.8)--(5.10);
11. the typed role-boundary identity (6.2)--(6.4);
12. the dense Aldous--Hoover null-incidence classification; and
13. the primitive quasigroup Markov completion with iid recoverable
    innovations, Theorem 8.1.

### 10.2 Claims blocked by explicit models or identities

The following implications are false under the displayed intermediate
hypotheses:

* many disjoint translated blocks create independent role symmetry;
* block exchangeability changes the internal cluster law;
* a Sidon shape has no nontrivial overlap incidence;
* equal nonzero edge means force a nonzero product around a wedge or cycle;
* a dense AH limit retains a sparse translated-edge conditioning event;
* dissociation removes lower-face or top-cell latents;
* one scalar site name makes every complete-edge innovation trivial;
* uncoloured Laurent cancellation applies to role-coloured readers;
* tensor or decision-theoretic hardening automatically yields a product of
  fixed local site readers;
* \(\epsilon_m\to0\) for a hard cluster controls a moving certificate of
  weight \(k_m\); or
* a fixed-shape primitive recurrence realizes an infinite moving bad row.

### 10.3 The first missing origin-sensitive statement

A sufficient closing statement can be written directly. Let

\[
 C_{m,c}=\prod_{i<r}f_i(Z_{c+p_i(m)})                 \tag{10.1}
\]

be a fixed top witness with \(EC_{m,0}\to\rho\ne0\). One would need finite
center sets \(Q_m\), an integer \(s<r\), fixed bounded local readers
\(g_0,\ldots,g_{s-1}\), pairwise-separated physical times
\(t_{0,m},\ldots,t_{s-1,m}\), and an exact reduction of the typed product
(6.2) to \(\prod_{\ell<s}g_\ell(Z_{t_{\ell,m}})\), such that

\[
 \liminf_m\left|
 E\prod_{c\in Q_m}C_{m,c}
 -\prod_{\ell<s}E g_\ell(Z_0)
 \right|>0.                                           \tag{10.2}
\]

Lower-order mixing would make the displayed difference tend to zero and
contradict (10.2). Equivalently, the former nonzero-expectation formulation
would suffice together with \(\prod_{\ell<s}E g_\ell=0\). In the uncoloured
hard sector, Lemma 5.1 and Proposition 5.2 give the corrected defect when
\(k_m\epsilon_m\to0\): the endpoint expectation tends to one, whereas its
two-site mixing baseline is \((Ef)^2<1\). For the actual soft role-coloured
sector, three independent obstructions remain:

1. the typed boundary need not cancel at scalar overlaps;
2. individual edge means do not control their product; and
3. any successful certificate may have an uncontrolled moving load.

An alternative AH formulation would assert that the complete-edge
innovation in a rooted sparse incidence limit is measurable from a proper
face or has zero top Hoeffding coordinate. The primitive recurrence
disproves this for fixed-shape one-source arrays. To survive, such a theorem
must use the same readers across an infinite escaping off-diagonal catalogue.
That extra cross-scale assertion is equivalent in strength to the desired
order descent.

No weaker generic exchangeability conclusion is identified.

### 10.4 Quantifier and provenance audit

1. Negative and interlaced original rows are handled only by a common shift
   and a finite-order subsequence.
2. Every cluster limit along \(m\) is ordinary; no Cesaro or density-one
   replacement occurs.
3. Lemma 2.1 freezes \(m\) and every old block before the next translation
   tends to infinity.
4. Packing centers may depend on \(m,K,\varepsilon\); no uniform mixing rate
   is inferred.
5. Random label averages are finite laws, not deterministic graph-row
   realizations unless separately constructed.
6. Literal overlap means equality of integer site potentials, not equality
   in distribution or postselected labels.
7. Shared sites carry one underlying \(Z\)-mark but may carry different role
   functions.
8. The wedge and triangle probability laws are asserted only after their
   incidence-vector independence and character-support conditions are
   checked.
9. The finite-ring proof covers non-squarefree \(p\); the certificate-load
   proof works in the polynomial/Laurent domain and records every translate.
10. The Markov recurrence uses one fixed finite shape. It is not promoted to
    a source realizing all moving shapes.
11. A claim that cell noise vanishes is rejected unless it retains the
    sparse incidence event and proves proper-face measurability.
12. Full-edge NP classifiers and majority decoders are not treated as
    locally factorized translated site readers.
13. The missing statement (10.2) would itself contradict a least failed
    order, so it is classified as theorem-strength.

### 10.5 Verification artifact

`verify_r638_exchangeable_overlap.py` uses only the Python standard library.
It checks:

* Sidon wedge and triangle intersections, boundaries, and noisy-parity laws;
* the sharp equal-mean sign-product bounds, including zero-product soft
  examples and the high-bias extremizer;
* the exact noisy-parity tensor Fourier formula, its local \(|\rho|\) bound,
  and dictator equality;
* the finite-ring Laurent certificate, two-endpoint boundary, load bound,
  and surviving role-colour boundary;
* independent role-rematching dilution and translated-edge density;
* the primitive binary scalar recurrence and its exact \(\rho^3\) doubled
  triangle;
* a ternary quasigroup completion, double stochasticity, primitivity, and
  proper-product row marginals; and
* the TV telescope used in translated-block packing.

The checker verifies constants and finite identities; it does not simulate
an escaping off-diagonal counterexample.
