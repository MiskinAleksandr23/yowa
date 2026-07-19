# R-640 — Mixing role tags and translated overlap complexes

**Status.**  Completed independent auxiliary-tag audit.  The legal product
extension by a Bernoulli (or, more generally, all-orders mixing) tag system
does reflect the original least-order defect, but it cannot correlate the
roles of a pairwise separated bad row.  The central result below is an exact
factorization theorem for arbitrary fixed bounded tagged observables.  After
fiber averaging, every such argument is an argument on the original graph
joining with one independently averaged reader at each role.

Finite translated overlap complexes can make iid characters cancel at shared
sites.  Their expansion is also exact: the tags merely impose local charge
conservation, while the surviving coefficient is a new base overlap moment.
Already for the three-role triangle that moment is generically a six-site
moment (with bounded-difference coalescences treated by the cluster lemma),
not controlled by the original three-site defect or by twofold mixing.  Uniform
finite-field translate complexes either retain a boundary, reproduce a
dilated copy of the same shape, or require a shape-dependent and potentially
growing quotient.  Soft parity constraints then attenuate by a product of
their Fourier biases.

Thus no legal arity reduction or role-colour homogenization is obtained.
Independent all-orders tags alone are excluded for direct fixed tagged
readers.  Combining their local filters with a new same-source gluing theorem
remains unexcluded and is exactly the overlap gap below.  Global and periodic
shared phases are not mixing.  A genuinely mixing compact
skew extension whose higher twisted coefficient is deliberately aligned with
the bad base row is neither constructed nor ruled out.  Producing that
alignment, while retaining fixed endpoint readers, is the exact surviving
theorem-strength gap.

---

## 0. Set-up and verdict

Let \(T\) be an invertible probability-preserving transformation on
\((X,\mu)\).  At the least order \(r\geq 3\) at which mixing fails, pass to a
subsequence and normalize one time to zero.  We may write the bad signed row
as

\[
 n_{0,m}=0,\qquad |n_{i,m}-n_{j,m}|\longrightarrow\infty\quad(i\ne j),
                                                               \tag{0.1}
\]

with fixed bounded readers \(f_0,\ldots,f_{r-1}\).  Expanding each reader
around its mean and using mixing at every proper lower order shows that the
failure is carried by the fully centered term.  Thus, after another
subsequence, we can and do assume

\[
 \int f_j\,d\mu=0,\qquad
 \int_X\prod_{j<r} f_j(T^{n_{j,m}}x)\,d\mu(x)
       \longrightarrow \rho\ne0.                    \tag{0.2}
\]

The readers in (0.2) need not be equal.  The proposed tag mechanism is meant
to coordinate those different roles while ultimately leaving a correlation
of fewer fixed observables.

Let \(B\) be a Bernoulli shift on \((Y,\nu)\), or any system mixing of every
finite order, independent of \(X\).  Put \(S=T\times B\).  This passage is
legal:

* if \(T\) and \(B\) are twofold mixing, then \(S\) is twofold mixing;
* taking \(F_j(x,y)=f_j(x)\) reproduces (0.2) exactly, so the base defect
  reflects to the extension;
* all auxiliary observables below are fixed independently of \(m\).  A tag
  which contains \((n_{0,m},\ldots,n_{r-1,m})\), a moving edge length, or a
  tuple-dependent offset is not admitted.

Row-derived times and their formal sums may of course occur as translation
anchors in a correlation calculation.  What must stay fixed is the finite
combinatorial recipe and every reader at a proposed lower-order endpoint.
A complex whose number of copies, role products, or endpoint formulas changes
unboundedly with \(m\) is not a reduction to fixed lower-order observables.

The product-mixing assertion follows first for rectangular functions and
then for bounded measurable functions by the same density argument used in
Theorem 1.2 below.

The audit's conclusions are:

1. **Independent all-orders tags factor completely.**  If the base graph
   joinings converge to \(\lambda\), then the tagged graph joinings converge
   to \(\lambda\otimes\nu^r\).  For arbitrary fixed bounded
   \(F_j:X\times Y\to\mathbb C\), their limiting correlation is

   \[
    \int_{X^r}\prod_{j<r}\overline F_j(x_j)\,d\lambda,
    \qquad
    \overline F_j(x)=\int_YF_j(x,y)\,d\nu(y).        \tag{0.3}
   \]

   Consequently centered iid colours vanish, uncentered colours only change
   the fixed reader at each role by fiber averaging, and a common tagged
   reader becomes one common averaged base reader.  It cannot isolate an
   ordered tuple of different readers.

2. **Local overlap cancellation is only a filter.**  In a finite complex of
   translated copies, all-orders mixing factors the tag integral over the
   bounded-difference clusters.  For iid compact-group site tags, the factor
   is one precisely when the incident character charges sum to zero at every
   physical site, and is zero otherwise.  If it is one, the base overlap
   moment remains untouched; no nonvanishing statement for that new moment
   follows.

3. **The triangle stress exposes the gap.**  Three translates of
   \(\{0,a_m,b_m\}\) admit a nontrivial \(\mathbb F_2\) charge assignment
   with zero local boundary.  The surviving base integrand occupies
   \(0,a_m,b_m,2a_m,a_m+b_m,2b_m\) and has readers
   \(f_0,f_1f_0,f_2f_0,f_1,f_2f_1,f_2\).  Neither (0.2) nor lower-order
   mixing controls it.

4. **Finite algebra does not supply a uniform dynamical identity.**  The
   group-ring boundary of uniform translates is \(P_HR\).  It cannot vanish
   in a Laurent polynomial domain; Frobenius gives a dilated shape of the
   same cardinality.  In one variable a shape polynomial over a finite field
   does divide some binomial, but the quotient and its endpoint depend on the
   moving shape and may grow.  This is a finite algebraic stress, not a legal
   fixed-observable reduction.  Independent noisy constraints additionally
   reduce the endpoint bias from \(\theta\) to \(\theta^k\).

5. **Coupled skew tagging is a distinct unclosed tag class.**  A genuinely mixing
   compact cocycle over the base can leave neutral higher twisted
   correlations, so it is not covered by the independent-product theorem.
   Twofold mixing controls its two-character matrix coefficients, not the
   required \(r\)-character row.  No cocycle satisfying all of the required
   alignment and fixed-endpoint conditions is produced here.

---

## 1. The independent-tag factorization theorem

### 1.1 Graph joinings

For each row define the base and tag graph joinings

\[
 \begin{aligned}
  \lambda_m
    &:=\bigl(x\mapsto(T^{n_{0,m}}x,\ldots,T^{n_{r-1,m}}x)\bigr)_*\mu,
       \\
  \kappa_m
    &:=\bigl(y\mapsto(B^{n_{0,m}}y,\ldots,B^{n_{r-1,m}}y)\bigr)_*\nu.
                                                               \tag{1.1}
 \end{aligned}
\]

Identifying \((X\times Y)^r\) with \(X^r\times Y^r\), the graph joining of
\(S=T\times B\) is **exactly**

\[
 \eta_m=\lambda_m\otimes\kappa_m.                 \tag{1.2}
\]

This equality, rather than a heuristic independence statement, is the basic
ledger.  It follows because the common sources \(x\) and \(y\) are
independent and the two row maps act on different coordinates.

Assume along the selected subsequence that \(\lambda_m\) converges as a
joining to \(\lambda\).  Equivalently for the present purpose, all
correlations against products of fixed bounded coordinate functions have
limits given by \(\lambda\).  Such a subsequence can be selected on a
countable dense family.  Since \(B\) mixes of order \(r\), (0.1) gives

\[
 \kappa_m\longrightarrow \nu^r.                   \tag{1.3}
\]

Therefore (1.2) suggests \(\eta_m\to\lambda\otimes\nu^r\).  The following
form proves the conclusion for all fixed measurable tagged readers and not
only continuous or rectangular ones.

### 1.2 Arbitrary fixed measurable tagged readers

**Theorem 1.2 (fiber-averaging theorem).**  Suppose (0.1),
\(\lambda_m\to\lambda\), and \(B\) is mixing of order \(r\).  For every
fixed \(F_0,\ldots,F_{r-1}\in L^\infty(\mu\otimes\nu)\), define

\[
 \overline F_j(x):=\int_YF_j(x,y)\,d\nu(y).        \tag{1.4}
\]

Then

\[
 \lim_m\int_{X\times Y}
        \prod_{j<r}F_j(T^{n_{j,m}}x,B^{n_{j,m}}y)\,d\mu(x)d\nu(y)
   =\int_{X^r}\prod_{j<r}\overline F_j(x_j)\,d\lambda.          \tag{1.5}
\]

**Proof.**  First let every reader be a finite rectangular sum,

\[
 F_j(x,y)=\sum_{q=1}^{N_j}a_{j,q}(x)b_{j,q}(y).     \tag{1.6}
\]

Expanding the product in (1.5), each summand splits exactly into

\[
 \left(\int_X\prod_{j<r}a_{j,q_j}(T^{n_{j,m}}x)\,d\mu\right)
 \left(\int_Y\prod_{j<r}b_{j,q_j}(B^{n_{j,m}}y)\,d\nu\right).
                                                               \tag{1.7}
\]

The first factor tends to its \(\lambda\)-integral and the second, by
order-\(r\) mixing, tends to \(\prod_j\int b_{j,q_j}\,d\nu\).  Summing the
finitely many terms gives (1.5), because fiber averaging (1.6) replaces each
\(b_{j,q}\) by its mean.

For general bounded measurable \(F_j\), let \(M\) bound all their
\(L^\infty\)-norms.  Conditional expectation on an increasing family of
finite product partitions gives rectangular sums \(G_j\) such that

\[
 \|G_j\|_\infty\le M,
 \qquad \|F_j-G_j\|_{L^1(\mu\otimes\nu)}<\varepsilon.            \tag{1.8}
\]

The telescoping product inequality and invariance give, uniformly in \(m\),

\[
 \left|\int\prod_jF_j\circ S^{n_{j,m}}
             -\int\prod_jG_j\circ S^{n_{j,m}}\right|
 \le M^{r-1}\sum_j\|F_j-G_j\|_1
 <rM^{r-1}\varepsilon.                           \tag{1.9}
\]

Moreover
\(\|\overline F_j-\overline G_j\|_{L^1(\mu)}
 \le\|F_j-G_j\|_1\).  Every coordinate marginal of \(\lambda\) is \(\mu\),
so the same telescoping bound controls the two right sides of (1.5).  Apply
the rectangular case to the \(G_j\), then let \(\varepsilon\downarrow0\).
\(\square\)

The proof also shows exactly why fixed nonlocal Bernoulli functions do not
escape the theorem: no cylinder or finite-range assumption was made.

### 1.3 Immediate no-go consequences

For product readers \(F_j(x,y)=g_j(x)\psi_j(y)\), (1.5) becomes

\[
 \lim_m\int\prod_jg_j(T^{n_{j,m}}x)\psi_j(B^{n_{j,m}}y)
 =\left(\prod_j\int\psi_j\,d\nu\right)
   \int_{X^r}\prod_jg_j(x_j)\,d\lambda.            \tag{1.10}
\]

Thus one centered tag kills the coefficient; noncentered tags merely scale
it.  In particular, attaching role-specific tags to the \(f_j\) preserves
their being role-specific.  It does not homogenize them.

If a single common tagged observable \(F\) is used at all roles, (1.5) sees
only the single common base observable \(\overline F\):

\[
 \lim_m\int\prod_{j<r}F\circ S^{n_{j,m}}
   =\int_{X^r}\prod_{j<r}\overline F(x_j)\,d\lambda.             \tag{1.11}
\]

There is no term-by-term recovery of the ordered coefficient
\(\lambda(f_0\otimes\cdots\otimes f_{r-1})\) from (1.11).  Ordinary scalar
polarization recovers only symmetrized combinations of the positional
multilinear form; that symmetrization may cancel even when the ordered term
in (0.2) is nonzero.

---

## 2. Role selectors, permutations, and Fourier phases

### 2.1 Iid site selectors average over all assignments

Let an iid tag \(c\) be uniform on \(\{0,\ldots,r-1\}\), and use the common
reader

\[
 F(x,c)=f_c(x).                                    \tag{2.1}
\]

At separated row sites the colors are asymptotically independent, so the
exact limiting expansion is

\[
 \frac1{r^r}\sum_{(a_0,\ldots,a_{r-1})\in\{0,\ldots,r-1\}^r}
 \int_{X^r}\prod_{j<r}f_{a_j}(x_j)\,d\lambda.      \tag{2.2}
\]

There are \(r^r\) assignments, only \(r!\) of which are permutations, and
the desired ordered assignment occurs once.  Equation (2.2) gives neither
its sign nor a lower bound for it.  Replacing (2.1) by
\(f_j(x)1_{\{c=j\}}\) at role \(j\) isolates and scales (0.2), but the
readers are again different; this is just (1.10), not homogenization.

A random permutation would have to be **shared** by all row sites to remove
the non-permutation assignments.  If it is stored as a global invariant tag,
its nonconstant events are invariant, so the extension is not ergodic and
hence not mixing.  If a finite global phase is advanced by a fixed rotation,
its nontrivial characters are eigenfunctions and again prevent mixing.  If
one instead places independent permutations at the sites, one returns to
(2.2).

### 2.2 Finite compact and Fourier tags

Let \(K\) be a finite or compact abelian group with Haar probability, and
expand fixed tag functions in characters.  Along the direct separated row,
Theorem 1.2 integrates every character at its own role.  A nontrivial
character has mean zero, hence every tensor containing one vanishes.  Only
the zero Fourier mode at each role survives:

\[
 \prod_{j<r}\int_K\psi_j(k)\,dk.                   \tag{2.3}
\]

This remains true for vector-valued finite Fourier packages and for any
fixed finite family of scalar phases.  Algebraic polarization outside the
dynamics can compare several resulting scalar identities, but it does not
manufacture a shared dynamical phase or prove that one fixed lower-order
endpoint coefficient is nonzero.

The distinction is sharp.  A single Haar variable \(k\) shared globally
would satisfy
\(\int\chi(k)\overline{\chi(k)}\,dk=1\), whereas two iid site variables give
zero.  The first mechanism is precisely the invariant compact factor which
breaks mixing; the second is precisely the factorized situation in
Theorem 1.2.

---

## 3. Finite translated overlap complexes

The direct row has no tag overlaps.  One can nevertheless multiply finitely
many translated copies of a row identity so that some occurrences occupy the
same physical time.  This section records exactly what an all-orders mixing
tag system then contributes.

### 3.1 Cluster factorization and local charge

Let \(E\) be a fixed finite occurrence set.  Occurrence \(e\) is evaluated at
an integer time \(u_{e,m}\) and carries a fixed bounded tag function
\(\psi_e\).  After a subsequence, declare \(e\sim e'\) when
\(u_{e,m}-u_{e',m}\) stays bounded.  Integer boundedness and finiteness allow
one more subsequence on which, in each equivalence class \(C\),

\[
 u_{e,m}=v_{C,m}+d_e                              \tag{3.1}
\]

with fixed offsets \(d_e\).  Distinct class representatives separate.

**Lemma 3.1 (tag cluster factorization).**  If \(B\) mixes of all orders,
then

\[
 \int_Y\prod_{e\in E}\psi_e(B^{u_{e,m}}y)\,d\nu(y)
 \longrightarrow
 \prod_{C\in E/{\sim}}
   \int_Y\prod_{e\in C}\psi_e(B^{d_e}y)\,d\nu(y).               \tag{3.2}
\]

**Proof.**  Put
\(\Psi_C(y)=\prod_{e\in C}\psi_e(B^{d_e}y)\).  The left side of (3.2) is
\(\int\prod_C\Psi_C(B^{v_{C,m}}y)d\nu\), and the representatives are
pairwise separated.  Mixing of order equal to the number of classes gives
the claimed product. \(\square\)

For the iid site shift \(Y=K^{\mathbb Z}\), take
\(\psi_e(y)=\chi_e(y_0)\), where \(\chi_e\in\widehat K\).  If the only
bounded-difference relations are exact collisions, Haar orthogonality gives
the stronger exact finite-pattern identity

\[
 \mathbb E\prod_{e\in E}\chi_e(y_{u_e})
 =\prod_{s\in\{u_e:e\in E\}}
   1_{\{\prod_{e:u_e=s}\chi_e=1\}}.                \tag{3.3}
\]

In additive charge notation, the factor is one iff

\[
 \sum_{e:u_e=s}q_e=0\quad\hbox{at every physical site }s,        \tag{3.4}
\]

and is zero otherwise.  This is the promised cancellable-colour rule.

Crucially, (3.3) only filters the accompanying base expansion.  If (3.4)
holds, the tag factor is exactly one and the integral left to estimate is

\[
 \int_X\prod_{e\in E}g_e(T^{u_{e,m}}x)\,d\mu(x),                 \tag{3.5}
\]

with readers at a collision multiplied together.  The original defect gives
one coefficient of one graph joining.  It gives no general information on
the new overlap joining in (3.5).

### 3.2 The three-role triangle

Write the original three-role shape as

\[
 H_m=\{0,a_m,b_m\}.                                \tag{3.6}
\]

Take three copies anchored at \(0,a_m,b_m\).  Over \(K=\mathbb F_2\), give
their occurrences, in role order \((0,1,2)\), the charge rows

\[
 Q=
 \begin{pmatrix}
  0&1&1\\
  1&0&1\\
  1&1&0
 \end{pmatrix}.                                    \tag{3.7}
\]

The complete site ledger is

\[
\begin{array}{c|c|c}
 \text{site}&\text{incident charges}&\text{base reader}\\ \hline
 0       &0                 &f_0\\
 a_m     &1+1               &f_1f_0\\
 b_m     &1+1               &f_2f_0\\
 2a_m    &0                 &f_1\\
 a_m+b_m &1+1               &f_2f_1\\
 2b_m    &0                 &f_2.
\end{array}                                                       \tag{3.8}
\]

Every charge sum is zero, so the iid tag expectation is one.  The base
moment which remains is

\[
 \int_X
  f_0(x)
  (f_1f_0)(T^{a_m}x)
  (f_2f_0)(T^{b_m}x)
  f_1(T^{2a_m}x)
  (f_2f_1)(T^{a_m+b_m}x)
  f_2(T^{2b_m}x)\,d\mu(x).                          \tag{3.9}
\]

For a generic, for instance superlacunary, choice of \(a_m,b_m\), these are
six separated sites.  The least-order assumption controls all proper
subcorrelations of the original three sites, but not this six-site
coefficient.  It may vanish or cancel even though (0.2) tends to \(\rho\).
If some sites in (3.8) coalesce, Lemma 3.1 gives the corresponding fixed
cluster product; again no implication from (0.2) follows.

There is a second useful ledger.  Put charge one on every occurrence in all
three copies.  The charges at \(a_m,b_m,a_m+b_m\) cancel and the boundary is

\[
 \{0,2a_m,2b_m\}.                                  \tag{3.10}
\]

When \(f_0=f_1=f_2=f\) is an \(\mathbb F_2\)-valued sign with \(f^2=1\),
the same cancellations occur in the base integrand and leave the correlation
of \(f\) on the doubled triangle.  This is an exact identity, but it has
arity three, not lower arity.  With genuinely different readers the shared
sites instead carry the products displayed in (3.8).

The lesson from (3.7)--(3.10) is not that overlap cancellation is
impossible.  It is that tag cancellation and nonvanishing of the resulting
base coefficient are separate assertions.  The first is finite linear
algebra; the second is the missing dynamical gluing lemma.

---

## 4. Finite-field translate algebra as a stress test

This section is deliberately limited to an algebraic stress test.  It does
not turn a shape-dependent polynomial quotient into a legal fixed tagged
observable.

### 4.1 Uniform charge and the group-ring boundary

Let \(G\cong\mathbb Z^d\), let \(H\subset G\) be a finite shape, and use
formal Laurent monomials \(z^h\).  For unit occurrence charges over
\(\mathbb F_p\), put

\[
 P_H(z)=\sum_{h\in H}z^h,
 \qquad R(z)=\sum_a c_a z^a.                        \tag{4.1}
\]

Here \(c_a\) records the multiplicity or charge of a copy translated by
\(a\).  The local incidence boundary of the translate multiset is exactly

\[
 P_H(z)R(z).                                       \tag{4.2}
\]

Since \(\mathbb F_p[z_1^{\pm1},\ldots,z_d^{\pm1}]\) is an integral domain,

\[
 P_HR=0,\quad H\ne\varnothing \quad\Longrightarrow\quad R=0.    \tag{4.3}
\]

Thus no nonzero finite translate-charge polynomial \(R\) can cancel at every
site.  (Formal coefficient cancellation can make a displayed multiset reduce
to \(R=0\), for example by taking \(p\) identical copies in characteristic
\(p\); that is not a nonzero charge family.)  This statement does not cover
role-dependent matrices such as (3.7); it is precisely a statement about the
uniform-charge ansatz.

In characteristic \(p\), Frobenius gives

\[
 P_H(z)^p=\sum_{h\in H}z^{ph}.                     \tag{4.4}
\]

Taking \(R=P_H^{p-1}\) therefore leaves the dilated boundary \(pH\).  It has
the same cardinality as \(H\), so the universal identity (4.4) does not
reduce arity.  The doubled triangle (3.10) is the case \(p=2\).

### 4.2 One-variable binomial multiples

There is a tempting but nonuniform fact in one variable.

**Lemma 4.2.**  Let \(P\in\mathbb F_q[z]\) have nonzero constant term.
After normalization by its leading coefficient, there exists \(N>0\) such
that

\[
 P(z)\mid z^N-1.                                   \tag{4.5}
\]

**Proof.**  In a finite splitting field every root of the square-free radical
of \(P\) is nonzero and hence has finite multiplicative order.  Choose \(M\)
divisible by all those orders.  Then the radical divides \(z^M-1\).  Choose
\(p^s\) at least the largest root multiplicity in \(P\), where
\(p=\operatorname{char}\mathbb F_q\).  Frobenius gives

\[
 (z^M-1)^{p^s}=z^{Mp^s}-1,
\]

which contains every root with sufficient multiplicity. \(\square\)

For example over \(\mathbb F_2\),

\[
 (1+z+z^2)(1+z)=1+z^3.                             \tag{4.6}
\]

Accordingly a finite translate complex can sometimes leave only two formal
endpoints.  This does not close the dynamical problem:

* for a moving row, \(P=P_{H_m}\), both \(N_m\) and the quotient
  \((z^{N_m}-1)/P_{H_m}\) depend on the whole moving shape;
* the quotient support and multiplicities have no uniform bound and can grow
  with \(m\);
* row-derived anchors are legitimate inside a correlation calculation, but a
  changing or growing quotient is not one fixed finite expansion; putting its
  moving offsets inside the tag would also violate the tag-legality rule;
* even a fixed finite quotient only says which character boundary survives.
  It still does not prove that the accompanying base overlap moment is
  nonzero or equals a controlled function of (0.2).

In a hard deterministic constraint model, multiplying all constraints in a
binomial complex really would impose the endpoint relation (4.5).  A
stationary system with a nondecaying relation visible between arbitrarily
distant endpoints cannot be twofold mixing.  Thus the hard version gains its
power by violating the required dynamical hypothesis.

### 4.3 Soft parity and quasigroup constraints

The finite noisy model makes the other failure quantitative.  Suppose each
local character constraint has an independent noise \(\varepsilon_i\) with

\[
 \mathbb E\chi(\varepsilon_i)=\theta,
 \qquad |\theta|<1.                                \tag{4.7}
\]

After composing \(k\) constraints, all internal characters cancel but the
endpoint character is multiplied by \(\prod_{i=1}^k\chi(\varepsilon_i)\).
Consequently

\[
 \mathbb E\prod_{i=1}^k\chi(\varepsilon_i)=\theta^k.             \tag{4.8}
\]

The same Fourier calculation applies to finite abelian quasigroup or parity
channels, with the relevant nontrivial Fourier coefficient in place of
\(\theta\).  Thus a shape-dependent quotient whose number of constraints
tends to infinity loses its endpoint signal.  Correlated noises could avoid
(4.8), but their persistent shared component is exactly another global or
higher-order alignment object; it is not supplied by iid mixing tags.

Equations (4.5)--(4.8) isolate the quantitative version of the missing lemma:
one would need same-source gluing through a moving complex while retaining a
nonzero coefficient uniformly in the number of copies.

---

## 5. Fixed offsets, edge tags, and marker blocks

### 5.1 Fixed offsets cannot track a separated row

Let \(Q\subset\mathbb Z\) be any fixed finite set of offsets used by a
cylinder tag.  From (0.1), for all large \(m\),

\[
 (n_{i,m}+Q)\cap(n_{j,m}+Q)=\varnothing\qquad(i\ne j).           \tag{5.1}
\]

Indeed an intersection would make
\(n_{i,m}-n_{j,m}\in Q-Q\), a fixed finite set.  Hence fixed
finite-cylinder/finite-offset tags cannot create a cross-role shared site.
Arbitrary fixed nonlocal bounded tags are handled instead by Theorem 1.2 and
Section 5.2.  To force a literal shared site directly requires an offset
\(n_{j,m}-n_{i,m}\), which encodes the moving tuple and is illegal.

Superlacunary rows remove accidental rescue by more elaborate bounded
complexes.  For example, choose
\(n_{j,m}=N_m^{L_j}\) with distinct fixed exponents and \(N_m\to\infty\).
For each fixed coefficient bound \(C\), every relation

\[
 \sum_j c_jn_{j,m}=0,
 \qquad |c_j|\le C,                                \tag{5.2}
\]

is eventually the trivial relation: the highest power dominates the sum of
the lower powers.  Thus a fixed bounded-degree translate recipe has only its
formally forced coincidences.  It cannot rely on sporadic arithmetic
collisions.  Shape-dependent high-degree quotients from Section 4 fall
outside this statement, exactly as they fall outside the legality rule.

### 5.2 Edge-indexed iid tags

One may try to give every unordered pair \(\{i,j\}\subset\mathbb Z\) an iid
label and let the shift translate both endpoints.  Grouping edges by their
left endpoint identifies this system with a Bernoulli shift whose one-time
alphabet contains the countable family of positive edge lengths.  It is
therefore mixing of all orders, and Theorem 1.2 applies to **every fixed
bounded measurable root observable**, including one which examines
infinitely many incident edges.

The apparent loophole is that the roots \(n_{i,m}\) and \(n_{j,m}\) are both
incident to the label of their common edge.  A fixed measurable root function
has vanishing influence from a specified edge as its length tends to
infinity.  Formally, approximate it in \(L^1\) by a finite edge cylinder; for
large \(m\) the common moving edge lies outside that cylinder, and the
uniform telescoping estimate (1.9) finishes the argument.  Reading that edge
with nonvanishing prescribed weight would require the root observable to know
the moving distance \(n_{j,m}-n_{i,m}\).

### 5.3 Marker and block tags

A fixed Bernoulli marker, finitary block code, or arbitrary bounded block
observable is already covered by Theorem 1.2.  In a stationary renewal
partition with finite mean block length, the probability that two sites
distance \(d\) apart lie in the same block tends to zero as \(|d|\to\infty\).
Thus the same-block label cannot survive a separated row.  Heavy tails can
make this decay slow, but cannot give that label a nonzero limiting
coefficient.  Any additional global or periodic phase is a separate
nonmixing component, not a consequence of the renewal-block event.

More generally, if a persistent common block label were visible with
nontrivial variance at arbitrarily separated sites, its two-point correlation
would contradict mixing.  A global infinite block is invariant; a periodic
marker supplies an eigenfactor.  Choosing marker scales or offsets after
seeing \(H_m\) again encodes the moving shape rather than providing a fixed
tag system.

### 5.4 Bernoulli base false-positive control

A Bernoulli base cannot itself supply the assumed row (0.2): its graph
joinings on pairwise separated fixed cylinders converge to product measure,
and the conclusion extends to all bounded readers by cylinder density.  It is
nevertheless a useful control for the overlap algebra.  In the triangle
(3.8), independence across the six physical sites gives

\[
 \mathbb E[f_0]
 \mathbb E[f_1f_0]
 \mathbb E[f_2f_0]
 \mathbb E[f_1]
 \mathbb E[f_2f_1]
 \mathbb E[f_2].                                   \tag{5.3}
\]

For centered readers the unshared boundary factors
\(\mathbb E[f_0],\mathbb E[f_1],\mathbb E[f_2]\) make (5.3) zero.  In
particular, exact tag-charge cancellation does not manufacture a base
defect.  The checker verifies this for iid signs.  This stress also shows why
the finite incidence ledger alone cannot certify the nonvanishing missing in
(3.9).

---

## 6. Compact cocycles: what is and is not excluded

The independent-product theorem should not be overstated.  Consider a compact
abelian skew extension of the **base**,

\[
 \widetilde T(x,k)=(Tx,k+\alpha(x)),                \tag{6.1}
\]

on \(X\times K\) with Haar fiber.  Write
\(\alpha_n(x)\) for the cocycle sum, so that
\(\widetilde T^n(x,k)=(T^nx,k+\alpha_n(x))\).  For fixed characters
\(\chi_j\in\widehat K\) and readers \(g_j\), Haar integration gives the
exact expansion

\[
\begin{aligned}
 &\int_{X\times K}\prod_{j<r}
   g_j(T^{n_{j,m}}x)\chi_j(k+\alpha_{n_{j,m}}(x))\,d\mu(x)dk\\
 &\quad=
 1_{\{\prod_j\chi_j=1\}}
 \int_X\prod_{j<r}g_j(T^{n_{j,m}}x)
                    \chi_j(\alpha_{n_{j,m}}(x))\,d\mu(x).       \tag{6.2}
\end{aligned}
\]

Unlike (1.10), the surviving phases in (6.2) depend on the same base point
as the defect.  They need not fiber-average role by role.

There are three distinct cases.

1. If the auxiliary phases come from an independent system which mixes of
   order \(r\), Theorem 1.2 applies and excludes alignment.

2. A constant cocycle, a coboundary times a constant rotation, a global Haar
   phase, or a finite periodic role clock leaves a compact rotation factor.
   A nontrivial fiber character is invariant or an eigenfunction, so the
   extension is not mixing.

3. A genuinely mixing nonproduct skew extension may have neutral higher
   twisted coefficients of the form on the right of (6.2).  Twofold mixing
   requires decay of the corresponding two-character matrix coefficients;
   it does not, just by definition, determine every neutral \(r\)-character
   coefficient along (0.1).

Case 3 is not a construction.  To complete the proposed reduction it would
have to provide simultaneously:

\[
\begin{array}{ll}
\text{(i)}&\widetilde T\text{ is twofold mixing};\\
\text{(ii)}&\text{fixed neutral characters and readers retain a nonzero
twisted coefficient along the given row};\\
\text{(iii)}&\text{a fixed overlap or expansion identity converts that
coefficient to fewer fixed endpoint readers};\\
\text{(iv)}&\alpha\text{ and all observables are chosen without storing the
moving tuple or its offsets.}
\end{array}                                                       \tag{6.3}
\]

Neither twofold mixing nor the original scalar defect (0.2) supplies (ii) or
(iii).  Conversely, the independent-tag theorem does not prove that no
cocycle satisfying (6.3) exists.  Constructing one with a controlled
higher-order coefficient, or proving that every mixing compact cocycle
decorrelates the required row, is theorem-strength input of essentially the
same kind as the missing multiple-mixing step.

Independent Bernoulli cocycle increments do not change this frontier.  When
they are independent of the bad base, their Fourier contributions factor as
in Sections 1 and 4.  Coupling the increments to the base in order to retain
\(\rho\) moves the problem into case 3 and requires a new proof of both
mixing and the aligned higher twisted identity.

---

## 7. Exact frontier

The strongest proved statement is Theorem 1.2:

> Every fixed bounded **direct** role-tag construction coming from an independent
> order-\(r\) mixing auxiliary system collapses, along the bad separated row,
> to coordinatewise fiber averages on the original graph joining.

This includes iid site colours, finite compact/Fourier phases, fixed
Bernoulli markers and blocks, edge-indexed iid labels, and arbitrary fixed
nonlocal bounded functions of any of those systems.  It is stronger than a
cylinder calculation and leaves no measurable tail loophole.

Lemma 3.1 and (3.3) are the strongest overlap statements: translated copies
can enforce exact local charge conservation, but the surviving base
coefficient is a new overlap moment.  The triangle (3.9) is an explicit
witness of that gap.  Finite-field quotients and noisy constraints
show why pure cancellation does not repair the missing nonvanishing and
uniformity.

Accordingly, a successful continuation must add at least one assertion not
available here:

* a same-source gluing inequality that transfers the signed coefficient
  \(\rho\) to a specified overlap moment with a uniform lower bound;
* a fixed bounded translate identity whose lower-order endpoint coefficient
  is algebraically forced to be nonzero, with no tuple-dependent tags;
* or a genuinely mixing coupled cocycle satisfying all four requirements in
  (6.3).

Without such an assertion, role-colour homogenization by legal mixing tags
does not reduce arity.

---

## 8. Finite verification

The exact checker
`math/rokhlin/verify_r640_mixing_role_tags.py` verifies:

* the finite product-law version of (1.5) for nonsymmetric tagged readers;
* a nonzero noisy-parity top coefficient and its annihilation by one centered
  iid tag;
* the \(r^r\) iid selector assignments versus the \(r!\) permutations;
* the zero-boundary matrix (3.7) and the doubled-triangle boundary (3.10);
* GF(2) polynomial multiplication, Frobenius, binomial quotients, and (4.6);
* the exact attenuation identity \(\theta^k\);
* disjoint role clouds for fixed offsets on a superlacunary finite stress;
* vanishing of the cancellable-triangle base moment for iid Bernoulli signs.

Run it with

```bash
python math/rokhlin/verify_r640_mixing_role_tags.py
```

It prints

```text
R-640 mixing role-tag and translate-complex ledgers: PASS
```
