# R-627 — Translated pure interactions, reconstruction, and diffuse DLR phases

**Status:** completed exact fixed-source reconstruction and
statistical-mechanics audit.  No unrestricted order descent, and no
counterexample to Rokhlin's problem, is claimed.

## 0. Verdict

Let \(T\) be an invertible probability automorphism which is mixing through
order \(r-1\), and suppose that order \(r\), \(r\geq3\), first fails along
one ordinary sequence of arbitrary signed, pairwise-separated rows.  Keep
one finite symbolic name and one tuple of fixed readers.  The translated
constraint route has a stronger fixed-source conclusion than a collection
of unrelated finite Gibbs completions, but it stops at a precise diffuse
phase boundary.

After a finite order-type subsequence and a common translation, the row
laws converge to a finite law

\[
 \nu=\pi(1+K),\qquad \pi=\pi_0\otimes\cdots\otimes\pi_{r-1},             \tag{0.1}
\]

where

\[
 E_\pi(K\mid x_I)=0\quad(I\subsetneq[r]),\qquad
 \kappa:=\|K\|_{L^2(\pi)}^2>0.                                         \tag{0.2}
\]

Thus \(K\) is an exact top Hoeffding tensor.  It is not a parity-specific
object.  Every finite full-support pure-synergy law, including nonlinear
quasigroup laws, has this form on its product support.  If

\[
 d:=D(\nu\Vert\pi)>0,                                                   \tag{0.3}
\]

then every nontrivial conditional role cut contains exactly \(d\) nats:

\[
 I_\nu(X_A;X_B\mid X_C)=d                                               \tag{0.4}
\]

whenever \(A,B,C\) partition the roles and \(A,B\ne\varnothing\).

There are six exact conclusions.

1. **The same interaction kernel occurs at every translate in one fixed
   source.**  If the normalized bad shapes are
   \(F_m=\{0<n_1(m)<\cdots<n_{r-1}(m)\}\), with the reader types retained,
   then

   \[
   E_\mu K(Z_t,Z_{t+n_1(m)},\ldots,Z_{t+n_{r-1}(m)})
       \longrightarrow\kappa                                           \tag{0.5}
   \]

   for every \(t\), with an error independent of \(t\).  The analogous
   anchor posterior is one fixed top kernel on the other \(r-1\) roles.
   This is more than finite-catalogue realizability: all kernels live in
   one stationary process and all translates are literal orbit
   translates.

2. **There is quantitative reconstruction at infinity.**  Write

   \[
   {\cal F}_N^+=\sigma(Z_j:j\geq N),\qquad
   {\cal T}_+=\bigcap_N{\cal F}_N^+ .
   \]

   For the earliest role,

   \[
   I(Z_0;{\cal T}_+)\geq d.                                              \tag{0.6}
   \]

   If \(p_*=\min\{\pi_0(a):\pi_0(a)>0\}\), and
   \(P_N=P(Z_0\in\cdot\mid{\cal F}_N^+)\), then for every \(N\)

   \[
   E\,\|P_N-\pi_0\|_{\rm TV}^2\geq {p_*d\over4}.                         \tag{0.7}
   \]

   Hence every coupling of the spin at the anchor to a boundary-free
   copy has disagreement probability at least \(p_*d/4\).  This is
   reconstruction and failure of boundary weak mixing in the canonical
   conditional system, with no DLR assumption and no mixing rate.

3. **The reconstructed phase is necessarily diffuse, not invariant.**
   For a centered fixed anchor reader \(f\), put

   \[
   q=E(f(Z_0)\mid{\cal T}_+).
   \]

   The bad row gives \(\|q\|_2>0\), and the translated kernels detect
   \(q_t=q\circ T^t\) with one fixed positive pairing.  Since
   \({\cal T}_+\) is a factor algebra and \(T\) is mixing, its action is
   itself mixing.  Consequently

   \[
   \langle q,q\circ T^n\rangle\to0,\qquad
   \|q\circ T^n-q\circ T^m\|_2^2\to2\|q\|_2^2
       \quad(|n-m|\to\infty).                                           \tag{0.8}
   \]

   The tail factor is nonatomic and no nonzero reconstructed reader has a
   norm-precompact orbit.  A finite, countable atomic, invariant, or
   compact-orbit boundary law would already contradict twofold mixing.

4. **Every compatible DLR specification is nonunique in a very specific
   way.**  The future tail lies inside the outside-finite-sets tail.
   Therefore any proper specification compatible with the orbit law has
   that law as a nonextreme Gibbs state.  For a shift-covariant
   specification its phase decomposition cannot be the usual stationary
   mixture over finitely or countably many invariant phases.  The phase
   label must itself carry the nonatomic mixing factor in (0.8), with the
   shift moving phases.  DLR nonextremality therefore does not imply
   failure of shift mixing.  Mixing zero-entropy names realize this
   distinction maximally.

5. **Translated likelihoods harden, but only at full arity.**  For each
   fixed \(m\), ergodic averages of the score \(K\) over all translates
   distinguish the literal graph-row process from the independent-row
   process with errors tending to zero.  The exact error is controlled by
   the two mean-ergodic variances in (4.7) below.  Independently, \(k\)
   Cartesian copies give a likelihood test whose two errors are at most

   \[
   \exp\!\left(-{k\kappa^2\over8\|K\|_\infty^2}\right)                  \tag{0.9}
   \]

   before the finite-law approximation error.  Both tests remain
   full-role tests.  Noisy parity keeps its best rolewise correlation
   equal to the original noise bias at every tensor depth; quasirandom
   multiplication can make every rolewise rectangle arbitrarily small
   even when the joint constraint is hard.

6. **A nonlinear constraint cycle descends exactly when it has a bounded
   endpoint certificate.**  If \(K_0\) translated hard constraints imply
   an endpoint relation \(R\), each fails with probability at most
   \(\epsilon\), and

   \[
   1-K_0\epsilon-(\pi_a\otimes\pi_b)(R)>0,                             \tag{0.10}
   \]

   then an escaping endpoint pair violates twofold mixing.  This works
   for arbitrary finite relations and arbitrary signs.  Exact quasigroup
   recurrence at even one shape is a special case and is finite-state,
   hence nonmixing unless trivial.  The soft hypothesis (0.5) supplies no
   such satisfaction probability or endpoint certificate.  Two biased
   error variables can have zero product mean, and independent tensor
   copies preserve that zero.  Likelihood-majority events harden
   distinguishability but are not algebraically composable constraints.

The information-flow consequence of using infinitely many shapes in the
same source is also exact.  Thin to remote bouquets \(B_j\), all sharing
the anchor and otherwise mutually separated.  Then

\[
 \operatorname{TC}(B_1,\ldots,B_J)
 \geq \sum_{j\leq J} I(Z_0;B_j)-H(Z_0)
 \geq J(d-o(1))-H(Z_0).                                                  \tag{0.11}
\]

Thus the translated defects must be linearly redundant in one fixed
source.  The redundancy may remain a pure many-bouquet secret and need not
produce a pair edge.  Superlacunarity makes the bouquets cleaner; it does
not change (0.11) into a bounded endpoint circuit.

The strongest surviving dichotomy is therefore:

\[
\boxed{
\begin{array}{c}
\text{persistent translated pure synergy}\\
\Downarrow\\
\text{quantitative boundary reconstruction and a nontrivial tail phase}
\end{array}}
\]

and then either the phase is atomic/compact, in which case twofold mixing
fails, or it is a nonatomic mixing zero-entropy phase with diffuse orbit,
which is compatible with the standing hypothesis.  To force order
descent one still needs one of three genuinely stronger inputs:

* a compatible contractive or tail-trivial specification;
* a bounded nonlinear endpoint certificate for the soft or hardened
  constraints; or
* a compact role-deleting boundary compressor.

Each input is theorem-strength for the unrestricted problem.  This report
does not replace one missing uniform estimate by another: it proves the
tail reconstruction, phase diffuseness, DLR nonextremality, translate
hardening, entropy-flow redundancy, and exact certificate criterion, and
identifies the precise composability assertion not contained in them.

All limits below are ordinary limits along subsequences.  Whenever two
limits occur, their order is displayed.  No Cesaro average is substituted
for the original bad-row limit, and no moving observable is inserted into
an invocation of mixing.

---

## 1. Fixed finite laws and exact top interactions

### 1.1 Least-order symbolic setup

Bundle the fixed finite-partition readers into a finite stationary name
\((Z_n)_{n\in\mathbb Z}\).  The role alphabets may differ by applying
fixed maps \(\phi_i\) to this common name.  Suppose

\[
 \min_{i\ne j}|n_i(m)-n_j(m)|\to\infty                                \tag{1.1}
\]

and that the fixed bounded centered role readers \(f_i\) satisfy

\[
 E\prod_{i<r} f_i(\phi_i(Z_{n_i(m)}))\longrightarrow\rho\ne0.           \tag{1.2}
\]

There are finitely many temporal order types.  Pass to one ordinary
subsequence, carry the role labels and readers with the permutation, and
subtract the earliest time.  Thus

\[
 0=n_0(m)<n_1(m)<\cdots<n_{r-1}(m),\qquad
 n_{i+1}(m)-n_i(m)\to\infty.                                           \tag{1.3}
\]

This covers negative, signed, and interlaced input rows.  No arithmetic
property of the gaps is used.

Let \(\nu_m\) be the law of the typed row

\[
 (\phi_0(Z_0),\phi_1(Z_{n_1(m)}),\ldots,
                  \phi_{r-1}(Z_{n_{r-1}(m)})).
\]

After a finite-simplex subsequence, \(\nu_m\to\nu\).  Let \(\pi_i\) be the
one-role marginal and \(\pi=\bigotimes_i\pi_i\).  Least-order minimality
gives

\[
 (\operatorname{pr}_I)_*\nu=\pi_I
 \quad\text{for every proper }I\subsetneq[r],                         \tag{1.4}
\]

while (1.2) makes \(\nu\ne\pi\).

Restrict each role alphabet to the support of \(\pi_i\).  Then every
\(\pi\)-atom is positive and \(\nu\ll\pi\).  Put

\[
 L={d\nu\over d\pi},\qquad K=L-1,\qquad
 B=\|K\|_\infty,\quad \kappa=\|K\|_2^2.                                \tag{1.5}
\]

The hard case is allowed: \(L\) may vanish and \(\log L=-\infty\).

### Lemma 1.1 (exact likelihood and Hoeffding kernel)

For every proper \(I\subsetneq[r]\),

\[
 E_\pi(L\mid X_I)=1,\qquad E_\pi(K\mid X_I)=0.                         \tag{1.6}
\]

Hence

\[
 K\in\bigotimes_{i<r}L^2_0(\pi_i),                                    \tag{1.7}
\]

and

\[
 \chi^2(\nu,\pi)=\kappa>0,\qquad
 D(\nu\Vert\pi)=E_\pi[(1+K)\log(1+K)]=d>0.                             \tag{1.8}
\]

Moreover,

\[
 |\rho|
 \leq \|K\|_2\prod_i\|f_i\|_{L^2(\pi_i)}.                              \tag{1.9}
\]

#### Proof

The conditional expectation in (1.6) is the density of the \(I\)-marginal
of \(\nu\) relative to \(\pi_I\), which is one by (1.4).  In a finite
product Hilbert space, the intersection of the kernels of all proper
coordinate conditional expectations is precisely the full top tensor,
proving (1.7).  Equations (1.8) are the definitions.  Finally the product
reader has zero \(\pi\)-expectation, and

\[
 \rho=E_\pi K\prod_i f_i;
\]

Cauchy--Schwarz gives (1.9).  \(\square\)

This is the canonical nonlinear interaction.  Choosing a log potential
\(-\log(1+K)\) is optional and may create hard infinities.  The bounded
score \(K\) is always available.

### Lemma 1.2 (all-cut likelihood identity)

Let \(A,B,C\) partition \([r]\), with \(A,B\ne\varnothing\).  Then

\[
 I_\nu(X_A;X_B\mid X_C)=d.                                             \tag{1.10}
\]

For a complementary cut \(A\sqcup B=[r]\), the exact conditional kernel is

\[
 \nu(dx_A\mid x_B)=\pi_A(dx_A)\,[1+K(x_A,x_B)].                         \tag{1.11}
\]

#### Proof

Every entropy of a proper role set is the sum of its one-role entropies.
Expanding conditional mutual information leaves

\[
 \sum_iH(\pi_i)-H(\nu)=D(\nu\Vert\pi).
\]

For (1.11), the \(B\)-marginal density is one, so division of the joint
density by it gives the formula.  \(\square\)

In particular, the interaction is visible across every complete cut and
invisible after deleting any role.  Dobrushin single-site influence and
unconditional pair dependence are very different notions here: the
conditional law of one role given all the others can depend on every
other coordinate even though every proper marginal is product.

### 1.2 A fixed anchor response

Let \(f_0\) be a centered anchor reader and define

\[
 p(x_1,\ldots,x_{r-1})
 =E_\nu(f_0(X_0)\mid X_1=x_1,\ldots,X_{r-1}=x_{r-1})
 =E_{\pi_0}[f_0(X_0)K(X)].                                             \tag{1.12}
\]

Then

\[
 p\in\bigotimes_{i=1}^{r-1}L^2_0(\pi_i),                              \tag{1.13}
\]

and, writing \(h=\prod_{i>0}f_i\),

\[
 E_\nu[f_0p]=\|p\|_2^2,\qquad
 \|p\|_2\geq{|\rho|\over\|h\|_2}.                                     \tag{1.14}
\]

This is a fixed response rule, not a scale-dependent MAP decoder.

### Lemma 1.3 (finite-simplex error ledger)

Let

\[
 \epsilon_m=\|\nu_m-\nu\|_{\rm TV},\qquad
 \pi_*=\min_{x\in\operatorname{supp}\pi}\pi(x).
\]

If \(L_m=d\nu_m/d\pi\) and \(K_m^\top\) is the full top Hoeffding
projection of \(L_m-1\), then

\[
 \|K_m^\top-K\|_2\leq {2\epsilon_m\over\pi_*}.                         \tag{1.15}
\]

For the fixed limiting kernel,

\[
 \left|E_{\nu_m}K-\kappa\right|\leq2B\epsilon_m,                       \tag{1.16}
\]

and

\[
 \left|E_{\nu_m}(f_0p)-\|p\|_2^2\right|
 \leq2\|f_0p\|_\infty\epsilon_m.                                      \tag{1.17}
\]

Let \(Q=\prod_i|\operatorname{supp}\pi_i|\) and

\[
 \omega_Q(\epsilon)=h_2(\epsilon)+\epsilon\log(Q-1).
\]

For \(\epsilon_m\leq1-1/Q\), every all-role conditional cut obeys

\[
 I_{\nu_m}(X_A;X_B\mid X_C)
 \geq d-4\omega_Q(\epsilon_m).                                        \tag{1.18}
\]

#### Proof

For every atom,

\[
 |L_m-L|\leq {2\epsilon_m\over\pi_*}.
\]

Orthogonal projection is an \(L^2\)-contraction, giving (1.15).
Equations (1.16)--(1.17) are the total-variation bound for bounded test
functions.  Conditional mutual information is an alternating sum of four
entropies; the finite-alphabet entropy continuity bound applied to each
marginal gives (1.18).  \(\square\)

There is no rate assertion: \(\epsilon_m\to0\) by ordinary lower-order
mixing and finite-simplex convergence.

### Corollary 1.4 (all literal translates)

For

\[
 K_{m,t}=K(\phi_0(Z_t),\phi_1(Z_{t+n_1(m)}),\ldots,
                    \phi_{r-1}(Z_{t+n_{r-1}(m)})),
\]

stationarity and (1.16) give, simultaneously for every \(t\in\mathbb Z\),

\[
 |E K_{m,t}-\kappa|\leq2B\epsilon_m.                                  \tag{1.19}
\]

Likewise the translated anchor response \(p_{m,t}\) satisfies the
translated version of (1.17).  The error does not accumulate over
translates because (1.19) is an expectation identity, not a union bound.

---

## 2. Fixed-source reconstruction at infinity

The translated constraints now remain in the original stationary source.
No Markov or Gibbs completion is introduced.

Put

\[
 {\cal F}_N^+=\sigma(Z_j:j\geq N),\qquad
 {\cal T}_+=\bigcap_{N\geq1}{\cal F}_N^+.                              \tag{2.1}
\]

The earliest remote time \(n_1(m)\) tends to infinity.

### Theorem 2.1 (quantitative tail reconstruction)

For the earliest role symbol,

\[
 I(Z_0;{\cal T}_+)\geq d.                                              \tag{2.2}
\]

More precisely, for every \(N\),

\[
 I(Z_0;{\cal F}_N^+)\geq d.                                           \tag{2.3}
\]

If \(P_N=P(Z_0\in\cdot\mid{\cal F}_N^+)\) and
\(p_*=\min_{a:\pi_0(a)>0}\pi_0(a)\), then

\[
 E\|P_N-\pi_0\|_{\rm TV}^2\geq {p_*d\over4},\qquad
 E\|P_N-\pi_0\|_{\rm TV}\geq {p_*d\over4}.                             \tag{2.4}
\]

The same bounds hold with \({\cal F}_N^+\) replaced by the bilateral
exterior algebra \(\sigma(Z_j:|j|\geq N)\).

#### Proof

Fix \(N\).  For all large \(m\), the remote tuple
\[
 B_m=(Z_{n_1(m)},\ldots,Z_{n_{r-1}(m)})
\]
is measurable in \({\cal F}_N^+\).  By data processing and (1.18),

\[
 I(Z_0;{\cal F}_N^+)\geq I(Z_0;B_m)
 \geq d-4\omega_Q(\epsilon_m).
\]

Let \(m\to\infty\) to obtain (2.3).  Reverse-martingale convergence of
the finite posterior vectors gives

\[
 I(Z_0;{\cal F}_N^+)\downarrow I(Z_0;{\cal T}_+),
\]

which proves (2.2).

Pointwise in the boundary,

\[
 D(P_N\Vert\pi_0)\leq\chi^2(P_N,\pi_0)
 \leq {4\over p_*}\|P_N-\pi_0\|_{\rm TV}^2.
\]

Average this inequality and use (2.3).  Since \(0\leq{\rm TV}\leq1\),
the second inequality in (2.4) follows from the first.  The future algebra
is contained in every sufficiently remote bilateral exterior algebra, so
the last assertion follows by data processing.  \(\square\)

Formula (2.4) is the disagreement-percolation conclusion available from
the hypotheses: disagreement reaches the origin from every remote
boundary with fixed strength.  It does not say that the boundary influence
travels along independent edges or along a finite-state phase label.

### Theorem 2.2 (one stationary tail reader and one fixed kernel)

Let \(f_0\) be as in (1.12), and put

\[
 q_N=E(f_0(Z_0)\mid{\cal F}_N^+),\qquad
 q=E(f_0(Z_0)\mid{\cal T}_+).                                         \tag{2.5}
\]

Then

\[
 \|q\|_2\geq\|p\|_2\geq {|\rho|\over\|\prod_{i>0}f_i\|_2},             \tag{2.6}
\]

and

\[
 E\!\left[q\,
 p(Z_{n_1(m)},\ldots,Z_{n_{r-1}(m)})\right]
 \longrightarrow\|p\|_2^2.                                           \tag{2.7}
\]

After translating by \(t\), the same statement holds for
\(q_t=q\circ T^t\) and the literal translate \(F_m+t\).

#### Proof

Let \({\cal G}_m=\sigma(B_m)\) and
\(p_m=E(f_0(Z_0)\mid{\cal G}_m)\).  Finite-simplex convergence gives

\[
 \|p_m-p(B_m)\|_2\to0.                                                 \tag{2.8}
\]

Since \({\cal G}_m\subset{\cal F}_{n_1(m)}^+\),

\[
 p_m=E(q_{n_1(m)}\mid{\cal G}_m).
\]

Reverse-martingale convergence \(q_N\to q\) in \(L^2\) yields

\[
 \|p_m-E(q\mid{\cal G}_m)\|_2
 \leq\|q_{n_1(m)}-q\|_2\to0.                                         \tag{2.9}
\]

Conditional expectation is contractive, so (2.6) follows from
(1.14).  Pair (2.9) with \(p(B_m)\), use (2.8), and obtain (2.7).
Stationarity gives the translated assertion with the same error.
\(\square\)

This is the main gain peculiar to one fixed source.  A changing family of
finite Markov completions has no common \(q\) and no common tail algebra in
which (2.7) lives.

### Theorem 2.3 (diffuse phase classification)

The tail algebra \({\cal T}_+\) is \(T\)-invariant.  Its factor action is
mixing.  If \(q\) is centered and nonzero as in Theorem 2.2, then

\[
 \langle q,q\circ T^n\rangle\to0,                                    \tag{2.10}
\]

and

\[
 \|q\circ T^n-q\circ T^m\|_2^2
 \longrightarrow2\|q\|_2^2\quad\text{as }|n-m|\to\infty.              \tag{2.11}
\]

Consequently:

* \({\cal T}_+\) is not a nontrivial finite or countable atomic factor;
* the orbit of \(q\) is not norm precompact;
* \(q\) is not shift invariant and lies in no nonzero finite-dimensional
  invariant subspace; and
* any boundary-law representation of \(q\) whose shift orbit is norm
  precompact would contradict twofold mixing.

#### Proof

Shifting the algebras in (2.1) changes \(N\) by one, so their intersection
is invariant.  A factor of a mixing action is mixing, proving (2.10).
Equation (2.11) follows by expanding the squared norm.

An invertible probability transformation cannot act mixingly on a
nontrivial countable atomic space: it permutes equal-mass atoms, whose
orbit is either finite and periodic or has impossible infinite total
mass.  Norm precompactness of the orbit of \(q\) would give a strongly
convergent subsequence.  Its weak limit is zero by (2.10), while every
orbit element has norm \(\|q\|_2>0\), a contradiction.  The remaining
claims follow.  \(\square\)

Thus reconstruction does not yield a static hidden phase.  Under the
standing mixing hypothesis it yields a moving, mixing, continuous-spectrum
phase.

---

## 3. Entropy flow among superlacunary petals

The row shapes can be thinned so that their nonanchor vertices occur in
successive disjoint intervals whose mutual distances tend to infinity.
Indeed, after (1.3), the smallest nonanchor time tends to infinity; choose
the next row after the largest coordinate used so far.  This remains valid
for a prescribed superlacunary thinning.

Write \(B_j\) for the remote \((r-1)\)-tuple of the \(j\)-th selected row,
all sharing \(Z_0\).

### Lemma 3.1 (exact fixed-source petal ledger)

For arbitrary finite variables \(A,B_1,\ldots,B_J\),

\[
 \operatorname{TC}(B_1,\ldots,B_J)
 -\operatorname{TC}(B_1,\ldots,B_J\mid A)
 =\sum_{j=1}^J I(A;B_j)-I(A;B_1,\ldots,B_J).                         \tag{3.1}
\]

Therefore

\[
 \operatorname{TC}(B_1,\ldots,B_J)
 \geq\sum_{j=1}^J I(A;B_j)-H(A).                                     \tag{3.2}
\]

For the selected bad bouquets and every \(\eta>0\), after discarding
finitely many rows,

\[
 \operatorname{TC}(B_1,\ldots,B_J)
 \geq J(d-\eta)-H(Z_0).                                               \tag{3.3}
\]

#### Proof

Expand both total correlations in (3.1) into entropies.  Conditional total
correlation is nonnegative and
\(I(A;B_1,\ldots,B_J)\leq H(A)\), proving (3.2).  Equation (1.18) gives
\(I(Z_0;B_j)\geq d-\eta\) for all sufficiently late selected rows.
\(\square\)

This is linear information flow in one source, not a finite-code counting
analogy.  It says that infinitely many remote constraint readers cannot
be independent innovations.  The redundancy can nevertheless be stored
as a common top-order secret.

### Lemma 3.2 (Hilbert reconstruction budget)

Let \({\cal G}_j=\sigma(B_j)\),
\({\cal H}_j=\bigvee_{\ell\leq j}{\cal G}_\ell\), and

\[
 M_j=E(q\mid{\cal H}_j),\qquad g_j=E(q\mid{\cal G}_j).
\]

Then

\[
 \sum_{j=1}^J\|M_j-M_{j-1}\|_2^2
 =\|M_J\|_2^2-\|E q\|_2^2\leq\|q\|_2^2,                              \tag{3.4}
\]

and

\[
 \|g_j-E(M_{j-1}\mid{\cal G}_j)\|_2
 \leq\|M_j-M_{j-1}\|_2.                                               \tag{3.5}
\]

Consequently at most \(\|q\|_2^2/\alpha^2\) bouquets can contribute a new
prediction innovation larger than \(\alpha\).

#### Proof

The martingale differences are orthogonal, giving (3.4).  Since
\({\cal G}_j\subset{\cal H}_j\),

\[
 g_j-E(M_{j-1}\mid{\cal G}_j)
 =E(M_j-M_{j-1}\mid{\cal G}_j),
\]

and conditional expectation is contractive.  \(\square\)

Neither (3.3) nor (3.5) identifies one earlier bouquet, one vertex, or a
bounded circuit which carries the redundancy.  Pure secret sharing
saturates both statements.  Superlacunarity removes accidental geometric
overlap but does not remove informational reuse through \(q\).

---

## 4. Translate hardening and tensor hardening

There are two legal ways to turn the soft score into a nearly deterministic
test.  Both preserve full arity.

### 4.1 Hardening by all translates of one physical row

Let \({\cal X}\) be the path space of the fixed name and let \(S\) be its
shift.  For fixed \(m\), define the graph-row measure on \(r\) paths by

\[
 \Delta_m=(S^{n_0(m)},\ldots,S^{n_{r-1}(m)})_*\mu,                    \tag{4.1}
\]

and let

\[
 \Pi=\mu^{\otimes r}.                                                   \tag{4.2}
\]

Both are ergodic for the diagonal path shift: \(\Delta_m\) is isomorphic
to the original mixing source, and \(\Pi\) is a finite product of mixing
systems.  On the role paths put

\[
 H(x_0,\ldots,x_{r-1})
 =K(\phi_0(x_0(0)),\ldots,\phi_{r-1}(x_{r-1}(0))).                    \tag{4.3}
\]

Then

\[
 a_m:=E_{\Delta_m}H,\qquad |a_m-\kappa|\leq2B\epsilon_m,\qquad
 E_\Pi H=0.                                                            \tag{4.4}
\]

Let

\[
 A_{m,N}={1\over N}\sum_{t=0}^{N-1}H\circ S_{\rm diag}^t,              \tag{4.5}
\]

and define the exact mean-ergodic errors

\[
 e^\Delta_{m,N}=\|A_{m,N}-a_m\|_{L^2(\Delta_m)},\qquad
 e^\Pi_{m,N}=\|A_{m,N}\|_{L^2(\Pi)}.                                  \tag{4.6}
\]

### Proposition 4.1 (one-source translate classifier)

For every sufficiently large fixed \(m\), \(e^\Delta_{m,N}\to0\) and
\(e^\Pi_{m,N}\to0\) as \(N\to\infty\).  If
\(2B\epsilon_m\leq\kappa/2\), the test

\[
 {\cal A}_{m,N}=\{A_{m,N}>\kappa/4\}
\]

satisfies

\[
 \Delta_m({\cal A}_{m,N}^c)
 \leq {16(e^\Delta_{m,N})^2\over\kappa^2},\qquad
 \Pi({\cal A}_{m,N})
 \leq {16(e^\Pi_{m,N})^2\over\kappa^2}.                              \tag{4.7}
\]

#### Proof

The mean ergodic theorem gives the two \(L^2\) convergences because both
measures are ergodic.  Under \(\Delta_m\), \(a_m\geq\kappa/2\), so failure
of the test implies
\(|A_{m,N}-a_m|\geq\kappa/4\).  Under \(\Pi\), success implies
\(|A_{m,N}|\geq\kappa/4\).  Chebyshev gives (4.7).  \(\square\)

This uses all literal translates \(F_m+t\) and one source.  It proves a
finite full-row block likelihood gap approaching one.  Its legal limit
order is

\[
 m\ \text{fixed},\quad N\to\infty.                                    \tag{4.8}
\]

To use the original separated-row limit one would need \(m\to\infty\)
while the block length \(N=N(m)\) moves.  The block then contains role
windows of length \(N(m)\), and lower-order mixing supplies no statement
about those moving windows.  Equation (4.7), rather than the phrase
"lack of uniformity," records the exact uncontrolled quantities.

There is a second legal order.  Fix \(N\), let \(m\to\infty\), and obtain
the length-\(N\) block of the invariant cluster joining.  Only after that
may \(N\to\infty\).  The resulting invariant cluster need not be ergodic,
and on the original source it may have a product absolutely continuous
component.  Countable Cartesian singularization removes that component
but still does not delete a role.

### 4.2 Independent-copy hardening

Take \(k\) iid copies of the one-edge laws \(\nu\) and \(\pi\).  Write
\(K_j\) for the score in copy \(j\) and

\[
 \overline K_k={1\over k}\sum_{j=1}^k K_j.                             \tag{4.9}
\]

### Proposition 4.2 (fully quantified tensor test)

The test \(\{\overline K_k>\kappa/2\}\) has both type-I and type-II errors
at most

\[
 \exp\!\left(-{k\kappa^2\over8B^2}\right).                            \tag{4.10}
\]

For the approximating law \(\nu_m^{\otimes k}\), the joined-law error is
at most

\[
 \exp\!\left(-{k\kappa^2\over8B^2}\right)+k\epsilon_m.                 \tag{4.11}
\]

The likelihood

\[
 L^{(k)}=\prod_{j=1}^k(1+K_j)                                         \tag{4.12}
\]

still satisfies

\[
 E_{\pi^{\otimes k}}(L^{(k)}\mid\text{any proper role set})=1.         \tag{4.13}
\]

#### Proof

Under \(\nu^{\otimes k}\), the bounded iid scores have mean \(\kappa\);
under \(\pi^{\otimes k}\), they have mean zero.  Hoeffding's inequality
for variables in an interval of length \(2B\) gives (4.10).
The tensor-product total-variation inequality

\[
 \|\nu_m^{\otimes k}-\nu^{\otimes k}\|_{\rm TV}
 \leq k\|\nu_m-\nu\|_{\rm TV}
\]

gives (4.11).  Proper role marginals tensorize, proving (4.13).
\(\square\)

The legal quantifier order in (4.11) is

\[
 k\ \text{fixed},\quad m\to\infty;\qquad
 \text{then, if desired, }k\to\infty.                                \tag{4.14}
\]

One may realize every \(k\) inside the single countable Cartesian
extension \((X^{\mathbb N},\mu^{\mathbb N},T^{\mathbb N})\), which remains
mixing through order \(r-1\).  This is one fixed extended source, not a
changing Gibbs completion.  However, the test and its block alphabet use
the first \(k\) copies and therefore move with \(k\).  More importantly,
(4.13) says that hardening has preserved pure full arity exactly.

### Proposition 4.3 (hardening does not imply role extraction)

There is no dimension-free function which turns the errors in (4.10) into
a nonzero proper-role correlation.

* For noisy parity,

  \[
  L(x_0,\ldots,x_{r-1})=1+\theta\prod_i x_i,
  \]

  every proper role collection remains product at every tensor depth, and
  the best normalized full-role rectangle correlation is
  \(|\theta|\), independent of \(k\), even though (4.10) tends to zero.

* For hard multiplication on a finite \(D\)-quasirandom group,
  \(X_{r-1}=X_0\cdots X_{r-2}\), the joint test is perfect and all proper
  marginals are product, while every centered normalized rolewise
  correlation is at most \(D^{-1/2}\), uniformly in tensor depth.

These are finite-law statements.  Their iid process joinings are mixing,
but they are not separated graph rows of one marginal process.  They rule
out a static likelihood-to-role theorem, not the off-diagonal conjecture.

---

## 5. Canonical conditional systems and DLR phases

Put

\[
 {\cal E}_N=\sigma(Z_j:|j|>N),\qquad
 {\cal T}_{\rm ext}=\bigcap_N{\cal E}_N.                              \tag{5.1}
\]

Every event in \({\cal T}_+\) belongs to every \({\cal E}_N\), by choosing
a future cutoff beyond \(N\).  Hence

\[
 {\cal T}_+\subset{\cal T}_{\rm ext}.                                 \tag{5.2}
\]

### Theorem 5.1 (DLR nonextremality forced by the bad row)

Let \(\gamma=(\gamma_\Lambda)\) be any proper consistent specification on
the finite path space for which the orbit law \(\mu_Z\) is compatible.
Then \(\mu_Z\) is not extreme in the convex set of \(\gamma\)-states, and
\(\gamma\) is not unique.

More explicitly, there is a tail event \(C\in{\cal T}_{\rm ext}\) with
\(0<\mu_Z(C)<1\), and both

\[
 \mu_Z(\,\cdot\mid C),\qquad \mu_Z(\,\cdot\mid C^c)                    \tag{5.3}
\]

are distinct compatible states.

#### Proof

The nonzero conditional expectation in Theorem 2.2 is
\({\cal T}_{\rm ext}\)-measurable by (5.2).  A level set gives the
nontrivial event \(C\).  Tail events lie outside every finite volume.
The DLR equations therefore remain true after conditioning on \(C\) or
\(C^c\).  This is also the standard equivalence between DLR extremality
and triviality of the outside-finite-sets tail.  \(\square\)

The theorem applies to any globally defined version of the canonical
conditional kernels of \(\mu_Z\).  It does not assert that those kernels
are quasilocal, nonnull, summable, or representable by a conventional
potential.

### Theorem 5.2 (the phase label must move mixingly)

Assume in addition that \(\gamma\) is shift covariant and that its usual
tail extremal decomposition is available.  Let \(Y\) be the resulting
phase space and \(\eta\) the phase law of \(\mu_Z\).  Then the shift acts
on \(Y\), the disintegration is equivariant,

\[
 S_*\mu_y=\mu_{Sy}\quad\text{for }\eta\text{-a.e. }y,                  \tag{5.4}
\]

and \((Y,\eta,S)\) contains the nontrivial mixing tail factor from
Theorem 2.3.  In particular:

1. \(\eta\) is not supported on a finite or countable catalogue of
   phases;
2. the phase label cannot be shift invariant; and
3. if every extremal \(\gamma\)-state in the decomposition were itself
   shift invariant and the decomposition were unique, then \(\mu_Z\)
   could not be mixing.

#### Proof

Shift covariance transports conditional tail components, giving (5.4).
The tail factor of a mixing system is mixing and nonatomic by
Theorem 2.3.  A countably supported equivariant factor is impossible.
If all component labels were fixed by the shift, every nontrivial phase
event would be invariant, contradicting ergodicity, hence mixing.
\(\square\)

This rules out the usual picture of a stationary convex mixture of finitely
many plus/minus phases.  It leaves a diffuse family of nonstationary
conditional phases which the shift moves mixingly.  That phenomenon
occurs in finite generators of mixing zero-entropy systems: their remote
future and exterior tails can equal the whole factor, even though the
shift is mixing.

### 5.1 What disagreement percolation really says here

Suppose a proposed coupling construction for the specification couples
the conditional spin at zero under a remote boundary to an independent
\(\pi_0\)-spin, with expected disagreement probability \(\delta_N\).
The coupling inequality and (2.4) give

\[
 \delta_N\geq E\|P_N-\pi_0\|_{\rm TV}
 \geq {p_*d\over4}.                                                     \tag{5.5}
\]

Thus no disagreement process whose connection probability from distance
\(N\) tends to zero can dominate these canonical posteriors.  Conversely,
failure of a proposed subcritical domination is not itself a percolation
or nonuniqueness theorem.  Dobrushin and disagreement-percolation
criteria are sufficient criteria, not converses.

### 5.2 One-sided \(g\)-kernels

The same conclusion applies to a one-sided \(g\)-specification.  Any
nonnull coupling criterion whose continuity/influence coefficients
\((b_j)\) obey a contraction such as

\[
 \sum_{j\geq1}b_j<1                                                     \tag{5.6}
\]

forces uniqueness and a trivial remote past tail, and is incompatible
with the reconstructed tail after reversing time.  Uniform nonnullness
alone is insufficient: discontinuous tail-majority kernels can admit two
Bernoulli \(g\)-measures, each individually mixing.

---

## 6. Formal long-range interactions and the compatibility wall

The exact edge likelihood \(1+K\) is a marginal density.  A Gibbs
interaction is a family of conditional energy increments.  These are not
the same datum.

### 6.1 A legal summable potential and its influence bound

For each typed shape \(F_m\), let \(H_m\) be any finite interaction with

\[
 \|H_m\|_\infty\leq B_m,
\]

and define the translation-invariant formal potential

\[
 \Phi_{m,t}(z)=\beta_m H_m(z_{t+F_m}).                                \tag{6.1}
\]

Assume

\[
 \sum_m|\beta_m|B_m<\infty.                                           \tag{6.2}
\]

Then the energy incident to one site converges uniformly because exactly
\(r\) translates of each \(F_m\) contain that site.

### Proposition 6.1 (explicit Dobrushin ledger)

Let \(c_{ij}\) be the single-site Dobrushin influence coefficients of the
specification generated by (6.1), with any fixed positive one-site
reference law.  Then

\[
 c_{ij}\leq
 \sum_{\substack{m,t\\ i,j\in t+F_m}}|\beta_m|B_m,                    \tag{6.3}
\]

and

\[
 \sup_i\sum_{j\ne i}c_{ij}
 \leq r(r-1)\sum_m|\beta_m|B_m=:C.                                   \tag{6.4}
\]

If \(C<1\), the specification has a unique Gibbs state.  Its comparison
resolvent is dominated by

\[
 I+c+c^2+\cdots,                                                       \tag{6.5}
\]

its influence tail tends to zero, and the state mixes at every fixed
finite order.  It therefore cannot be the bad-row orbit law.

#### Proof

Change only the boundary spin at \(j\).  For one interaction containing
\(i,j\), the oscillation, over candidate values at \(i\), of the change in
log weight is at most \(4|\beta_m|B_m\).  Two normalized finite
probability vectors whose log-weight perturbation has oscillation
\(\Delta\) are at total variation distance at most
\(\tanh(\Delta/4)\).  Using \(\tanh x\leq x\) and summing incident
interactions gives (6.3).

For each \(m\), there are \(r\) translated edges containing \(i\), and
each has \(r-1\) other vertices.  This proves (6.4).  Dobrushin comparison
gives uniqueness and (6.5) when \(C<1\).  Moreover

\[
 \sup_i\sum_{|j-i|\geq R}c_{ij}\to0                                  \tag{6.6}
\]

by dominated convergence in (6.2), even for superlacunary shapes.
The same is true for the resolvent tail.  Sequentially split a fixed
finite tuple across its largest gaps and apply the covariance comparison
to obtain mixing of every fixed order.  \(\square\)

Taking \(H_m=K\) gives \(B_m=B\).  Fixed nondecaying coefficients at
infinitely many scales make the right side of (6.4) diverge, while
summable small coefficients define a unique specification.  Neither fact
says that the original orbit law is compatible with this newly written
specification.

### Lemma 6.2 (marginal conditional versus global conditional)

Let \(\gamma_i(\cdot\mid Z_{i^c})\) be a regular one-site conditional law
of the fixed source.  For every finite \(F\ni i\),

\[
 P(Z_i\in\cdot\mid Z_{F\setminus\{i\}})
 =
 E\!\left[
   \gamma_i(\cdot\mid Z_{i^c})
   \,\middle|\,Z_{F\setminus\{i\}}
 \right].                                                             \tag{6.7}
\]

Thus the edge kernel (1.11) is an average of the global conditional over
all omitted coordinates.  A fixed variation of this average does not
identify a direct influence from any chosen remote vertex.  It can be
carried by a diffuse tail variable or by arbitrarily many influence paths.

#### Proof

This is the tower property for the nested sigma-algebras
\(\sigma(Z_{F\setminus\{i\}})\subset\sigma(Z_{i^c})\).  \(\square\)

Equation (6.7) is the exact provenance obstruction.  Replacing its
right-hand side by a product of the edge likelihoods assumes the
conditional factorization one is trying to prove.

### 6.2 Why finite Gibbs completions do not pass to the source

For a fixed finite catalogue \(F_1,\ldots,F_M\), one can maximize entropy
subject to prescribed edge expectations and obtain a finite-range
exponential-family or Markov completion, under the usual interior
hypotheses.  Increasing \(M\) changes:

* the equilibrium measure;
* all Lagrange multipliers;
* the conditional kernels after the older constraints are exposed; and
* the mixing and reconstruction constants.

Compactness may produce a limiting stationary measure satisfying a
catalogue of moment constraints.  It does not identify that measure with
the original graph source, nor preserve twofold mixing, nor preserve a
DLR specification.  The fixed-source identities are instead (1.19),
(2.7), (3.3), and (6.7).  Any argument based on changing finite
completions must prove a comparison to these identities before it can
address the original problem.

---

## 7. Nonlinear constraint cycles and exact certificates

Linear XOR cancellation is only one instance of a finite logical
certificate.  The following formulation works for arbitrary finite
relations.

For a finite hyperedge \(e\), let \(C_e\) be an event determined by its
typed spins.  A finite family \({\cal C}\) is an endpoint certificate for
a relation \(R\subset A_a\times A_b\) if, pointwise on all spin
configurations,

\[
 \bigcap_{e\in{\cal C}}C_e
 \subset\{(Z_a,Z_b)\in R\}.                                           \tag{7.1}
\]

### Theorem 7.1 (soft certificate descent)

Suppose certificates \({\cal C}_m\) have at most \(K_0\) edges, their
endpoint separation tends to infinity, and

\[
 P(C_e^c)\leq\epsilon_m\quad(e\in{\cal C}_m).                          \tag{7.2}
\]

After a subsequence, let the finite endpoint relation be one fixed \(R\).
Then

\[
 P((Z_{a_m},Z_{b_m})\in R)\geq1-K_0\epsilon_m.                         \tag{7.3}
\]

If

\[
 \liminf_m
 \left[1-K_0\epsilon_m-(\pi_a\otimes\pi_b)(R)\right]>0,                \tag{7.4}
\]

twofold mixing fails.  Equivalently, a fixed pair of bounded endpoint
readers has a nonzero ordinary escaping correlation.

#### Proof

The union bound and (7.1) give (7.3).  There are finitely many relations
on fixed finite endpoint alphabets, so one is fixed after a subsequence.
Twofold mixing says the left side of (7.3) converges to the product
probability.  Condition (7.4) contradicts this.  Expanding the indicator
of \(R\) as a finite sum of endpoint rectangles extracts fixed bounded
readers.  \(\square\)

The theorem also applies in a fixed \(k\)-copy Cartesian extension:
choose \(k\) first, fix the finite vector alphabet and relation, and then
let \(m\to\infty\).  It does not allow \(k=k(m)\) inside mixing.

### 7.1 Exact quasigroup recurrence

Let

\[
 F=\{0=s_0<s_1<\cdots<s_{r-1}=D\}.
\]

Suppose a hard relation \(R\subset A^r\) uniquely determines its last
coordinate from the first \(r-1\):

\[
 x_D=Q(x_{s_0},\ldots,x_{s_{r-2}}).                                  \tag{7.5}
\]

If necessary assume the analogous backward solvability to call \(R\) a
full quasigroup relation.

### Proposition 7.2 (hard and soft nonlinear recurrence)

If

\[
 P((Z_{t+s})_{s\in F}\in R)=1\quad\text{for every }t,                  \tag{7.6}
\]

then the full future is determined by \(Z_{[0,D)}\).  With backward
solvability, the whole bi-infinite path is determined by that \(D\)-block.
There are at most \(|A|^D\) paths, and a mixing invariant law is supported
on one fixed path.

More generally, if

\[
 \epsilon=P\{Z_D\ne Q(Z_{s_0},\ldots,Z_{s_{r-2}})\},
\]

then the entropy rate satisfies

\[
 h(Z)\leq h_2(\epsilon)+\epsilon\log(|A|-1).                          \tag{7.7}
\]

The sharper conditional version is

\[
 h(Z)\leq
 H(Z_D\mid Z_{s_0},\ldots,Z_{s_{r-2}}).                              \tag{7.8}
\]

#### Proof

Iterate (7.5) forward, and backward when permitted.  The shift acts as a
permutation of a finite path set.  A nontrivial finite permutation system
is not mixing.

For (7.8), all conditioning sites on the right precede \(D\), so

\[
 h(Z)=H(Z_D\mid Z_j:j<D)
 \leq H(Z_D\mid Z_{s_0},\ldots,Z_{s_{r-2}}).
\]

Fano's inequality gives (7.7).  \(\square\)

The zero-error endpoint is rigid.  A fixed positive error only bounds
entropy and is compatible with all-orders mixing.  Since the Pinsker
reduction already puts the target in zero entropy, (7.7) alone cannot
lower the order.

---

## 8. Why soft and hardened cycles need an extra alignment law

The score bias \(E K_{m,t}\geq\kappa/2\) is not a high-probability
constraint.  Even if it is converted into one, generic likelihood
acceptance sets have no logical composition rule such as (7.1).

### Lemma 8.1 (two-edge soft-cycle cancellation)

For \(0\leq\theta\leq1/2\), there are signs \(E_1,E_2\) with

\[
 EE_1=EE_2=\theta,\qquad E(E_1E_2)=0.                                \tag{8.1}
\]

One explicit law is

\[
\begin{array}{c|cccc}
(E_1,E_2)&(+,+)&(+,-)&(-,+)&(-,-)\\ \hline
P&(1+2\theta)/4&1/4&1/4&(1-2\theta)/4 .
\end{array}                                                            \tag{8.2}
\]

If a two-edge algebraic certificate makes the endpoint error equal to
\(E_1E_2\), both local constraints have fixed positive bias while the
endpoint has exactly zero signal.

Taking iid Cartesian copies does not repair the cycle:

\[
 E\prod_{\ell=1}^k(E_{1,\ell}E_{2,\ell})=0.                           \tag{8.3}
\]

#### Proof

Direct summation of (8.2) gives (8.1), and independence across the copy
axis gives (8.3).  \(\square\)

For parity constraints the endpoint sign in a Laurent or Hamming cycle is
exactly a product of edge-error signs, so Lemma 8.1 is already a complete
soft obstruction.  For general nonlinear constraints, the joint
certificate error is an arbitrary bounded function of the edge
syndromes, making marginal score biases even less informative.

### 8.1 Likelihood hardening is not constraint hardening

In \(k\) copies, Proposition 4.2 supplies an edge event \(A_e^{(k)}\) with
joined-law probability near one and product-law probability near zero.
For a fixed finite network, the union bound indeed makes all
\(A_e^{(k)}\) occur with high probability.  What is missing is the
pointwise implication

\[
 \bigcap_e A_e^{(k)}
 \subset\{\text{nontrivial endpoint relation}\}.                       \tag{8.4}
\]

Noisy parity shows why majority hardening is not enough.  Two edge checks
may each have a positive majority across copies while their coordinatewise
products have either majority.  Hard quasirandom multiplication shows the
same arity wall without noise: perfect membership in every edge support
need not yield a bounded-complexity endpoint rectangle after variables are
eliminated.

Thus the missing statement is not an error estimate.  It is a bounded
nonlinear **alignment/certificate theorem** for the actual overlapping
translated acceptance sets.  Theorem 7.1 proves that such a theorem would
finish the descent; Lemma 8.1 proves that marginal soft strength cannot be
its only hypothesis.

### 8.2 Conditional reliability would be sufficient

One possible stronger input is a sequential exposure order for the
certificate edges satisfying

\[
 P(C_{e_j}^c\mid C_{e_1},\ldots,C_{e_{j-1}})\leq\epsilon              \tag{8.5}
\]

and a logical endpoint implication.  Then

\[
 P\Big(\bigcap_{j\leq K_0}C_{e_j}\Big)\geq(1-\epsilon)^{K_0},          \tag{8.6}
\]

which can replace \(1-K_0\epsilon\) in Theorem 7.1.  The translated
likelihood laws determine none of the conditionals in (8.5).  Entropy
submodularity only says that many edge statistics become predictable from
earlier edge statistics; it does not say that their preferred constraint
values remain likely after exposure.

---

## 9. Adversarial models

The models below are separated by which target hypothesis they omit.  No
finite or changing-source model is presented as a counterexample to
multiple mixing.

### 9.1 One fixed noisy quasigroup recurrence

Let \(G\) be a finite abelian group of order \(q\), let

\[
 F=\{0=s_0<s_1<\cdots<s_{r-1}=D\},
\]

and let \((\xi_t)\) be iid with a full-support law \(\vartheta\) on \(G\).
Define

\[
 X_{t+D}=\xi_t-\sum_{j=0}^{r-2}X_{t+s_j}.                             \tag{9.1}
\]

The \(D\)-symbol register is a Markov chain.  Its transition appends every
possible group element with positive probability.  The uniform law on
\(G^D\) is stationary: for a fixed successor register, summing transition
probabilities over the missing predecessor symbol sums \(\vartheta\) over
all of \(G\).  The de Bruijn graph is strongly connected and the all-zero
state has a self-loop, so the chain is primitive.  Its two-sided output
process mixes at all finite orders.

At every translate of \(F\), its law is

\[
 \nu(x_0,\ldots,x_{r-1})
 =q^{-(r-1)}\vartheta\!\left(\sum_i x_i\right),                        \tag{9.2}
\]

relative to the uniform product law,

\[
 L(x)=q\,\vartheta\!\left(\sum_i x_i\right),\qquad K=L-1.              \tag{9.3}
\]

Every proper marginal is uniform product: if the output is retained but
one input is omitted, the missing uniform input masks it.  Thus (9.2) is
an arbitrary-noise nonlinear pure interaction.  Its entropy rate is
exactly

\[
 h(X)=H(\vartheta).                                                     \tag{9.4}
\]

At the hard endpoint \(\vartheta=\delta_0\), (9.1) is deterministic and
Proposition 7.2 makes the system finite/nonmixing.  With full-support
noise it is all-orders mixing but realizes only one fixed shape.  Sending
\(D\to\infty\) changes the source.  This is the exact three-way ledger:

\[
\begin{array}{c}
\text{fixed pure interaction at one long shape}\\
+\ \text{one finite-state all-orders-mixing source}
\end{array}
\quad\Longrightarrow\quad
\text{positive innovation entropy in this recurrence}.               \tag{9.5}
\]

Nonabelian and Latin-quasigroup variants replace the sum by a bijective
quasigroup operation; the masking and primitive-register proofs are the
same.

### 9.2 General soft finite laws

Let \(\pi=\bigotimes_i\pi_i\), choose bounded centered functions
\(\psi_i\), and take \(\theta\) small enough that

\[
 \nu_\theta(x)=\pi(x)
 \left[1+\theta\prod_i\psi_i(x_i)\right]\geq0.                          \tag{9.6}
\]

Every proper marginal is product and the entire defect is a top
Hoeffding interaction.  It need not be close to a functional relation.
Every such proper-product law also admits auxiliary oriented Markov/tree
realizations with rapid mixing: freshly sample the missing arms from its
conditional kernels.  Those realizations reproduce local stars, not the
overlapping translates \(F_m+t\) of one orbit path.  They therefore test
any argument based only on the finite conditional table.

### 9.3 Hard quasirandom multiplication

Let \(G\) be a finite group and take independent uniform
\(X_0,\ldots,X_{r-2}\), with

\[
 X_{r-1}=X_0X_1\cdots X_{r-2}.                                       \tag{9.7}
\]

The law is supported on a hard quasigroup relation and every proper
marginal is uniform product.  Its likelihood test is perfect.  If \(G\)
has no nontrivial representation below dimension \(D\), convolution and
Schur orthogonality give

\[
 \left|E\prod_i f_i(X_i)\right|
 \leq D^{-1/2}\prod_i\|f_i\|_2                                      \tag{9.8}
\]

for centered role functions, uniformly after Cartesian tensor powers.
Thus a hard joint law can have arbitrarily weak rolewise rectangles.

Imposed at every translate of one one-dimensional shape, (9.7) becomes a
hard quasigroup recurrence and is nonmixing by Proposition 7.2.  Placed
independently at each time in an \(r\)-process joining, it is Bernoulli
and mixing but has no separated one-source graph provenance.  The two
realizations distinguish local law from translated compatibility exactly.

### 9.4 Mixing zero-entropy names

Take a nontrivial mixing zero-entropy automorphism with a finite generator.
For its name,

\[
 H(Z_0\mid Z_1,Z_2,\ldots)=0,
\]

and shifting this identity shows that every remote future half-line
generates the whole factor.  Consequently

\[
 {\cal T}_+={\cal T}_{\rm ext}={\cal B}.                              \tag{9.9}
\]

Every one-site symbol is reconstructed perfectly from every remote
infinite boundary, while every centered fixed pair correlation still
tends to zero.  Its canonical conditional system has a maximally
nontrivial outside tail and diffuse moving phases.  This is a single
genuine mixing source.  It validates Theorems 2.3 and 5.2 and refutes:

\[
\text{reconstruction}\Rightarrow\text{nonmixing},\qquad
\text{DLR nonextremality}\Rightarrow\text{shift nonergodicity}.        \tag{9.10}
\]

Known examples do not supply the bad higher-order rows.  They stress the
conclusion, not the original hypothesis.

### 9.5 Long-range \(g\)-measures and Gibbs phases

A one-sided kernel can be uniformly nonnull yet choose its bias from the
empirical sign of the entire past.  Both biased Bernoulli laws can then be
compatible \(g\)-measures; each is mixing although the kernel is
nonunique and discontinuous.  Thus nonuniqueness alone says nothing about
the selected state's shift mixing.

In the two-sided setting, absolutely summable one-dimensional pair
interactions can have low-temperature phase coexistence when their
couplings decay like \(n^{-\alpha}\), \(1<\alpha\leq2\).  Quasilocality
and summability therefore do not by themselves imply uniqueness.  The
usual finite plus/minus phase catalogue, however, cannot be the phase
decomposition of the mixing nonextreme state in Theorem 5.2: its phase
label would be invariant.  A target-compatible specification would need
a diffuse dynamically shifted phase space.

At high temperature, Dobrushin or summable-variation contraction gives
tail triviality and all-order mixing.  Such a specification is ruled out
for the bad source by Theorem 5.1 and Proposition 6.1.

### 9.6 Superlacunary catalogues

Any escaping row sequence can be thinned so that

\[
 \min(F_{m+1}\setminus\{0\})
 \quad\text{dominates any prescribed function of }\max F_m.          \tag{9.11}
\]

This helps isolate petals and makes (3.3) exact after smaller finite-law
errors.  It does not bound:

* the size of a cycle involving distinct shapes;
* the endpoint diameter of that cycle;
* the joint law of its error syndromes;
* the translate-hardening length in (4.7); or
* the complexity of a boundary decoder.

Finite LFSR, CRT, tensor-code, or finite-range Gibbs constructions can
realize arbitrarily large finite catalogues of suitable algebraic or
soft pure constraints by increasing the register, period, alphabet block,
or interaction range.  Their measures and kernels change with the catalogue.
A projective limit may become periodic, nonmixing, nonquasilocal, or lose
the fixed defect.  Producing one fixed twofold-mixing finite-alphabet
source with a uniform defect on an infinite escaping catalogue is exactly
the target compatibility problem, not a compactness corollary of the
finite models.

### 9.7 Stress table

| model | one fixed source | mixing | escaping infinite catalogue | pure finite law | tail/phase lesson |
|---|---:|---:|---:|---:|---|
| noisy group/quasigroup recurrence | yes | all orders | no, one shape | exact soft top | local DLR uniqueness is harmless |
| hard quasigroup recurrence | yes | no | one shape suffices | exact hard | bounded endpoint rule forces nonmixing |
| auxiliary oriented completion | yes for its local law | rapid | wrong geometry | arbitrary proper-product | stars do not give translated faces |
| mixing zero-entropy name | yes | yes | no known defect | not required | reconstruction and diffuse phases coexist with mixing |
| finite LFSR/CRT/Gibbs catalogue | changes with catalogue | finite-stage dependent | only finite | exact/soft | no fixed-source passage |
| hypothetical least-order source | yes | twofold and lower orders | yes | limiting pure top | target of this report |

---

## 10. Exact theorem-strength classification

### 10.1 Unconditional consequences

The following use only the least-order bad row, one fixed finite name,
stationarity, and ordinary lower-order mixing.

1. The limiting likelihood has the exact pure-top form (1.5)--(1.8).
2. One fixed interaction and anchor-posterior kernel occur at every
   translate, with the finite-simplex errors (1.15)--(1.19).
3. Every conditional cut contains the same information \(d\).
4. The anchor is reconstructed from the remote future and exterior tails
   with the quantitative posterior-disagreement bound (2.4).
5. One fixed nonzero stationary tail process \(q_t\) is detected at all
   selected translates, (2.7).
6. Mixing forces the tail process and every compatible phase label to be
   nonatomic and orbit-diffuse, (2.10)--(2.11).
7. Remote bouquets have linear total correlation and a finite
   reconstruction-innovation budget, (3.3)--(3.5).
8. Translate averages and independent copies harden the full-role test,
   with errors (4.7) and (4.11).
9. Every compatible DLR specification is nonunique, with the given state
   nonextreme and its phase decomposition dynamically diffuse.

Item 9 is conditional only on the existence of a proper compatible
specification; no regularity or potential representation is inferred.

### 10.2 Exact sufficient conditions for descent

Each of the following would rule out the bad row.

1. **Tail-trivial compatible specification.**  DLR uniqueness,
   subcritical disagreement percolation, Dobrushin contraction, or a
   contracting summable-variation \(g\)-kernel contradicts Theorem 5.1.
2. **Atomic or compact-orbit boundary law.**  Theorem 2.3 converts it
   directly into a failure of twofold mixing.
3. **Bounded nonlinear endpoint certificate.**  Conditions
   (7.1)--(7.4), for the soft constraints or for a fixed tensor depth,
   give a fixed escaping pair defect.
4. **Exact endpoint-solvable constraint.**  Proposition 7.2 makes even
   one translated shape finite-state and nonmixing.
5. **Compact role-deleting compressor.**  A boundary-frame family which
   preserves the top pairing and is norm precompact yields a fixed
   proper-role reader by strong subsequential convergence.

The first, third, and fifth conditions are not consequences of local
pure synergy.  Deriving any one of them from the unrestricted one-source
off-diagonal origin would give the missing least-order descent.

### 10.3 Implications disproved by the audit

The following are not valid general steps.

* Nontrivial future or DLR tail implies a nontrivial invariant event.
* A mixing state is extreme for every compatible specification.
* DLR nonuniqueness implies that the selected state is not shift mixing.
* A finite edge likelihood is a term in the source's global Gibbs
  potential.
* Divergence of a Dobrushin upper bound proves phase coexistence or
  reconstruction.
* Hardening a likelihood test makes it a composable hard relation.
* Positive marginal syndrome biases give a positive cycle-product bias.
* Linear petal redundancy forces pairwise petal dependence.
* Superlacunarity bounds a nonlinear certificate or a mixing threshold.
* Consistency of every finite catalogue produces one fixed mixing source.

Each failure has an equation or model above; none rests only on a verbal
appeal to missing uniformity.

### 10.4 Strongest surviving dichotomy

Let \(q\) be the reconstructed reader.  Exactly one of the following can
happen.

\[
\begin{array}{ll}
\textbf{compact phase:}&
\{q\circ T^n:n\in\mathbb Z\}\text{ has a norm-precompact nonzero part};\\[2mm]
\textbf{diffuse phase:}&
\langle q,q\circ T^n\rangle\to0,\quad
\|q\circ T^n-q\circ T^m\|_2^2\to2\|q\|_2^2.
\end{array}                                                           \tag{10.1}
\]

The compact branch contradicts twofold mixing.  Under the standing
hypothesis the diffuse branch is forced.  In DLR language this is

\[
\boxed{
\begin{array}{c}
\text{either a finite/atomic/static boundary law and nonmixing,}\\
\text{or a nonunique specification with a nonatomic mixing phase flow.}
\end{array}}                                                          \tag{10.2}
\]

The second branch is not hypothetical as a general conditional-system
phenomenon: mixing zero-entropy names realize it.  What remains open is
whether it can also support the fixed top kernel on infinitely many
escaping shapes.

The exact next assertion needed by the constraint-composition route is:

\[
\boxed{
\begin{array}{c}
\text{from the overlapping one-source translated kernels, derive}\\
\text{either a bounded endpoint certificate or a compact role deletion.}
\end{array}}                                                          \tag{10.3}
\]

No finite-law, entropy, DLR, or disagreement-percolation theorem proved
here supplies (10.3).  Conversely, Theorem 7.1 shows that (10.3) is enough.
This makes its strength equal to the least-failed-order step of the
unrestricted Rokhlin implication.

---

## 11. Ordinary-limit and provenance audit

1. **Reader fixation.**  Bounded readers are approximated by one fixed
   finite partition before the row limit.  A product correlation changes
   by at most the sum of the \(L^1\) reader errors times the other
   \(L^\infty\) bounds, uniformly over all times.
2. **Pinsker localization.**  The standard relative-\(K\) multiple-mixing
   identity first moves the same defect to a mixing zero-entropy factor.
   A finite generator or fixed finite reader partition is chosen there.
   No ambient finite-entropy assumption is made.
3. **Signed rows.**  Ordering uses one of finitely many permutations after
   a subsequence; the reader types follow their roles.  Common translation
   is exact.
4. **Finite-law limit.**  First \(m\to\infty\) in the finite simplex.
   All approximation losses are \(\epsilon_m\), (1.15)--(1.18).
5. **Tail limit.**  For fixed \(N\), let \(m\to\infty\) in (2.3); only then
   let \(N\to\infty\) by reverse martingales.
6. **Translate hardening.**  In Proposition 4.1, \(m\) is fixed before
   \(N\to\infty\).  The exact unquantified objects are the displayed
   variances \(e^\Delta_{m,N},e^\Pi_{m,N}\).
7. **Tensor hardening.**  Choose \(k\), then take \(m\) so that
   \(k\epsilon_m\) is small.  A later \(k\to\infty\) changes the test and
   cannot be hidden inside mixing.
8. **Endpoint descent.**  The certificate size, tensor depth, endpoint
   alphabet, and relation are fixed before the endpoint lag escapes.
9. **No Gibbs substitution.**  Edge marginals are related to the actual
   global conditional only through the averaging identity (6.7).
10. **One source.**  Theorems 2.1--3.2 and Proposition 4.1 concern the
    literal stationary source.  Auxiliary recurrences, oriented
    completions, and finite catalogues are explicitly labeled.
11. **Superlacunarity.**  All positive lemmas survive it.  No density,
    comparable-gap, bounded-diameter, or positive-time assumption is used.
12. **No conclusion inflation.**  A nontrivial tail factor is not called
    an invariant event; DLR nonextremality is not called shift
    nonergodicity; full-role hardening is not called role deletion.

The fixed-source statistical-mechanics route therefore ends with a real
classification:

\[
\boxed{
\text{top interaction at all translates}
\Longrightarrow
\text{boundary reconstruction}
\Longrightarrow
\text{diffuse mixing phase flow},
}
\]

while the still theorem-strength arrow is

\[
\boxed{
\text{diffuse phase flow plus translated overlap}
\Longrightarrow
\text{bounded endpoint or compact role-deleting constraint}.
}
\]
