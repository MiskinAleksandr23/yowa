# R673 — Ramsey--de Finetti branch catalogues

Status: **completed no-go**.  This route uses spreading/exchangeability of an
infinite common-root catalogue.  It does not use the active cyclic
certificate calculations.

## 1. Normalized least-order row

Fix `r>=3`, put `d=r-1`, and suppose that all orders at most `d` are
known.  After translating every tuple, passing to a subsequence, and
expanding into centered functions, the only case needing attention is

\[
 n_{0,m}=0,\qquad
 \min_{i<j}|n_{i,m}-n_{j,m}|\longrightarrow\infty,
 \qquad
 \int \prod_{i=0}^{d} U^{n_{i,m}}f_i\,d\mu\longrightarrow\rho\ne0,
 \tag{1.1}
\]

with `int f_i dmu=0` and `|f_i|<=1`.  Every correlation involving at
most `d` separated displayed coordinates tends to zero.

## 2. Sparse common-root extraction and spreading limit

There is a subsequence `m_j` such that, for every `j<k` and
`1<=a,b<=d`,

\[
 |n_{a,m_j}-n_{b,m_k}|\ge \min(j,k).
 \tag{2.1}
\]

Indeed, after `m_1,...,m_{k-1}` have been chosen, all the finitely many
old addresses are bounded, whereas
`min_a |n_{a,m}| -> infinity`; choose the next row beyond that bound by
`k`.  Fixed local offsets may be included by replacing `k` with a
prescribed increasing safety radius.

Let `A` denote the full two-sided name at the common root and let `Y_j`
denote the `d`-role two-sided name at row `m_j`.  Compact Ramsey
extraction on finite-dimensional name laws, followed by a diagonal
argument, gives a probability law

\[
 (A,Y_1,Y_2,\ldots)\sim\nu
 \tag{2.2}
\]

whose `Y`-sequence is spreadable (hence exchangeable), while `A` is a
distinguished coordinate.  Each one-branch marginal is the same graph
cluster limit and still has the moment `rho` in (1.1).

By the conditional de Finetti theorem there is an invariant random
probability measure `Theta` on branch-name space such that, conditionally
on the permutation-invariant sigma-field (which contains `A`), the
`Y_j` are iid with law `Theta`.

## 3. Exact truncated directing-measure identity

For `S subset {1,...,d}` put

\[
 g_S(y)=\prod_{i\in S} y_i(0),\qquad g_\varnothing=1.
\]

For any nonempty `S_1,...,S_q` satisfying
`sum_b |S_b| <= d`, sparse separation and the already known orders give

\[
 \boxed{\quad
 \mathbb E_\nu\prod_{b=1}^q \Theta(g_{S_b})=0.
 \quad}
\tag{3.1}
\]

This is an ordinary-limit identity with fixed readers: conditional iid
turns its left side into
`E prod_b g_{S_b}(Y_b)`, and that prelimit is a correlation of at most
`d` fixed centered observables at pairwise-separated signed times.
In particular,

\[
 \Theta(g_S)=0\quad\hbox{a.s. whenever }2|S|\le d.
 \tag{3.2}
\]

The surviving full defect has the exact representation

\[
 \boxed{\quad
 \rho=\mathbb E_\nu\bigl[f_0(A(0))\,\Theta(g_{\{1,\ldots,d\}})\bigr].
 \quad}
\tag{3.3}
\]

Thus a persistent one-`T` row produces not merely an arbitrary
pairwise-independent joining, but a coherent exchangeable branch
catalogue whose random directing law satisfies every truncated moment
identity (3.1).

## 4. First adversarial stress: latent parity survives all identities

Let `A` be a fair sign.  Conditional on `A`, let the branches `Y_j` be
iid and uniform on

\[
 \{y\in\{-1,1\}^d:\prod_{i=1}^d y_i=A\}.
 \tag{4.1}
\]

Then every collection of at most `d` individual coordinates chosen from
`A,Y_1,Y_2,...` is independent and fair, while

\[
 A\prod_{i=1}^d (Y_j)_i=1\quad\hbox{a.s.}
 \tag{4.2}
\]

Here `Theta(g_S)=0` for every proper nonempty `S`, but
`Theta(g_{[d]})=A`.  Hence (3.1)--(3.3), positivity, exchangeability,
and even all proper directing moments do **not** force `rho=0`.

The first exact gap is therefore an origin constraint stronger than
exchangeability: prove that a directing parity parameter arising from
one fixed scalar orbit at the sparse addresses (2.1) is independent of
the common-root reader, or derive a fixed proper-role witness from it.
That assertion is currently target-strength; it is not supplied by the
truncated de Finetti identities.

## 5. Literal finite Bernoulli test

The checker constructs, for a prescribed finite catalogue of signed
tuples, role-dependent finite Walsh supports in independent Bernoulli
lanes.  At each requested tuple exactly one full-role Walsh relation
survives, while every proper lane relation is absent.  Averaging the
lane readers keeps them bounded and gives a spike of size `K^{-r}` at
each of `K` requested tuples.  This verifies that every finite list of
the displayed full-correlation and proper-lane constraints tested by the
checker can occur in an all-orders-mixing system.  It does not reproduce
the whole anchored exchangeable parity law; the amplitude loss records
the missing infinite persistent compiler.

## 6. Prior-work comparison and the additional scalar-transport ledger

The operation in Sections 2--3 is **not a new order descent**.  After the
WIP checkpoint it was compared with the registry.  R-036 already proves
finite random symmetrization, the hypergeometric-to-iid estimate, and the
same constraints

\[
 \int\theta\,d\eta=\mu^d,
 \qquad \theta_J=\mu^J\ \text{a.s. if }2|J|\le d,
 \tag{6.1}
\]

and gives a noisy-parity/Shamir directing-law stress.  R-108 further
proves a fixed-anchor, process-valued relative-iid extraction with an
equivariant kernel.  Thus (3.1)--(3.3) independently recover, but do not
improve, that frontier.

There is, however, a stricter identity before the weak limit which an
abstract directing law need not possess.  Put

\[
 v_m=(n_{1,m},\ldots,n_{d,m}),\qquad
 R_mx=(T^{n_{1,m}}x,\ldots,T^{n_{d,m}}x)\in X^d
 \tag{6.2}
\]

and, for `a in Z^d`, let

\[
 A_a(y_1,\ldots,y_d)=(T^{a_1}y_1,\ldots,T^{a_d}y_d).
\]

Then, pointwise modulo one common null set for the countable catalogue,

\[
 \boxed{\quad R_\ell=A_{v_\ell-v_m}R_m,\qquad
 A_{v_k-v_\ell}A_{v_\ell-v_m}=A_{v_k-v_m}.\quad}
 \tag{6.3}
\]

The extraction can be made superlacunary simultaneously in every gap
coordinate.  Namely, for every retained `j<k` and every `0<=a<b<=d`,

\[
 \left|
 (n_{a,m_k}-n_{b,m_k})-(n_{a,m_j}-n_{b,m_j})
 \right|\ge j.
 \tag{6.4}
\]

This follows by choosing the absolute value of every new gap coordinate
beyond the maximum of all preceding absolute values plus the requested
safety radius.  Consequently every nonzero label `v_(m_k)-v_(m_j)` in
(6.3), viewed together with a zero anchor coordinate, is itself an
arbitrary-signed pairwise-separated tuple.

Combining (6.3) with the relative-iid Ramsey limit gives the following
fully quantified graph-cocycle identity.  For every fixed `q`, every
bounded anchor cylinder `F`, and bounded branch cylinders
`G_1,...,G_q`, one may choose arrays
`m_1^(ell)<...<m_q^(ell)` with `m_1^(ell)->infinity` for which

\[
 \begin{split}
 &\int F(x)\prod_{b=1}^q
 G_b\!\left(A_{v_{m_b^{(\ell)}}-v_{m_1^{(\ell)}}}
 R_{m_1^{(\ell)}}x\right)d\mu(x)\\
 &\hspace{35mm}\longrightarrow
 \int F(x)\prod_{b=1}^q\eta_x(G_b)d\mu(x).
 \end{split}
 \tag{6.5}
\]

Here the relative-iid kernel `eta_x` is obtained by the simultaneous
hereditary Banach--Saks/Ramsey selection: for a countable cylinder algebra,
first select one subsequence whose every further subsequence has the same
Cesaro `L^2` limits, then choose the displayed deterministic `q`-tuples
from the corresponding U-statistic averages, and finally diagonalize over
the cylinder algebra and `q`.  This is exactly the already audited R-108
selection theorem, not a new compactness assertion in R673.  No time is
ordered in (6.5); all signs are allowed.  It says
that conditional iid refresh from `eta_x` is approximated on a singular
graph carrier by a complete catalogue of coordinatewise powers whose
labels are exact differences of one scalar-address potential and obey
zero holonomy (6.3).  This identity is also within the R-108
one-generator-internal-power frontier; recording it prevents the
directing kernel from being mistaken for an arbitrary stationary secret.

## 7. The latent-parity stress fails the scalar transport test

Upgrade (4.1) to a process kernel.  Let `(A_t)_(t in Z)` be iid fair.
Given the full anchor process `A`, independently for every branch `j` and
time `t`, choose `d-1` fair signs and set the last role so that

\[
 \prod_{i=1}^dY_{j,i}(t)=A_t.
 \tag{7.1}
\]

This is a Bernoulli diagonal-time system, the branches are conditionally
iid, and its kernel is exactly equivariant:

\[
 \eta_{SA}=S_*\eta_A.
 \tag{7.2}
\]

It therefore passes stationarity, diagonal mixing, fixed-anchor
exchangeability, all proper-role laws, and process covariance.  But it
does **not** pass the scalar coordinatewise transport in (6.3).  For
`a=(a_1,...,a_d)` one has exactly

\[
 \int\prod_{i=1}^d y_i(a_i)\,d\eta_A(y)
 =
 \begin{cases}
 A_t,&a_1=\cdots=a_d=t,\\
 0,&\text{otherwise}.
 \end{cases}
 \tag{7.3}

Indeed, group the roles by their time `a_i`.  Unless all roles lie in one
group, every group is a proper role subset of one independent parity
cell and has conditional mean zero.  Thus every separated label from
(6.4) sends the top conditional moment to zero instead of producing a
second `eta_A` sample.  The most obvious latent-parity countermodel
therefore does not itself satisfy the fixed-kernel coordinatewise
transport identity (7.4).

This rejection is not yet a proof.  In (6.5) the maps `A_a` act on the
moving singular measures `(R_m)_*mu`; weak convergence of those measures
to `mu^d` or to `eta_x` is not uniform for the moving maps.  Replacing the
left side of (6.5) by

\[
 \int F(x)\prod_b (A_{a_b})_*\eta_x(G_b)d\mu(x)
 \tag{7.4}
\]

is unjustified.  Establishing precisely that moving-base transfer for the
top cylinder would give the missing order-`r` limit, so it is
theorem-strength.  The finite Walsh catalogue in Section 5 supplies a
literal Bernoulli audit: every finite list of the identities can coexist
with nonzero requested spikes, while the bounded-reader spike is
`K^{-r}` for `K` lanes.  It does not realize a fixed positive defect for
an infinite catalogue.

## 8. Exact current frontier and novelty ledger

* **Proved here:** the signed superlacunary gap-difference extraction
  (6.4); the pointwise scalar-potential/zero-holonomy identities (6.3);
  the exact parity transport computation (7.3); and an explicit finite
  signed Bernoulli Walsh compiler checked by exhaustive expansion.  The
  fixed-cylinder relative-iid formula (6.5) is imported from R108 and
  rewritten using (6.3), not proved by the short extraction in Section 2.
* **Already present in the registry:** the de Finetti directing kernel,
  low-degree a.s. product marginals, equivariance, conditional-iid
  replicas, and the general internal-power origin gap (R-036/R-108).
  These are not counted as new progress.
* **Sharper falsification contributed by this branch:** the canonical
  time-iid latent-parity kernel passes every abstract/process-level
  directing-law condition but fails every nonconstant coordinatewise
  power label by the exact formula (7.3).  Hence it cannot serve as a
  stationary fixed-kernel model of the transported replica identity; it
  is not thereby excluded as an off-diagonal weak limit.
* **Unresolved step:** transfer (6.5) from its moving singular graph base
  to the fixed directing kernel, or obtain from zero holonomy a fixed
  proper-role reader.  The unrestricted version is equivalent in strength
  to the desired order descent.  No compactness, conditioning, or
  exchangeability theorem proved above supplies it.
