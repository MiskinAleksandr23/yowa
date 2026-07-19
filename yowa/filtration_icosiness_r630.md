# R-630 — Filtration I-cosiness and the remote-copy wall

**Status.**  The filtration audit, independent line-by-line audit, and
finite coupling ledger are complete; R-630 is completed/registered after
the R-629 ordering gate.  No unrestricted order descent is claimed.

## 0. Verdict

Assume that an invertible probability automorphism first fails ordinary
mixing at a finite order \(r\geq3\).  Keep one fixed finite name, one ordinary
bad subsequence, the fixed role readers, and the literal one-orbit graph
origin.  The least-order defect has a precise filtration formulation, but it
points in the opposite direction from standardness.

After ordering an arbitrary signed row on a subsequence and translating its
least time to zero, the finite row laws have an exact full-top Hoeffding
kernel \(K\).  If \(p\) is the corresponding fixed response of the remote
\(r-1\) roles, the one-source reconstruction gives a bounded centered
future-tail reader \(q\ne0\) such that

\[
 E\bigl[q\,p(B_m)\bigr]\longrightarrow \|p\|_2^2>0.       \tag{0.1}
\]

Here \(B_m\) is the full remote tuple.  Every proper remote coalition is
asymptotically independent of every fixed function of \(q\).  A finite
simple-function argument therefore produces a binary variable

\[
 R\in\bigcap_{N\geq1}\sigma(Z_j:j\geq N),\qquad
 u=P(R=1)\in(0,1),                                      \tag{0.2}
\]

and an ordinary subsequence on which

\[
 E\bigl[(R-u)p(B_m)\bigr]\longrightarrow\eta\ne0,        \tag{0.3}
\]

while deleting any one of the remote roles makes every fixed correlation
with \(R-u\) tend to zero.  This \(R\) is the **binary top-response secret**.

Reindex the decreasing future filtration by negative time.  For two copies
which are jointly immersed and whose remote sigma-fields at time \(-N\) are
independent, \(R'\) and \(R''\) already belong to those independent
sigma-fields.  Consequently, for every \(N\) and every such coupling,

\[
 P(R'\ne R'')=2u(1-u).                                \tag{0.4}
\]

This is the exact I-cosiness obstruction.  It is not a verbal invocation of
tail triviality: (0.4) identifies the particular least-order secret, gives
the coupling cost, and uses only its measurability at the remote independent
level.  Separately, for couplings of the full-name future filtration, in
which the original real reader \(q\) lies at every remote level,

\[
 E|q'-q''|^2=2\|q\|_2^2.                              \tag{0.5}
\]

Thus the response filtration is not I-cosy and hence is not standard.  A
standardness theorem cannot be extracted from twofold mixing plus graph
provenance: after Pinsker localization the relevant factor is mixing and
zero entropy, and its finite-name future filtration is actually constant.
Mixing zero-entropy rank-one names exhibit this noncosy geometry even in the
absence of any known bad row.

Conversely, a **top-selective I-cosiness assertion** for (0.2) would kill the
defect.  Quantified for every fixed finite name, every fixed arity, and every
arbitrary signed pairwise-separated row, it implies ordinary order-\(r\)
mixing.  For a system already mixing below \(r\), Theorem 4.3 shows that the
resulting graph-response cosiness property is in fact equivalent to
order-\(r\) mixing, not a weaker intermediate theorem.  Neither twofold mixing
nor the literal graph coupling constructs the required admissible
independent-remote coupling.

The standard stress models separate the issues.

* An iid-in-time parity or quasigroup role process is product type and
  I-cosy although every one-time law has a nonzero pure-top interaction.
  Standardness deletes remote memory, not instantaneous synergy.
* Split-word and Tsirelson-brick filtrations can have trivial intersection
  and still fail I-cosiness.  Their persistent coupling bounds use an
  inhomogeneous scale schedule; they do not follow from stationarity or from
  graph origin.
* A hypothetical stationary homogeneous brick bound with one fixed
  \(\alpha<1\) makes the displayed product obstruction decay to zero.  A
  schedule with summable brick errors requires growing scales and is not
  supplied by the mixing source.
* Conditioning both copies on a common tail phase makes the secret agree by
  assumption.  This is relative cosiness over the secret, not unconditional
  I-cosiness, and it gives no order reduction.

The route therefore ends at the following exact wall:

\[
\boxed{
\begin{array}{c}
\text{one-dimensional translated top response}\\
\Downarrow\\
\text{a mixing zero-entropy binary tail secret}\\
\Downarrow\\
\text{positive independent-immersion coupling cost, not cosiness.}
\end{array}}
\tag{0.6}
\]

All limits below are ordinary limits along displayed subsequences.  No
Cesaro average, density-one row, positive-time restriction, or moving reader
is inserted into an invocation of mixing.

---

## 1. Exact input and arbitrary signed rows

This report imports only the localization endpoint of R-624 and the
fixed-source response endpoint of R-627.  All filtration and coupling
arguments are given here.

### 1.1 Least failed order

Let \((X,\mathcal B,\mu,T)\) be invertible and mixing of every order below
\(r\), but not of order \(r\), where \(r\geq3\).  Thus there are fixed real
bounded centered readers \(f_0,\ldots,f_{r-1}\), integer rows
\(a_i(m)\), and \(\rho\ne0\) such that

\[
 \min_{i\ne j}|a_i(m)-a_j(m)|\longrightarrow\infty,
 \qquad
 \int\prod_{i<r}f_i\circ T^{a_i(m)}\,d\mu
 \longrightarrow\rho.                                    \tag{1.1}
\]

This bounded-reader formulation is equivalent to the usual measurable-set
formulation under the lower-order mixing hypothesis.  Indeed, if
\(A_0,\ldots,A_{r-1}\) witness setwise failure, put
\(\alpha_i=\mu(A_i)\), \(g_i=\mathbf1_{A_i}-\alpha_i\), and let \(D_m\) be
the setwise defect.  Multilinearity gives

\[
 D_m=\sum_{\varnothing\ne J\subseteq[r]}
 \left(\prod_{i\notin J}\alpha_i\right)
 \int\prod_{j\in J}g_j\circ T^{a_j(m)}\,d\mu.          \tag{1.1a}
\]

Every proper-\(J\) term tends to zero by lower-order mixing, so the full
centered product retains the defect.  The reverse implication follows from
the same expansion.  Fixed bounded readers may be reduced to simple readers
by the row-uniform telescoping estimate below.

The entries in a row may be negative, positive, or interlaced.  There are
only \(r!\) temporal order types.  Pass to one ordinary subsequence, carry
the reader labels with the corresponding permutation, and subtract the
least entry.  We may therefore write

\[
 0=t_0(m)<t_1(m)<\cdots<t_{r-1}(m),\qquad
 t_{i+1}(m)-t_i(m)\longrightarrow\infty.                \tag{1.2}
\]

This normalization uses neither positivity of the original row nor an
arithmetic property of its gaps.

The R-624 Pinsker identity moves the same fixed graph defect to a mixing
zero-entropy factor: the conditional readers
\(\bar f_i=E(f_i\mid\Pi(T))\) retain the limiting product \(\rho\).  These
readers are bounded but need not be finite-valued.  Before taking any
further row limit, choose bounded centered simple functions \(h_i\) on the
factor so close in \(L^1\) that

\[
 \sum_{i<r}\|\bar f_i-h_i\|_1
   \prod_{j\ne i}\max\{\|\bar f_j\|_\infty,\|h_j\|_\infty\}
 <{ |\rho|\over2}.                                      \tag{1.2a}
\]

Such centered approximants are obtained by quantizing each \(\bar f_i\)
and then subtracting its mean.  For every integer row, telescoping the
product gives

\[
 \left|\int\prod_{i<r}\bar f_i\circ T^{a_i}\,d\mu
       -\int\prod_{i<r}h_i\circ T^{a_i}\,d\mu\right|
 \leq
 \sum_{i<r}\|\bar f_i-h_i\|_1
   \prod_{j\ne i}\max\{\|\bar f_j\|_\infty,\|h_j\|_\infty\}.          \tag{1.2b}
\]

Thus a further ordinary scalar subsequence of the simple-reader products
has a nonzero limit.  The localized factor is nontrivial, mixing, and zero
entropy, so it has a finite generator.  Join that generator with the
finitely many level partitions of the \(h_i\).  This gives one fixed finite
generating name \((Z_j)_{j\in\mathbb Z}\) and fixed maps \(\phi_i\) for
which the retained simple readers are exact one-site functions
\(f_i(\phi_i(Z_0))\).  Relabeling the nonzero limit as \(\rho\), (1.1)
continues to hold for these readers.  No approximation, generator, or
partition changes with \(m\).

### 1.2 The exact top response

Let \(\nu_m\) be the law of

\[
 \bigl(\phi_0(Z_0),\phi_1(Z_{t_1(m)}),\ldots,
                    \phi_{r-1}(Z_{t_{r-1}(m)})\bigr).       \tag{1.3}
\]

After a finite-simplex subsequence, \(\nu_m\to\nu\).  If \(\pi_i\) is
the one-role marginal and \(\pi=\bigotimes_i\pi_i\), least-order
minimality gives

\[
 (\operatorname{pr}_I)_*\nu=\pi_I
 \quad\text{for every proper }I\subsetneq[r],
 \qquad \nu\ne\pi.                                      \tag{1.4}
\]

Put

\[
 L={d\nu\over d\pi},\qquad K=L-1.                       \tag{1.5}
\]

The R-627 finite-law identity says exactly

\[
 E_\pi(K\mid X_I)=0\quad(I\subsetneq[r]),
 \qquad
 K\in\bigotimes_{i<r}L^2_0(\pi_i),\qquad
 \kappa:=\|K\|_2^2>0.                                  \tag{1.6}
\]

For the earliest reader define the fixed response

\[
 p(x_1,\ldots,x_{r-1})
 =E_{\pi_0}\bigl[f_0(X_0)K(X_0,x_1,\ldots,x_{r-1})\bigr]. \tag{1.7}
\]

Then \(p\in\bigotimes_{i=1}^{r-1}L^2_0(\pi_i)\) and

\[
 \|p\|_2\geq { |\rho|\over
     \|\prod_{i>0}f_i\|_2}>0.                            \tag{1.8}
\]

Write

\[
 B_m=\bigl(\phi_1(Z_{t_1(m)}),\ldots,
             \phi_{r-1}(Z_{t_{r-1}(m)})\bigr).            \tag{1.9}
\]

For the decreasing future algebras

\[
 \mathcal F_N^+=\sigma(Z_j:j\geq N),\qquad
 \mathcal T_+=\bigcap_{N\geq1}\mathcal F_N^+,            \tag{1.10}
\]

R-627 constructs the one fixed bounded centered reader

\[
 q=E(f_0(\phi_0(Z_0))\mid\mathcal T_+)                   \tag{1.11}
\]

and proves

\[
 \|q\|_2\geq\|p\|_2>0,
 \qquad E[q\,p(B_m)]\longrightarrow\|p\|_2^2.            \tag{1.12}
\]

This is the only reconstruction input used below.

### 1.3 Proper-role invisibility survives the tail projection

The reader \(q\) is fixed; it does not depend on \(m\).  If
\(I\subsetneq\{1,\ldots,r-1\}\) and \(H\) is any bounded function of the
typed roles in \(I\), then

\[
 E\left[q\,
 H\bigl((\phi_i(Z_{t_i(m)}))_{i\in I}\bigr)\right]
 \longrightarrow E(q)E_{\pi_I}(H)=0.                    \tag{1.13}
\]

Indeed, on finite alphabets \(H\) is a finite linear combination of
products of one-role indicators.  Each summand in (1.13) has at most
\(|I|+1\leq r-1\) fixed readers at pairwise escaping times.  Ordinary
lower-order mixing applies.  This proof allows every fixed bounded
function of \(q\), in place of \(q\), by the same argument.

Thus (1.12) is a full-complement response and (1.13) rules out every
proper-complement response.  This is the precise least-order content that
the filtration must preserve.

---

## 2. Extraction of a binary filtration secret

The real reader \(q\) can be replaced by a finite secret without losing
the top pairing.

### Proposition 2.1 (binary top-response extraction)

There are a Borel set \(A\subset\mathbb R\), a binary variable

\[
 R=\mathbf1_{\{q\in A\}},\qquad u=ER\in(0,1),             \tag{2.1}
\]

an ordinary subsequence of the rows, and \(\eta\ne0\) such that

\[
 E[(R-u)p(B_m)]\longrightarrow\eta.                      \tag{2.2}
\]

For every proper \(I\subsetneq\{1,\ldots,r-1\}\) and every fixed bounded
\(H\),

\[
 E\left[(R-u)
 H\bigl((\phi_i(Z_{t_i(m)}))_{i\in I}\bigr)\right]
 \longrightarrow0.                                      \tag{2.3}
\]

Moreover \(R\in\mathcal T_+\).

#### Proof

Put \(c=\|p\|_2^2>0\) and \(M=\|p\|_\infty\).  Choose a finite simple
function \(s(q)=\sum_{j=1}^Ja_j\mathbf1_{\{q\in A_j\}}\) with

\[
 \|q-s(q)\|_1<{c\over4M}.                               \tag{2.4}
\]

Uniformly in \(m\),

\[
 |E[(q-s(q))p(B_m)]|<c/4.                                \tag{2.5}
\]

By (1.12), for all sufficiently large \(m\),

\[
 E[s(q)p(B_m)]>c/2.                                      \tag{2.5a}
\]

The remote \(r-1\) roles form a proper marginal of the full row, so
\(Ep(B_m)\to E_\pi p=0\).  After increasing the threshold on \(m\), (2.5a)
therefore gives

\[
 \left|E[(s(q)-Es(q))p(B_m)]\right|>c/3.                 \tag{2.5b}
\]

Choose the simple representation with disjoint \(A_j\), and put
\(u_j=P(q\in A_j)\).  Then

\[
 s(q)-Es(q)=\sum_{j=1}^J a_j
       \bigl(\mathbf1_{\{q\in A_j\}}-u_j\bigr).           \tag{2.5c}
\]

If every indicator pairing on the right of (2.5c) tended to zero in
absolute value, the left pairing would tend to zero, contradicting
(2.5b).  More quantitatively, one index has limsup at least
\(c/(3\sum_j|a_j|)\) after zero coefficients are discarded.  Pass to a
further ordinary subsequence on which that bounded indicator pairing
converges with nonzero limit \(\eta\ne0\).

The chosen event is nontrivial: if \(u\in\{0,1\}\), its centered indicator
is zero.  Equation (2.3) is (1.13) applied to \(R-u\).  Finally, a Borel
function of the \(\mathcal T_+\)-measurable reader \(q\) is
\(\mathcal T_+\)-measurable.  \(\square\)

### 2.2 The minimal stationary decreasing filtration

Let

\[
 R_j=R\circ T^j,
 \qquad
 \mathcal S_N=\sigma(R_j:j\geq N),\quad N\geq0.           \tag{2.6}
\]

Then \(\mathcal S_{N+1}\subset\mathcal S_N\) and, with the usual pullback
convention,

\[
 T^{-1}\mathcal S_N=\mathcal S_{N+1}.                    \tag{2.7}
\]

Thus \(\mathcal S=(\mathcal S_N)_{N\geq0}\) is a decreasing stationary
filtration.  It is the smallest stationary factor filtration generated by
the binary top-response secret.

The \(R\)-process is a factor of the zero-entropy localized system, so its
entropy rate is zero.  Since it has a finite alphabet,

\[
 H(R_0\mid R_1,R_2,\ldots)=0.                            \tag{2.8}
\]

Indeed, \(H(R_0\mid R_1,\ldots,R_N)\) equals the reverse block-entropy
increment and decreases to the entropy rate.  Hence \(R_0\) is measurable
from its strict future.  Translating this statement and iterating gives

\[
 \mathcal S_N=\sigma(R_j:j\in\mathbb Z)=:\mathcal S_\infty
 \quad\text{for every }N.                                \tag{2.9}
\]

Equation (2.9) is an entropy calculation for this particular binary factor,
not an appeal to a generic tail-triviality slogan.  For the coupling
argument even (2.9) is stronger than necessary: Proposition 2.1 already
places \(R_0\) in every full-name future algebra \(\mathcal F_N^+\).

The minimal filtration \(\mathcal S\) records only the orbit of the one
indicator \(R=\mathbf1_{\{q\in A\}}\).  It need not recover the real reader
\(q\).  When \(q\) itself is used below, the relevant containing filtration
is instead the full-name future filtration

\[
 \widehat{\mathcal F}_{-N}:=\mathcal F_N^+
   =\sigma(Z_j:j\geq N),\qquad N\geq0,                  \tag{2.9a}
\]

for which \(q\in\widehat{\mathcal F}_{-N}\) at every depth by (1.10)--(1.11).

The factor action on \(\mathcal S_\infty\) is mixing because it is a factor
of \(T\).  It is nontrivial by \(0<u<1\).  Thus its tail algebra is a
nontrivial **mixing factor**, not an invariant event.  The shift moves the
secret variables \(R_j\); it does not fix them pointwise.

### Definition 2.2 (least-order filtration secret)

For a fixed order \(r\), call data

\[
 \bigl(R,p,(t_1(m),\ldots,t_{r-1}(m))\bigr)              \tag{2.10}
\]

a least-order binary filtration secret if:

1. \(R\) is nonconstant, binary, and belongs to every level of a stationary
   decreasing future filtration;
2. the integer row is pairwise separated, with no sign restriction before
   the order-type normalization;
3. \(p\) is one fixed bounded function of all \(r-1\) remote typed symbols;
4. the ordinary full response has a nonzero limit as in (2.2); and
5. for every proper remote role set and every fixed bounded reader on it,
   (2.3) holds.

Proposition 2.1 proves that every least-order bad graph row supplies such
data.  Conditions 4 and 5 distinguish the off-diagonal secret from an
arbitrary nontrivial zero-entropy factor.

---

## 3. Standardness, immersion, and I-cosiness: exact quantifiers

Use the conventional negative-time indexing

\[
 \mathcal F_{-N}=\mathcal S_N,\qquad N\geq0,              \tag{3.1}
\]

so that \(\mathcal F_n\subset\mathcal F_{n+1}\) for \(n<0\).  All
sigma-fields are completed and essentially separable.

### Definition 3.1 (immersion)

Let \(\mathcal F=(\mathcal F_n)_{n\leq0}\) and
\(\mathcal G=(\mathcal G_n)_{n\leq0}\) live on one probability space.
The filtration \(\mathcal F\) is **immersed** in \(\mathcal G\) if
\(\mathcal F_n\subset\mathcal G_n\) for every \(n\), and for every
\(n\leq0\) and every bounded \(Y\in\mathcal F_n\),

\[
 E(Y\mid\mathcal G_{n-1})=E(Y\mid\mathcal F_{n-1}).       \tag{3.2}
\]

Equivalently, \(\mathcal F_n\) and \(\mathcal G_{n-1}\) are conditionally
independent given \(\mathcal F_{n-1}\), or every \(\mathcal F\)-martingale
remains a \(\mathcal G\)-martingale.  Inclusion alone is not immersion.

Two copies \(\mathcal F'\) and \(\mathcal F''\) are **jointly immersed**
when each is immersed in the join filtration

\[
 \mathcal G_n=\mathcal F'_n\vee\mathcal F''_n.            \tag{3.3}
\]

This is the nonanticipation condition on a coupling of the two copies.

### Definition 3.2 (product type and standardness)

A filtration is of **product type** if it is isomorphic to the natural
filtration of a sequence of independent innovations indexed by
nonpositive time.  A filtration is **standard** if an isomorphic copy is
immersed in a product-type filtration.

This is Vershik standardness in the probabilistic formulation.  For
essentially separable discrete-time filtrations, the
Emery--Schachermayer theorem identifies it with I-cosiness below.

### Definition 3.3 (I-cosiness)

Let \(Y\) be a finite-valued \(\mathcal F_0\)-measurable variable.  Say
that \(Y\) is **I-cosy** if for every \(\varepsilon>0\) there exist, on
some probability space,

* two copies \(\mathcal F',\mathcal F''\) of \(\mathcal F\), jointly
  immersed in their join;
* an integer \(n_0<0\) such that
  \(\mathcal F'_{n_0}\) and \(\mathcal F''_{n_0}\) are independent; and
* the corresponding copies \(Y',Y''\),

such that

\[
 P(Y'\ne Y'')<\varepsilon.                              \tag{3.4}
\]

For real \(Y\), the equivalent usual formulation requires, for every
\(\delta>0\),

\[
 P(|Y'-Y''|\geq\delta)\leq\delta.                        \tag{3.5}
\]

The filtration is I-cosy when every \(\mathcal F_0\)-measurable variable
is I-cosy.  Standardness is equivalent to I-cosiness.

### 3.4 The independent-immersion coupling cost

For a finite \(Y\) and \(N\geq1\), define

\[
 c_N(Y)=\inf P(Y'\ne Y''),                               \tag{3.6}
\]

where the infimum runs over all jointly immersed copies for which
\(\mathcal F'_{-N}\) and \(\mathcal F''_{-N}\) are independent.  Product
copies show that the class is nonempty.  The variable \(Y\) is I-cosy if
and only if

\[
 \inf_{N\geq1}c_N(Y)=0.                                  \tag{3.7}
\]

For completeness, the product coupling is genuinely admissible, not just a
coupling of the terminal marginals.  On the product of two copies put

\[
 \mathcal F'_n=\mathcal F_n\otimes\{\varnothing,\Omega\},
 \qquad
 \mathcal F''_n=\{\varnothing,\Omega\}\otimes\mathcal F_n. \tag{3.8}
\]

The two filtrations are independent at every time, and for
\(Y'\in\mathcal F'_n\),

\[
 E(Y'\mid\mathcal F'_{n-1}\vee\mathcal F''_{n-1})
 =E(Y'\mid\mathcal F'_{n-1}),                            \tag{3.9}
\]

with the symmetric identity for the second copy.  Hence both copies are
immersed in their join.  The infimum in (3.6) is over couplings of the
**entire filtered processes** satisfying these conditional identities, not
over arbitrary couplings of the two terminal variables.

For a discrete terminal generator, (3.6) is the operational
independent-copy/Kantorovich version of the Vershik criterion.  A product
filtration can start independently in the remote past and share later
innovations; approximation by finitely many innovations makes (3.7) hold.
A secret already determined at every remote level cannot be changed by the
later shared innovations.

---

## 4. Exact noncosiness of the top-response secret

### Theorem 4.1 (remote-copy identity)

Let \(R\) be the binary secret of Proposition 2.1.  For every \(N\geq1\)
and every coupling admitted in (3.6),

\[
 \begin{aligned}
 P(R'=1,R''=1)&=u^2,\\
 P(R'=0,R''=0)&=(1-u)^2,\\
 P(R'\ne R'')&=2u(1-u).
 \end{aligned}                                           \tag{4.1}
\]

Consequently,

\[
 c_N(R)=2u(1-u)>0\quad\text{for every }N,                 \tag{4.2}
\]

so \(R\) is not I-cosy and its filtration is not standard.

#### Proof

The copied variable \(R'\) belongs to \(\mathcal F'_{-N}\) and \(R''\)
belongs to \(\mathcal F''_{-N}\), because \(R\) belongs to every remote
level.  The two remote sigma-fields are independent.  Hence \(R'\) and
\(R''\) are independent Bernoulli variables with common parameter \(u\),
which gives (4.1).  The value is the same for every admissible coupling, so
it is also the infimum.  Joint immersion is part of admissibility but no
additional use of it is needed after remote measurability is known.
\(\square\)

For the original centered real response reader, take two copies of the
**full-name** filtration \(\widehat{\mathcal F}\) in (2.9a), jointly
immersed in their join and with
\(\widehat{\mathcal F}'_{-N}\) and
\(\widehat{\mathcal F}''_{-N}\) independent.  Since \(q'\) and \(q''\)
belong to those two remote fields, the same proof gives

\[
 E(q'q'')=0,
 \qquad E|q'-q''|^2=2\|q\|_2^2                       \tag{4.3}
\]

at every remote depth.  Boundedness converts (4.3) to a positive
probability lower bound in the metric formulation (3.5).  Formula (4.3) is
not asserted for the minimal binary filtration \(\mathcal S\), because one
threshold indicator of \(q\) need not generate \(q\).  The binary extraction
records the sharp discrete cost in that minimal filtration and, by (2.2),
retains the least-order top response.

### Vershik metric reading

Put the discrete metric \(d_0(a,b)=\mathbf1_{\{a\ne b\}}\) on the two
terminal values of \(R\).  At every remote level,

\[
 \mathcal L(R\mid\mathcal F_{-N})=\delta_R.               \tag{4.3a}
\]

Therefore the Kantorovich distance between the conditional terminal laws
on two remote atoms is still \(d_0(R',R'')\).  Averaging over independent
remote atoms gives

\[
 \iint W_{d_0}(\delta_{R(\omega)},\delta_{R(\omega')})
       \,dP(\omega)\,dP(\omega')
 =2u(1-u).                                                \tag{4.3b}
\]

Because the secret is already measurable at every earlier partition, every
further Vershik metric iteration leaves this positive two-point diameter
unchanged.  Thus the intrinsic metric fails to collapse for the same
quantitative reason as (4.2); the I-cosiness and Vershik tests are not two
different obstructions here.

### Corollary 4.2 (selective cosiness would lower the order)

If the secret \(R\) of every putative least-order row were I-cosy, no such
row could exist.

#### Proof

I-cosiness would give a sequence of admissible couplings with disagreement
tending to zero.  Theorem 4.1 fixes every disagreement at
\(2u(1-u)>0\).  \(\square\)

The corollary is deliberately selective: full standardness of the whole
name filtration is stronger than needed.  It is enough to couple the one
binary variable which retains (2.2).

### 4.3 Exact ordinary-row implication

For a fixed \(r\geq3\) and a fixed transformation \(T\) mixing of every order
below \(r\), consider the following assertion.

> **Graph-response cosiness \(\mathrm{GRC}_r(T)\).**  For every fixed finite
> name of \(T\), every collection of fixed bounded readers, and every integer
> array \(a_0(m),\ldots,a_{r-1}(m)\) satisfying
> \(\min_{i\ne j}|a_i(m)-a_j(m)|\to\infty\), every binary top-response
> secret with nonzero full response obtained from an ordinary graph-law
> cluster is I-cosy in its stationary future filtration.

There is no positivity, monotonicity, comparable-gap, or prescribed-order
hypothesis on the input row.

### Theorem 4.3 (exact strength of graph-response cosiness)

For every \(T\) mixing of all orders below \(r\),

\[
 \mathrm{GRC}_r(T)
 \quad\Longleftrightarrow\quad
 T\text{ is mixing of order }r.                         \tag{4.4}
\]

The right side means ordinary convergence along every arbitrary signed
pairwise-separated row.

#### Proof

If ordinary order-\(r\) mixing fails, fix one bad row and readers, pass only
to the finite order-type and finite-law subsequences, and construct \(R\) by
Proposition 2.1.  Assertion \(\mathrm{GRC}_r(T)\) makes \(R\) I-cosy, while
Theorem 4.1 proves it is not.  Thus \(\mathrm{GRC}_r(T)\) fails.

Conversely, if \(T\) is mixing of order \(r\), every signed separated graph row
converges to product.  There is no graph-law cluster with a nonzero full
response, hence no binary top-response secret in the quantifier of
\(\mathrm{GRC}_r(T)\); that assertion holds vacuously.  This proves (4.4).
\(\square\)

Consequently the universal assertion \(\mathrm{GRC}_r(T)\) for all systems
mixing below \(r\) is exactly the universal order-\(r\) mixing theorem in
filtration language.  Assuming it for every \(r\geq3\) and inducting from
twofold mixing gives all finite orders.  It has no independent leverage
unless some strictly weaker, directly verifiable coupling property is
found.

---

## 5. Audit of candidate remote-copy couplings

The distinction between exact remote independence and ordinary mixing is
the central quantifier issue.

| coupling | jointly immersed? | remote levels independent? | deletes \(R\)? |
|---|---:|---:|---:|
| two product copies | yes | yes, at every level | no; cost \(2u(1-u)\) |
| identical copies | yes | no unless the level is trivial | yes |
| physical graph pair \((x,T^h x)\) | not automatic | only finite tests are asymptotically independent | not an admissible proof |
| copies conditioned on a common tail phase | possibly, relatively | no unconditionally | yes by assumption |
| splice independent histories and share later innovations | yes for product/regenerative filtrations | yes at the cut | cannot alter a tail-measurable \(R\) |

### 5.1 The literal graph pair is not an I-cosiness coupling

Twofold mixing gives, for fixed bounded \(F,G\),

\[
 E[F\,G\circ T^h]\longrightarrow EF\,EG.                \tag{5.1}
\]

It does not make two complete remote sigma-fields exactly independent for
one finite \(h\).  In the zero-entropy finite-generator factor, every
remote half-line equals the entire factor.  The two remote algebras in a
graph pair are therefore two presentations of the same source algebra,
not independent algebras.  Moreover, immersion in their join would require
the second graph copy never to reveal the first copy's next information in
advance; (5.1) does not establish this conditional identity.

Replacing exact independence in Definition 3.3 by asymptotic independence
of each fixed finite list defines a different and strictly weaker property.
It cannot be substituted into the Emery--Schachermayer criterion.

### 5.2 Conditional gluing does not delete an old secret

Suppose two remote boundary samples are drawn independently and their
conditional futures are coupled optimally.  Because \(R\) is measurable in
each boundary, its conditional law is already a point mass.  Later coupling
can make the copies agree only on the event that the two independent
boundary secrets were equal.  Formula (4.1) is precisely the remaining
failure probability.

If instead both boundaries are conditioned to have one common value of
\(R\), then the remote sigma-fields share \(\sigma(R)\) and are not
independent.  Calling them conditionally independent over \(\sigma(R)\)
defines **relative I-cosiness over the secret**.  It assumes the desired
agreement and cannot imply that \(R\) is constant.

### 5.3 Quotienting by the tail loses the defect

The quotient filtration \(\mathcal F_n/\mathcal T_+\) may be standard, and
the two copies may be conditionally I-cosy over a common tail.  Neither
statement controls the tail factor itself.  In the zero-entropy localized
name, \(\mathcal T_+=\mathcal B\), so the quotient is trivial.  Proving its
standardness says nothing about (2.2).

The relevant assertion must give unconditional independent remote copies
whose copies of \(R\) agree.  This is exactly what Theorem 4.1 forbids.

---

## 6. Stationary mixing stresses

### 6.1 Mixing zero-entropy rank-one names

Let \(T\) be any mixing zero-entropy aperiodic rank-one automorphism and
choose a finite generator \(Z\).  The entropy calculation used in (2.8)
gives

\[
 \sigma(Z_j:j\geq N)=\mathcal B
 \quad\text{for every }N,                               \tag{6.1}
\]

and similarly for remote past half-lines.  Thus the stationary future
filtration is constant.  For every nontrivial finite \(Y\in\mathcal B\),
independent remote copies have the fixed product mismatch of their common
law.

At the same time \(T\) is twofold mixing, so all fixed two-point
correlations decay.  Every finite graph law still has the literal form

\[
 (T^{a_0},\ldots,T^{a_{k-1}})_*\mu.                     \tag{6.2}
\]

This stress proves that twofold mixing, zero entropy, stationarity, and
one-dimensional graph provenance do not force standardness of the natural
filtration.  It is not asserted to be a counterexample to multiple mixing;
it isolates the filtration implication.

### 6.2 An I-cosy stationary quasigroup top law

Let \(G\) be a finite abelian group written additively, let \(\theta\) be a
probability law on \(G\), and define on \(G^r\)

\[
 \nu_\theta(x_0,\ldots,x_{r-1})
 =|G|^{-(r-1)}\theta(x_0+\cdots+x_{r-1}).                \tag{6.3}
\]

Equivalently, choose \(X_1,\ldots,X_{r-1}\) independently uniform, choose
\(E\sim\theta\) independently, and set

\[
 X_0=E-X_1-\cdots-X_{r-1}.                               \tag{6.4}
\]

Every proper role marginal is uniform product.  Relative to uniform
product measure on \(G^r\),

\[
 L(x)=|G|\theta(x_0+\cdots+x_{r-1}),\qquad K=L-1,        \tag{6.5}
\]

and every proper coordinate conditional expectation of \(K\) is zero.
If \(\theta\) is not uniform, the top interaction is nonzero.

Take iid copies of the whole \(r\)-tuple over physical time.  Its natural
filtration is product type.  Two copies can be independent up to time
\(-N\) and use the same iid tuple innovations afterward.  They are jointly
immersed, and their terminal top scores agree exactly.  Thus an
instantaneous pure-top secret is compatible with I-cosiness.

This role process is a stationary abstract joining stress.  No realization
of it as the nonproduct limit of escaping off-diagonal rows of one fixed
scalar source is supplied; asserting such a realization would beg the
multiple-mixing question.  Its top score is not carried by a remote future
tail.  Those are exactly the missing provenance features.

### 6.3 One fixed noisy temporal recurrence

For one finite shape

\[
 0=s_0<s_1<\cdots<s_{r-1}=D,                            \tag{6.6}
\]

the recurrence

\[
 Z_{n+D}=-\sum_{i<r-1}Z_{n+s_i}+\varepsilon_n           \tag{6.7}
\]

over a finite group has the one-shape law (6.3).  With full-support noise,
the \(D\)-register is a primitive finite-state Markov chain.  Its remote
copies admit successful Markov couplings, and the chain is all-orders
mixing.  With point-mass noise, the finite register evolves
deterministically and is nonmixing unless trivial.

Thus noise can make one stationary pure-top constraint cosy.  The model
does not put one fixed-strength kernel on infinitely many escaping shapes
in one source; changing \(D\) changes the process.

---

## 7. Split-word and Tsirelson-brick obstruction audit

These filtrations explain why even removing a literal tail secret would not
automatically prove standardness.  They do not, however, supply a stationary
graph-origin theorem.

### 7.1 Split words

On a nontrivial finite alphabet, at negative time \(n\leq0\), let \(X_n\)
be a uniform word of length
\(\ell_n\), where \(\ell_0=1\), \(\ell_{n-1}=r_n\ell_n\), and \(X_n\) is a
uniformly selected subword of \(X_{n-1}\).  The selector \(U_n\) is uniform
on \(\{1,\ldots,r_n\}\) and independent of the preceding filtration.

The natural split-word filtration has trivial intersection, but its exact
standardness criterion is

\[
 \text{nonstandard}
 \quad\Longleftrightarrow\quad
 \sum_{n\leq0}{\log r_n\over\ell_n}<\infty.              \tag{7.1}
\]

In the convergent case, the standardness/I-cosiness criterion supplies a
finite terminal variable whose mismatch stays bounded away from zero in
every admissible independent-remote nonanticipative coupling, even though
each step has an explicit independent selector.  Thus a trivial
intersection and named local innovations are not enough; the innovations
need to generate the whole filtration in the correct asymptotic sense.

The construction is intrinsically inhomogeneous: word lengths grow toward
\(-\infty\), and the ratios \(r_n\) encode the obstruction schedule.  The
row index \(m\) of (1.1) is not physical filtration time and cannot be
silently substituted for \(n\).  The graph-origin hypotheses provide no
nested uniform subword maps and no series such as (7.1).

### 7.2 Strong Tsirelson bricks

A strong \((r_1,r_2)\)-adic \(\alpha\)-brick is a triple of uniform finite
variables \((Z_0,Z_1,Z_2)\) such that:

1. \(Z_0\) and \(Z_2\) are independent;
2. \(Z_1\) is a function of \((Z_0,Z_2)\), and \(Z_0\) is a function of
   \(Z_1\);
3. \(Z_1\mid Z_0\) is uniform on \(r_1\) points and
   \(Z_2\mid Z_1\) is uniform on \(r_2\) points; and
4. for distinct middle states \(z_1',z_1''\),

\[
 \sum_z\min\{P(Z_2=z\mid z_1'),P(Z_2=z\mid z_1'')\}
 \leq\alpha.                                            \tag{7.2}
\]

For every nonanticipative coupling of two copies,

\[
 P(Z_2'\ne Z_2''\mid Z_1',Z_1'')
 \geq(1-\alpha)\mathbf1_{\{Z_1'\ne Z_1''\}}.            \tag{7.3}
\]

The infinite product requires the standard **alternating glued-brick**
construction, not just unrelated triples satisfying (7.2).  Write its
even and odd variables as

\[
 E_k=Z_{2k},\qquad O_k=Z_{2k-1},\qquad k\leq0,
\]

so that \((E_{k-1},O_k,E_k)\) is an \(\alpha_k\)-brick, with
\(0\leq\alpha_k<1\).  Consecutive bricks share \(E_k\); in particular, the
left-endpoint recovery property of the next brick makes \(E_k\) a function
of \(O_{k+1}\).  The standard
Markov gluing, as in Ceillier--Leuridan, has odd-time filtration

\[
 \mathcal H_k=\sigma(O_j:j\leq k)
\]

and the exact transition identity

\[
 \mathcal L(E_k\mid\mathcal H_k)
   =\mathcal L(E_k\mid O_k),\qquad k\leq-1.             \tag{7.3a}
\]

Now couple two copies so that both odd filtrations are immersed in their
join \(\mathcal G_k=\mathcal H'_k\vee\mathcal H''_k\).  Since
\(E_k\) is measurable at odd time \(k+1\), immersion and (7.3a) force the
two conditional marginals of \((E'_k,E''_k)\) given \(\mathcal G_k\) to
be the two one-brick kernels given \(O'_k,O''_k\).  The overlap bound (7.2)
therefore gives

\[
 P(E'_k\ne E''_k\mid\mathcal G_k)
 \geq(1-\alpha_k)\mathbf1_{\{O'_k\ne O''_k\}}.          \tag{7.3b}
\]

Because \(E_k\) is a function of \(O_{k+1}\), unequal even endpoints force
unequal next odd states.  Hence

\[
 P(O'_{k+1}\ne O''_{k+1}\mid\mathcal G_k)
 \geq(1-\alpha_k)\mathbf1_{\{O'_k\ne O''_k\}}.          \tag{7.3c}
\]

Iterating conditional expectations from a remote odd time \(n<0\) gives

\[
 P(O'_0\ne O''_0)
 \geq P(O'_n\ne O''_n)
       \prod_{k=n}^{-1}(1-\alpha_k).                    \tag{7.3d}
\]

If \(\mathcal H'_n\) and \(\mathcal H''_n\) are independent, then the two
copies of the nontrivial uniform variable \(O_n\) are independent, so
\(P(O'_n\ne O''_n)=1-|\operatorname{range}(O_n)|^{-1}\geq1/2\).
Consequently every admissible independent-remote coupling satisfies the
exact lower bound

\[
 P(O_0'\ne O_0'')=P(Z_{-1}'\ne Z_{-1}'')
 \geq {1\over2}\prod_{n\leq-1}(1-\alpha_n).              \tag{7.4}
\]

When \(\sum_{n\leq-1}\alpha_n<\infty\), the product is positive.  The resulting
filtration can have trivial intersection and still fail I-cosiness.
The deterministic checker below verifies one explicit brick overlap and
finite product arithmetic; the filtration-level gluing and induction are
the analytic argument (7.3a)--(7.3d), not a computational claim.

This obstruction also exposes the stationarity issue.  If a stationary
homogeneous brick chain supplied the same \(0<\alpha<1\) at each of \(N\)
successive scales, iterating (7.3) would give only

\[
 {1\over2}(1-\alpha)^N\longrightarrow0.                  \tag{7.5}
\]

To keep (7.4) positive, the bricks must become increasingly transverse,
normally with growing finite state spaces.  A stationary realization would
need to carry this scale schedule in a stationary state.  A static scale
phase risks a nonmixing invariant factor; a moving diffuse scale phase
requires a new construction.  Neither follows from twofold mixing or from
the fact that all graph coordinates lie on one \(\mathbb Z\)-orbit.

The split-word and brick examples therefore refute naive implications from
tail intersection or local innovations to standardness, but they do not
prove the graph-response cosiness property and do not give a counterexample
to Rokhlin's problem.

---

## 8. What is proved, what would suffice, and what remains open

### 8.1 Unconditional consequences

From a least-order bad row, the two imported fixed-source identities and
ordinary lower-order mixing give:

1. one fixed full-top likelihood \(K\) and one fixed response \(p\);
2. one bounded nonzero tail reader \(q\) satisfying (1.12);
3. one binary tail event \(R\) which retains a nonzero full response,
   (2.2), while every proper response vanishes, (2.3);
4. a minimal stationary decreasing binary filtration, (2.6)--(2.9);
5. the exact independent-immersion cost \(c_N(R)=2u(1-u)\) at every depth;
6. failure of I-cosiness and Vershik standardness for that filtration; and
7. a mixing, nonatomic/diffuse tail factor rather than a static invariant
   phase.

Item 7 uses only that a nontrivial finite atomic probability factor cannot
carry a mixing invertible action.  It does not call \(R\) invariant; its
orbit is the stationary process \((R_j)\).

### 8.2 Sufficient inputs for order descent

Each of the following would contradict the bad row.

1. **Top-selective I-cosiness.**  Prove (3.7) for the particular binary
   response secret \(R\).
2. **An unconditional remote regeneration.**  Construct jointly immersed
   copies, exactly independent at one remote level, whose top-response
   secret agrees with probability tending to one.
3. **A standard containing filtration without a common tail.**  Immerse the
   response filtration into a product-type filtration in a way preserving
   \(R\).  Standardness would then imply I-cosiness of \(R\).
4. **A direct stationary contraction ledger.**  Produce physical-time
   transition couplings with an upper bound on terminal disagreement tending
   to zero, and verify immersion exactly.  The Tsirelson estimate (7.3) is a
   lower bound in the opposite direction.

The first two are equivalent operational formulations at the needed binary
variable.  The third is stronger: standardness of a containing filtration
implies selective I-cosiness, whereas I-cosiness of one variable need not
standardize the whole filtration.  None is a known consequence of twofold
mixing.

### 8.3 Invalid substitutions

The following steps are not justified.

* Replace exact independence of remote sigma-fields by pairwise mixing of
  fixed cylinders.
* Use the physical graph pair as a co-immersed coupling without checking
  the conditional identity (3.2).
* Prove standardness only after quotienting by the tail secret.
* Share the tail phase and call the resulting conditional coupling
  unconditional I-cosiness.
* Infer that a standard iid role joining has no one-time pure-top
  interaction.
* Import the split-word series or a summable brick schedule without a
  physical stationary scale variable.
* Regard the bad-row index as filtration time.
* Use a coupling depending on \(m\) to create a moving terminal reader and
  insert that reader into mixing.

### 8.4 Final classification

The filtration formulation is exact but not independently reductive:

\[
\boxed{
\begin{array}{c}
\text{bad ordinary graph row}\\
\Longrightarrow\\
\text{binary least-order tail secret }R\\
\Longrightarrow\\
c_N(R)=2P(R=1)P(R=0)>0\text{ for every }N.
\end{array}}
\tag{8.1}
\]

To reverse the last arrow one needs a new graph-spatial theorem saying that
the one-dimensional origin creates an admissible coalescing immersion.
Stated with the quantifiers of \(\mathrm{GRC}_r(T)\), that theorem is
equivalent to ordinary order-\(r\) mixing by (4.4).  The present hypotheses
instead construct the obstruction variable explicitly.

---

## 9. Ordinary-limit and provenance audit

1. **Signed rows.**  A finite order-type subsequence and common translation
   produce (1.2); role labels remain attached to their readers.
2. **Fixed readers.**  The finite name, typed maps, \(K\), \(p\), \(q\), and
   \(R\) are fixed before any invocation of mixing on the retained row.
3. **Finite-law limit.**  The limit \(m\to\infty\) is taken in one finite
   simplex.  Binary extraction uses only an ordinary further subsequence.
4. **Tail limit.**  The R-627 reconstruction first fixes \(N\), lets
   \(m\to\infty\), and only then uses the reverse-martingale limit
   \(N\to\infty\).
5. **Filtration time.**  The index \(N\) in (2.6) is physical shift time.
   It is not the shape index \(m\).
6. **Exact coupling independence.**  Definition 3.3 requires equality of
   product laws for complete sigma-fields at one finite remote time.
   Asymptotic cylinder factorization is not substituted.
7. **Immersion.**  Every proposed coupling must verify (3.2) for each copy;
   marginal correctness is insufficient.
8. **Ordinary conclusion.**  The equivalence theorem covers every signed
   pairwise-separated input row and concerns ordinary, not Cesaro, mixing.
9. **Stress models.**  The iid quasigroup process, noisy recurrence,
   split-word filtration, Tsirelson bricks, and mixing rank-one names are
   separation models.  None is claimed to be a bad mixing transformation.
10. **No tail slogan.**  The nonstandardness conclusion rests on the
    secret-specific identities (2.2), (4.1), and (4.2).

The deterministic finite checker `verify_r630_filtration_icosiness.py`
verifies the product mismatch, the pure finite-group top law, an explicit
co-immersed iid coupling, and the strong-brick overlap ledger.  It makes no
computational claim about asymptotic multiple mixing or standardness.

### Filtration references used for terminology

* M. Emery and W. Schachermayer, *On Vershik's standardness criterion and
  Tsirelson's notion of cosiness*, Seminaire de Probabilites XXXV (2001).
* G. Ceillier, *The filtration of the split-words process*, Probability
  Theory and Related Fields 153 (2012), 269--292.
* G. Ceillier and C. Leuridan, *Filtrations at the threshold of
  standardness*, arXiv:1208.0110.
