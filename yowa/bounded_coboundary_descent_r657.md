# R-657: simultaneous escaping corners and bounded-coboundary descent

## 0. Verdict

Let \(r\geq 2\), write

\[
 \Pi=\mu^{\otimes r},\qquad
 B_v\nu=(T^{v_0}\times\cdots\times T^{v_{r-1}})_*\nu
 \quad(v\in\mathbb Z^r),
\]

and use the Koopman convention \(U^n f=f\circ T^n\).  Thus

\[
 \int\prod_i f_i\,d(B_v\nu)
 =\int\prod_i U^{v_i}f_i(x_i)\,d\nu.                 \tag{0.1}
\]

Suppose that a joining \(\lambda\) is invariant under the diagonal copy of
\(T\) and every proper coordinate marginal of \(\lambda\) is the product
marginal.  If \(T\) is twofold mixing, then every nontrivial cyclic
quotient orbit of \(\lambda\) escapes along its ray:

\[
 B_{nv}\lambda\longrightarrow\Pi
 \quad\text{as }|n|\to\infty                         \tag{0.2}
\]

for every nonconstant \(v\in\mathbb Z^r\), equivalently every nonzero
class in

\[
 \Lambda=\mathbb Z^r/\mathbb Z(1,\ldots,1).          \tag{0.3}
\]

This is stronger than escape along a single coordinate axis.  Its proof is
given below; (0.2) is not assumed.

There is a useful exact consequence.  If \(\lambda\ne\Pi\), choose a
bounded centered product witness

\[
 D=\int\prod_{i=0}^{r-1}f_i(x_i)\,d\lambda\ne0.
                                                               \tag{0.4}
\]

Choose distinct positive integers \(c_0,\ldots,c_{r-1}\), put

\[
 v_S=(c_i1_{i\in S})_{i<r}\qquad(S\subseteq[r]),     \tag{0.5}
\]

and let \(\eta>0\).  Every \(v_S\) with \(S\ne\varnothing\) is
nonconstant, including \(v_{[r]}=c\).  Hence one fixed integer \(M\) can be
chosen so that

\[
 \left|\int\prod_i f_i\,d(B_{Mv_S}\lambda)\right|<\eta
 \quad(\varnothing\ne S\subseteq[r]).                \tag{0.6}
\]

For the fixed bounded centered coboundaries

\[
 h_i=Mc_i,\qquad g_i=(I-U^{h_i})f_i,                 \tag{0.7}
\]

the exact corner identity, with the convention (0.1), is

\[
 \boxed{
 \int\prod_i g_i\,d\lambda
 =D+\sum_{\varnothing\ne S\subseteq[r]}(-1)^{|S|}
       \int\prod_i f_i\,d(B_{Mv_S}\lambda).}
                                                               \tag{0.8}
\]

Consequently

\[
 \left|\int\prod_i g_i\,d\lambda\right|
 \geq |D|-(2^r-1)\eta.                               \tag{0.9}
\]

Taking \(\eta<|D|/[2(2^r-1)]\) leaves a response at least
\(|D|/2\).  If \(\lambda\) is a cluster point of separated graph
joinings, (0.8) becomes a persistent graph-row correlation in which the
observable in every one of the \(r\) roles is one fixed bounded
coboundary.

This is the strongest surviving result of R-657.  It does **not** lower
the order.  Every one of the \(2^r\) fixed corner rows remains fully
separated.  Root-box telescoping proves only Cesaro cancellation.  Moving
one coboundary across the integral tests a moving product of the remaining
roles; lower-order mixing controls its integral, not its weak convergence
against the fixed remaining factor.

The obstruction is sharp already on an actual self-joining of a Bernoulli
shift.  The hard parity joining has all proper marginals product and has
quotient-orbit response

\[
 F(k)=1_{\{k=0\text{ in }\Lambda\}}.                 \tag{0.10}
\]

For the directions in (0.5), every nonempty corner in (0.8) is exactly
zero while the empty corner and the all-coboundary response are exactly
one.  A noisy parity version gives \(\rho\,1_{\{k=0\}}\) for any
\(0<|\rho|<1\) and has full support on every one-site role vector.  These
joinings are not asserted to be off-diagonal limits of one Bernoulli
automorphism; Bernoulli shifts are mixing of all orders.  They prove that
proper product marginals, diagonal invariance, raywise escape in every
nonzero quotient direction,
positivity, and bounded-coboundary identities alone cannot supply the
missing descent.

The exact remaining assertion would have to exclude this isolated-root
geometry by using an additional compatibility peculiar to off-diagonal
limits of a single graph sequence.  Because every least-order bad cluster
produces (0.8), excluding all such graph-origin coboundary witnesses is
equivalent in theorem strength to excluding the least failed order itself.
No such exclusion is proved here.

---

## 1. A least failed order and its fixed bad cluster

This section records all quantifiers needed to reach the starting joining.
It is included to prevent the proper-product stratum from being silently
assumed.

Assume that \(T\) is twofold mixing and that order \(r\) fails.  If some
finite order fails, choose the least such \(r\); then \(r\geq3\) and all
orders \(2,\ldots,r-1\) hold.  There are bounded measurable tests
\(a_0,\ldots,a_{r-1}\), a number \(\epsilon>0\), and integer rows

\[
 n^{(m)}=(n_0^{(m)},\ldots,n_{r-1}^{(m)})             \tag{1.1}
\]

such that

\[
 \Delta_m:=\min_{i<j}|n_i^{(m)}-n_j^{(m)}|\to\infty \tag{1.2}
\]

and the centered \(r\)-fold correlation stays at distance at least
\(\epsilon\) from zero.  This statement permits arbitrary signs and does
not say that each \(n_i^{(m)}\) separately tends to \(+\infty\).

Define the graph joinings

\[
 \lambda_m=(T^{n_0^{(m)}}\times\cdots\times
             T^{n_{r-1}^{(m)}})_*\mu.                \tag{1.3}
\]

The space of self-joinings with fixed one-coordinate marginals is compact
in the usual joining topology.  On a standard probability space this
topology can be metrized by a countable \(L^2\)-dense family of bounded
functions.  Equivalently, use a compact metric Borel model and tightness of
all couplings with fixed marginals.  Pass to a subsequence so that

\[
 \lambda_m\longrightarrow\lambda.                   \tag{1.4}
\]

Every \(\lambda_m\) is diagonally invariant, since \(\mu\) is
\(T\)-invariant.  Fixed-coordinate pushforwards are continuous in the
joining topology, so

\[
 B_{q(1,\ldots,1)}\lambda=\lambda
 \quad(q\in\mathbb Z).                               \tag{1.5}
\]

Let \(I\subsetneq[r]\).  If \(|I|=1\), the \(I\)-marginal is \(\mu\).
If \(2\leq|I|<r\), its row remains pairwise separated by (1.2), and
minimality of \(r\) gives mixing of order \(|I|\).  Therefore

\[
 (\pi_I)_*\lambda=\mu^{\otimes I}
 \quad\text{for every proper }I\subsetneq[r].        \tag{1.6}
\]

The bad scalar subsequence can be chosen convergent and bounded away from
zero, so \(\lambda\ne\Pi\).

Rectangles determine probability measures on a standard product space.
Choose \(A_i\in\mathcal B\) with

\[
 \lambda(A_0\times\cdots\times A_{r-1})
 \ne\prod_i\mu(A_i).                                 \tag{1.7}
\]

Put \(f_i=1_{A_i}-\mu(A_i)\).  When the product is expanded, every term
missing at least one centered coordinate is evaluated by a proper marginal
and agrees for \(\lambda\) and \(\Pi\).  Hence

\[
 D:=\int\prod_i f_i\,d\lambda
 =\lambda(A_0\times\cdots\times A_{r-1})
  -\prod_i\mu(A_i)\ne0.                              \tag{1.8}
\]

Thus the witness in (0.4) may be taken real, centered, and bounded by one.

No topological regularity of \(T\) is used here.  Continuity of a fixed
product test in joining topology follows by approximating its factors in
\(L^2(\mu)\); the fixed marginals make the telescoping approximation error
uniform over the joining space.

## 2. Raywise escape in every quotient direction

### 2.1 The centered tensor calculation

We now prove (0.2).  In fact the following lemma only needs twofold mixing,
diagonal invariance, and proper product marginals.

**Lemma 2.1 (all-direction ray escape).**  Let \(T\) be mixing.  Let
\(\nu\) be a diagonally invariant probability measure on \(X^r\) satisfying

\[
 (\pi_I)_*\nu=\mu^{\otimes I}
 \quad( I\subsetneq[r]).                             \tag{2.1}
\]

Then, for every nonconstant \(v\in\mathbb Z^r\),

\[
 B_{nv}\nu\to\Pi\quad\text{as }|n|\to\infty.       \tag{2.2}
\]

*Proof.*  First let every \(f_i\in L^\infty(\mu)\) be centered.  Choose
one value \(a\) taken by \(v\), and let

\[
 A=\{i:v_i=a\},\qquad J=[r]\setminus A.              \tag{2.3}
\]

By definition, \(A\) is one complete level set.  Because \(v\) is
nonconstant, both \(A\) and \(J\) are nonempty.  Diagonal invariance removes
the common shift \(na\):

\[
 \begin{aligned}
 I_n
 &:=\int\prod_i U^{nv_i}f_i(x_i)\,d\nu\\
 &=\int \left(\prod_{i\in A}f_i(x_i)\right)
           \left(\prod_{j\in J}U^{n(v_j-a)}f_j(x_j)\right)d\nu.
                                                               \tag{2.4}
 \end{aligned}
\]

Let

\[
 H(x_J)=E_\nu\!\left[\prod_{i\in A}f_i(x_i)
             \mathrel{\big|}\sigma(x_j:j\in J)\right].       \tag{2.5}
\]

By (2.1), the law of \(x_J\) is \(\mu^{\otimes J}\).  Hence

\[
 I_n=\int_{X^J}H(x_J)
       \prod_{j\in J}U^{n d_j}f_j(x_j)\,d\mu^{\otimes J},
 \qquad d_j=v_j-a\ne0.                              \tag{2.6}
\]

Finite sums of elementary tensors

\[
 H_L(x_J)=\sum_{\ell=1}^L\prod_{j\in J}h_{\ell,j}(x_j)          \tag{2.7}
\]

are dense in \(L^2(\mu^{\otimes J})\).  For one elementary tensor, (2.6)
factorizes as

\[
 \prod_{j\in J}\int h_{\ell,j}\,U^{nd_j}f_j\,d\mu.             \tag{2.8}
\]

Every \(d_j\ne0\), so
\(|nd_j|\to\infty\).  Twofold mixing, extended from indicators to
\(L^2\), sends every factor in (2.8) to
\((\int h_{\ell,j})(\int f_j)=0\).  The \(L^2\)-approximation error in
(2.6) is at most

\[
 \|H-H_L\|_2\prod_{j\in J}\|f_j\|_\infty.           \tag{2.9}
\]

First choose \(L\), then let \(|n|\to\infty\), and finally let the error
in (2.9) tend to zero.  This proves \(I_n\to0\).

For arbitrary bounded \(f_i\), expand every factor into its mean plus its
centered part.  A term whose centered-coordinate set \(K\) is proper is
zero exactly, because the \(K\)-marginal is product and remains product
under separate coordinate shifts.  The term with all coordinates centered
tends to zero by the preceding paragraph.  The constant term is
\(\prod_i\int f_i\,d\mu\).  Product tests determine joining convergence,
proving (2.2).  \(\square\)

### 2.2 What is and is not used

The proof handles an arbitrary vector with repeated levels.  It is not an
iteration of single-coordinate escape, and it does not interchange several
limits.  Conditioning on one entire level set is essential: every
coordinate in the complement then has a nonzero relative speed, while the
complement marginal is an honest product measure.  The elementary-tensor
factorization reduces the calculation to ordinary two-point correlations.

The convergence is two-sided in \(n\).  Negative entries of \(v\) cause no
change because mixing is assumed as the absolute lag tends to infinity.
The quotient in (0.3) is torsion-free, so a nonzero quotient direction
stays nonzero under multiplication by \(n\ne0\).

Lemma 2.1 applies to more joinings than off-diagonal limits.  That breadth
is useful for the corner selection, but it is also why the parity joining
in Section 6 survives it.

## 3. Simultaneous selection of all nonempty corners

### 3.1 The corner directions

Fix pairwise distinct positive integers \(c_i\).  For each subset \(S\),
let \(v_S\) be as in (0.5).  If \(S\) is nonempty and proper, the vector has
a positive coordinate and a zero coordinate, so it is nonconstant.  If
\(S=[r]\), it is nonconstant because the \(c_i\) are distinct.  Therefore

\[
 [v_S]\ne0\text{ in }\Lambda
 \quad(\varnothing\ne S\subseteq[r]).                \tag{3.1}
\]

There are only \(2^r-1\) such directions.  Given any weak neighborhood
\(\mathcal O\) of \(\Pi\), Lemma 2.1 supplies, for each nonempty \(S\), a
threshold \(N_S\) such that

\[
 |n|\geq N_S\Longrightarrow B_{nv_S}\lambda\in\mathcal O.     \tag{3.2}
\]

One integer

\[
 M\geq\max_{\varnothing\ne S\subseteq[r]}N_S         \tag{3.3}
\]

works simultaneously.  This is a finite maximum, not a uniformity theorem
over infinitely many directions.

For (0.6), take the neighborhood defined by the single fixed product test
and tolerance \(\eta\).  Since every \(f_i\) is centered,
\(\int\prod_i f_i\,d\Pi=0\).

### 3.2 Exact inclusion-exclusion

Put \(h_i=Mc_i\) and \(g_i=f_i-U^{h_i}f_i\).  Direct multiplication gives

\[
 \begin{aligned}
 \int\prod_i g_i\,d\lambda
 &=\sum_{S\subseteq[r]}(-1)^{|S|}
   \int\left(\prod_{i\in S}U^{h_i}f_i(x_i)\right)
          \left(\prod_{i\notin S}f_i(x_i)\right)d\lambda\\
 &=\sum_{S\subseteq[r]}(-1)^{|S|}
   \int\prod_i f_i\,d(B_{Mv_S}\lambda).              \tag{3.4}
 \end{aligned}
\]

The empty subset is \(B_0\lambda=\lambda\), proving (0.8).  In particular,
the full subset has sign \((-1)^r\); it is not a diagonal translate because
the \(c_i\) are distinct.  This is the anchor that is lost if one chooses
the same coboundary step in every role.

The norm ledger is

\[
 \int g_i\,d\mu=0,\qquad
 \|g_i\|_\infty\leq2\|f_i\|_\infty.                 \tag{3.5}
\]

No potential grows, no rate of mixing is used, and \(M\) is fixed after
\(\lambda,f_i,\eta\) have been fixed.

### 3.3 Return to the graph rows

From \(\lambda_m\to\lambda\), for every subset \(S\),

\[
 \begin{aligned}
 &\int_X\prod_i U^{n_i^{(m)}+h_i1_{i\in S}}f_i\,d\mu\\
 &\hspace{30mm}\longrightarrow
 \int\prod_i f_i\,d(B_{Mv_S}\lambda).               \tag{3.6}
 \end{aligned}
\]

Consequently

\[
 \int_X\prod_i U^{n_i^{(m)}}g_i\,d\mu
 \longrightarrow\int\prod_i g_i\,d\lambda,          \tag{3.7}
\]

whose absolute value is at least \(|D|/2\) for the preceding choice of
\(\eta\).

Let \(H=\max_i|h_i|\).  Every corner row in (3.6) satisfies

\[
 \begin{aligned}
 &\min_{i<j}
 |(n_i^{(m)}+h_i1_{i\in S})-(n_j^{(m)}+h_j1_{j\in S})|\\
 &\hspace{35mm}\geq\Delta_m-2H\longrightarrow\infty.            \tag{3.8}
 \end{aligned}
\]

Thus not one nonempty corner is a collision face.  This is the first exact
reason inclusion-exclusion does not descend to a proper order.

Equations (3.6)--(3.8) are unaffected by subtracting one row time from all
coordinates.  Such normalization is optional, and negative original times
remain legal because \(T\) is invertible.

## 4. The root-lattice derivative and its exact telescoping identities

Let \(\rho_i\in\Lambda\) be the class of the \(i\)-th coordinate vector,
and put

\[
 a_i=h_i\rho_i,\qquad
 F(x)=\int\prod_i U^{x_i}f_i(x_i')\,d\lambda(x'),     \tag{4.1}
\]

where any representative of \(x\in\Lambda\) may be used.  Diagonal
invariance makes \(F\) well-defined.  For

\[
 (\tau_aF)(x)=F(x+a),\qquad
 P=\prod_{i=0}^{r-1}(I-\tau_{a_i}),                  \tag{4.2}
\]

the coboundary response is

\[
 G(x):=\int\prod_i U^{x_i}g_i\,d\lambda=(PF)(x),
 \qquad |G(0)|\geq |D|/2.                            \tag{4.3}
\]

For arbitrary positive integers \(N_i\), commutation of translations and
one-dimensional telescoping give the exact box identity

\[
 \boxed{
 \sum_{0\leq q_i<N_i}
   G\!\left(x+\sum_iq_i a_i\right)
 =\left[\prod_i(I-\tau_{N_i a_i})F\right](x).}       \tag{4.4}
\]

Hence

\[
 \left|\frac1{\prod_iN_i}
 \sum_{0\leq q_i<N_i}G\!\left(x+\sum_iq_i a_i\right)\right|
 \leq\frac{2^r\|F\|_\infty}{\prod_iN_i}.           \tag{4.5}
\]

There may be repeated quotient points in the parametrized box because the
\(r\) directions lie in the \((r-1)\)-dimensional lattice.  Identity (4.4)
counts them with multiplicity and remains exact.

For a single role \(j\),

\[
 \sum_{q=0}^{N-1}G(x+qa_j)
 =\left[\prod_{i\ne j}(I-\tau_{a_i})\right]
      (I-\tau_{Na_j})F(x),                           \tag{4.6}
\]

so its average is \(O(1/N)\), uniformly in \(x\).  Neither (4.5) nor
(4.6) controls an individual summand.  In particular, they do not imply
that \(G(0)=0\).

## 5. Audits of the proposed descent mechanisms

### 5.1 Partial sums of one fixed coboundary

Normalize a graph row by a common translation and write

\[
 H_m=\prod_{i=1}^{r-1}U^{n_i^{(m)}-n_0^{(m)}}g_i,
 \qquad K_m(q)=\int U^{qh_0}g_0\,H_m\,d\mu.          \tag{5.1}
\]

Since \(g_0=(I-U^{h_0})f_0\),

\[
 \sum_{q=0}^{N-1}K_m(q)
 =\int(f_0-U^{Nh_0}f_0)H_m\,d\mu.                   \tag{5.2}
\]

For instance,

\[
 \left|\frac1N\sum_{q<N}K_m(q)\right|
 \leq\frac{2\|f_0\|_2\|g_1\|_2
                  \prod_{i=2}^{r-1}\|g_i\|_\infty}{N},       \tag{5.3}
\]

uniformly in \(m\).  This is only average smallness.  A sequence with
values \(1,-1,0,0,\ldots\) has bounded partial sums, tends pointwise to
zero, and has a nonzero value at zero.  Section 6 realizes exactly this
kind of finite spike by a joining.

Summation by parts does not improve (5.3).  If \(b(q)\) is a bounded
potential and \(K(q)=b(q)-b(q+1)\), then

\[
 \sum_qw_qK(q)=\sum_q(w_q-w_{q-1})b(q)               \tag{5.4}
\]

up to endpoint terms.  A weight which isolates \(q=0\) has total variation
bounded below by a fixed constant.  Weights with small variation are
necessarily spread out and recover a Cesaro statement, not the value at
zero.

### 5.2 The tempting integration by parts

At \(q=0\), invariance of \(\mu\) gives

\[
 \begin{aligned}
 K_m(0)
 &=\int(I-U^{h_0})f_0\,H_m\,d\mu\\
 &=\int f_0\,(I-U^{-h_0})H_m\,d\mu.                 \tag{5.5}
 \end{aligned}
\]

Mixing of order \(r-1\) proves

\[
 \int H_m\,d\mu\longrightarrow0.                   \tag{5.6}
\]

It does **not** prove \(H_m\rightharpoonup0\) in \(L^2\).  Testing that
weak convergence against \(g_0\) is precisely the original \(r\)-fold
correlation.  In particular, (5.6) controls neither term on the last line
of (5.5) when it is paired with \(f_0\).

Expanding the product difference is also exact but does not reduce arity.
For \(v_i=U^{n_i^{(m)}-n_0^{(m)}}g_i\),

\[
 \prod_{i=1}^{r-1}v_i-\prod_{i=1}^{r-1}U^{-h_0}v_i
 =\sum_{j=1}^{r-1}
   \left(\prod_{i<j}U^{-h_0}v_i\right)
   (v_j-U^{-h_0}v_j)
   \left(\prod_{i>j}v_i\right).                     \tag{5.7}
\]

After multiplication by \(f_0\), every summand in (5.7) still contains one
fixed observable from every role, and all its sites remain separated after
the fixed shifts.  It is another order-\(r\) correlation.

### 5.3 A bounded cycle does not isolate the target

The directions \(a_i=h_i\rho_i\) obey an integer relation.  Let

\[
 L=\operatorname{lcm}(h_0,\ldots,h_{r-1}),\qquad
 \ell_i=L/h_i.
\]

Since \(\sum_i\rho_i=0\) in \(\Lambda\),

\[
 \sum_i\ell_i a_i=L\sum_i\rho_i=0.                 \tag{5.8}
\]

With \(p_0=0\) and \(p_{j+1}=p_j+\ell_j a_j\), any function \(A\) on
\(\Lambda\) satisfies the closed-path identity

\[
 \sum_{j=0}^{r-1}\tau_{p_j}(I-\tau_{\ell_j a_j})A=0.             \tag{5.9}
\]

Also

\[
 I-\tau_{\ell_j a_j}
 =\left(\sum_{q=0}^{\ell_j-1}\tau_{qa_j}\right)
   (I-\tau_{a_j}).                                  \tag{5.10}
\]

But (5.9) involves first differences in different directions.  Multiplying
it by the common operator \(P\) gives only the tautological closed-path
identity for differences of \(G=PF\); it does not give an average of \(G\)
itself.  Multiplying its \(j\)-th term by
\(\prod_{i\ne j}(I-\tau_{a_i})\) would produce sums of \(G\), but then the
multipliers vary with \(j\), and the telescoping in (5.9) is destroyed.

Algebraically, \(\Lambda\cong\mathbb Z^{r-1}\) is torsion-free and its
Laurent group ring is a domain.  Every \(a_i\ne0\), so

\[
 P=\prod_i(1-t^{a_i})\ne0                            \tag{5.11}
\]

and there is no nonzero universal Laurent polynomial \(Q\) with \(QP=0\).
The integer relation (5.8) only says \(t^{\sum_i\ell_i a_i}-1=0\), which is
the zero element already.  It supplies no annihilator of \(G(0)\).

### 5.4 Finite discrete Poincare and capacity

Box telescoping controls a normalized signed sum.  A pointwise estimate
would need a local-to-global principle forbidding isolated mixed
derivatives.  Such a principle is false for bounded arrays: take

\[
 F=1_{\{0\}}\quad\text{on }\Lambda.                 \tag{5.12}
\]

The \(2^r\) subset sums \(\sum_{i\in S}a_i\) are distinct in \(\Lambda\)
for the chosen distinct positive \(c_i\).  Therefore

\[
 (PF)(0)=1.                                          \tag{5.13}
\]

For completeness, if the subset sums for \(S,R\) agreed, then
\(h_i(1_{i\in S}-1_{i\in R})\) would be the same integer for every \(i\).
If any coordinate had the same membership in \(S\) and \(R\), that integer
would be zero and hence \(S=R\).  Otherwise \(R=S^c\); both signs then occur
unless one set is empty, and in the remaining empty/full case equality
would require all positive \(h_i\) to be equal.  Pairwise distinctness
excludes it.

Nevertheless \(PF\) is supported on at most \(2^r\) points, all of its
normalized box means and normalized \(\ell^p\)-energies tend to zero, and
all identities (4.4), (4.6), and (5.9) hold exactly.

Thus the capacity of a point for the available finite-difference data is
positive: a unit value can be carried with an \(N\)-independent finite
amount of derivative mass inside arbitrarily large boxes.  Any Poincare
constant strong enough to recover the central value from a normalized
box quantity must grow at least like the box volume and cancels the desired
small factor.

### 5.5 Spectral zeros at the trivial character

The scalar higher-correlation array is not, in general, known to be a
positive-definite coefficient on \(\Lambda\).  Even granting that stronger
property does not fix the preceding problem.

The dual group is

\[
 \widehat\Lambda=\{(z_0,\ldots,z_{r-1})\in\mathbb T^r:
                         \prod_i z_i=1\}.             \tag{5.14}
\]

For Haar measure \(m_{\widehat\Lambda}\), the function in (5.12) is

\[
 F(x)=\int_{\widehat\Lambda}z^x\,dm_{\widehat\Lambda}(z).      \tag{5.15}
\]

The mixed derivative has multiplier

\[
 p(z)=\prod_i(1-z^{a_i}).                            \tag{5.16}
\]

Each factor vanishes at the trivial character, and on an entire
hypersurface.  But those hypersurfaces are Haar null.  Expanding (5.16),
the Haar integral selects the zero subset sums.  The empty subset is the
only one, so

\[
 \int p(z)\,dm_{\widehat\Lambda}(z)=1,               \tag{5.17}
\]

which is (5.13).  A finite-order zero at one spectral point has no force
without spectral mass concentrating there.  Mixing gives the opposite
kind of information: absence of relevant atoms, not such concentration.

Section 8 gives the same audit with a singular Rajchman Riesz product.

### 5.6 Why a moving scale is not a repair

The common \(M\) in Section 3 is fixed before passing back from \(\lambda\)
to \(\lambda_m\).  If one replaces it by \(M_m\to\infty\), weak joining
convergence does not imply

\[
 B_{M_m v}\lambda_m-B_{M_m v}\lambda\to0.           \tag{5.18}
\]

Coordinate translations are not equicontinuous in the weak joining
topology.  The graph joining

\[
 \gamma_m=\operatorname{Law}(x,T^m x)\to\mu\otimes\mu             \tag{5.19}
\]

for a mixing \(T\), while shifting its second coordinate by \(-m\) sends
\(\gamma_m\) back to the diagonal joining.  More generally, shifting every
coordinate of (1.3) by \(-n_i^{(m)}\) collapses the entire graph joining to
the full diagonal.

Thus a row-dependent choice which tries to force collisions loses the
only continuity used in (3.6).  It also replaces the fixed \(g_i\) by
moving tests.  Lower-order mixing has no uniform statement for those
tests.

## 6. The exact hard and soft parity stress

Let \(X=\{-1,1\}^{\mathbb Z}\) with fair Bernoulli measure and let \(T\) be
the shift.  On an auxiliary probability space take independent fair
Bernoulli processes

\[
 Y_0,\ldots,Y_{r-2}                                  \tag{6.1}
\]

and an independent iid sign process \(E\) with

\[
 \mathbb E E(t)=\rho,\qquad -1\leq\rho\leq1.         \tag{6.2}
\]

Define

\[
 Y_{r-1}(t)=E(t)\prod_{i=0}^{r-2}Y_i(t).             \tag{6.3}
\]

Let \(\lambda_\rho\) be the law of the \(r\) processes.  Every individual
role is a fair Bernoulli shift.  Any proper set of roles is jointly product:
if the last role is present, at least one fair base sign is missing and
randomizes it independently of all displayed roles.  This holds
independently at every time.  Hence

\[
 (\pi_I)_*\lambda_\rho=\mu^{\otimes I}
 \quad(I\subsetneq[r]).                              \tag{6.4}
\]

The joining is diagonally shift-invariant.  With the one-site sign test
\(f_i(y)=y(0)\), independence of all underlying signs gives the exact
formula

\[
 \int\prod_{i=0}^{r-1}U^{k_i}f_i\,d\lambda_\rho
 =\rho\,1_{\{k_0=k_1=\cdots=k_{r-1}\}}.             \tag{6.5}
\]

Indeed, for each \(i<r-1\), the sign \(Y_i\) occurs at times \(k_i\) and
\(k_{r-1}\); its expectation vanishes unless those times agree.  When all
times agree, the base signs cancel and only \(E(k_{r-1})\) remains.

Thus the quotient array is exactly

\[
 F_\rho(k)=\rho\,1_{\{k=0\text{ in }\Lambda\}}.      \tag{6.6}
\]

For \(\rho\geq0\) it is positive definite; for every \(\rho\) it belongs to
\(c_0(\Lambda)\) and escapes not only on rays but along every sequence
leaving finite sets.  Lemma 2.1 also
shows \(B_{nv}\lambda_\rho\to\Pi\) for every nonzero quotient direction.

For the simultaneous corner directions, (3.1) gives

\[
 \int\prod_i f_i\,d(B_{Mv_S}\lambda_\rho)
 =\begin{cases}
 \rho,&S=\varnothing,\\
 0,&S\ne\varnothing.
 \end{cases}                                         \tag{6.7}
\]

Therefore, with \(g_i=(I-U^{Mc_i})f_i\),

\[
 \int\prod_i g_i\,d\lambda_\rho=\rho.              \tag{6.8}
\]

For \(|\rho|<1\), the one-time role vector has density

\[
 2^{-r}\left(1+\rho\prod_i y_i\right)               \tag{6.9}
\]

and hence full support.  The obstruction is not a hard zero-probability
artifact.

Because a Bernoulli shift is mixing of all orders, \(\lambda_\rho\) is not
an off-diagonal limit along a separated graph-row sequence in that system.
It is an adversarial self-joining satisfying every premise used in
Sections 2--5.  Any valid continuation must introduce and use an additional
graph-origin compatibility which (6.4)--(6.9) do not have.

## 7. Sparse and superlacunary array stresses

The parity joining gives one isolated root.  The same obstruction can be
placed on an arbitrary sparse family of separated roots.

Let

\[
 D_*=\left\{\sum_{i\in S}a_i:S\subseteq[r]\right\}\subset\Lambda.          \tag{7.1}
\]

Choose a superlacunary sequence \(x_m\in\Lambda\) represented by fully
separated rows so that

\[
 (x_m+D_*-D_*)\cap\{x_\ell:\ell\ne m\}=\varnothing. \tag{7.2}
\]

For example, take a fixed separated integer shape and multiply it by
positive integers \(L_m\) growing faster than the sum of all preceding
ones and the finite diameter of \(D_*-D_*\).  One may make the \(L_m\) a
Sidon set as well.  Put

\[
 A=1_{\{x_m:m\geq1\}}.                               \tag{7.3}
\]

Since the subset sums in (7.1) are distinct, (7.2) gives

\[
 (PA)(x_m)=1\quad\text{for every }m.                 \tag{7.4}
\]

All other points in each finite derivative cloud remain fully separated
for large \(m\), while the cloud density in any growing root box tends to
zero.  This is the fixed-direction counterpart of the sparse marker in
R-052.  It satisfies every finite box and cycle identity because those are
algebraic identities for arbitrary arrays.

The array in (7.3) is not asserted to be a higher-correlation array of one
mixing transformation.  It tests the proposed local-to-global lemma: any
such lemma derived only from boundedness, finite differences, collision
boundary values, or box telescoping is false before graph origin is used.

Superlacunary original time rows also show directly why fixed shifts do not
create useful coincidences.  If all gaps dominate \(H=\max_i|h_i|\), the
entire corner cloud has essentially the same separation geometry as its
empty corner.  No arithmetic progression assumption is involved.

## 8. Singular Rajchman and Gaussian spectral stress

This section tests the suggestion that the factors \(1-z^{h_i}\) might
force vanishing because they have a zero at \(z=1\).

Choose positive integers \(q_j\) satisfying

\[
 q_1>\sum_i h_i,\qquad
 q_{j+1}>3\sum_{k\leq j}q_k,                         \tag{8.1}
\]

and numbers \(0<\alpha_j<1\) with

\[
 \alpha_j\to0,\qquad \sum_j\alpha_j^2=\infty.       \tag{8.2}
\]

The dissociated Riesz product on the circle is the weak-* limit

\[
 \sigma=\mathop{\mathrm{w^*\!-\!lim}}_{J\to\infty}
       \prod_{j=1}^{J}
       \bigl(1+\alpha_j\cos(q_j\theta)\bigr)\,dm(\theta).
                                                               \tag{8.3}
\]

The measure \(\sigma\) is singular by the standard Riesz-product criterion
in (8.2).  Its
nonzero Fourier coefficients occur at unique finite signed sums of the
\(q_j\), with coefficient equal to the corresponding product of
\(\alpha_j/2\).  Since the largest used index tends to infinity along any
unbounded sequence in the Fourier support, \(\alpha_j\to0\) implies

\[
 \widehat\sigma(n)\to0\quad(|n|\to\infty).           \tag{8.4}
\]

Thus \(\sigma\) is singular and Rajchman.

Condition (8.1) makes

\[
 \widehat\sigma\!\left(\sum_{i\in S}h_i\right)=0
 \quad(\varnothing\ne S\subseteq[r]),\qquad
 \widehat\sigma(0)=1.                               \tag{8.5}
\]

Consequently the exact finite difference is

\[
 \left[\prod_i(I-\tau_{h_i})\widehat\sigma\right](0)=1.        \tag{8.6}
\]

The multiplier has every proposed zero at the trivial character, the
spectral measure is singular, and every two-point coefficient is
Rajchman, yet the isolated mixed-difference response is maximal.

The standard stationary Gaussian construction with spectral measure
\(\sigma\) gives a mixing \(\mathbb Z\)-Gaussian system; singularity of the
first-chaos measure \(\sigma\) gives zero Gaussian entropy.  Formula (8.6)
is then an exact
first-chaos spectral calculation.  Gaussian mixing is in fact mixing of
all orders, so this is not a counterexample.  It shows precisely that
Rajchman decay, singularity, zero entropy, and spectral zeros of fixed
coboundaries do not by themselves prove the desired pointwise
higher-correlation descent.

## 9. Finite cyclic parity and the LFSR stress

There is also a completely finite algebraic check.  Let

\[
 H=2^{r-1}
\]

and enumerate the vectors of \(\mathbb F_2^{r-1}\) around one cyclic orbit
of a permutation \(R\) of \(H\) points.  For the coordinate characters
\(\chi_0,\ldots,\chi_{r-2}\), put

\[
 \chi_{r-1}=\prod_{i=0}^{r-2}\chi_i.                 \tag{9.1}
\]

Every proper collection of the \(r\) characters is independent and
centered under the uniform measure, while

\[
 \prod_{i=0}^{r-1}\chi_i=1.                         \tag{9.2}
\]

Every centered function on a finite cycle is an exact coboundary.  Indeed,
if \(U\phi=\phi\circ R\) and \(\sum_{t=0}^{H-1}f(R^t x)=0\), define
successively

\[
 \phi(R^{t+1}x)=\phi(R^t x)-f(R^t x);               \tag{9.3}
\]

the zero sum closes the cycle and \(f=(I-U)\phi\).  Hence all \(r\) roles
in (9.2) can simultaneously be exact coboundaries while the top response
is one and every proper response is product.

A primitive \(d\)-stage binary LFSR, with \(d\geq r-1\), replaces the
\(2^d\)-point enumeration by its single orbit through all \(2^d-1\)
nonzero states.  Choose linearly independent vectors

\[
 e_1,\ldots,e_{r-1},\quad e_1+\cdots+e_{r-1}.        \tag{9.4}
\]

Their full character product is one.  Every proper projection differs
from the uniform product distribution by total variation

\[
 \frac{1-2^{-k}}{2^d-1}                              \tag{9.5}
\]

for a \(k\)-role independent projection.  Centering each character makes
it an exact cycle coboundary, and the centered top moment tends to one as

\[
 1+O_r((2^d-1)^{-1}).                                \tag{9.6}
\]

This is the cyclic-tower/LFSR obstruction in a fixed finite ledger.  A
finite cycle is not mixing, and placing longer words on successive towers
requires a cross-stage compatibility not furnished by (9.3)--(9.6).  The
example is used only to falsify a purely finite coboundary or proper-face
identity.

## 10. Comparison with R-563

R-563 used row-dependent cyclic gaps \(h_i(m)\), triangular potentials of
size \(N_m\), and the approximation

\[
 f_i-A_{N_m}^{(h_i(m))}f_i
 =(I-U^{h_i(m)})g_{N_m,h_i(m)}(f_i).                 \tag{10.1}
\]

When its potentials were opened, the \(2^r\) base corners expanded into an
\(N_m^r\) coefficient cloud.  Almost all absolute coefficient mass returned
to fully separated top configurations, and the original row retained
coefficient \(((N_m-1)/N_m)^r\to1\).  The proposed collision cancellation
therefore failed.

R-657 makes a different and genuine improvement.  It keeps the potentials
and steps fixed, has only \(2^r\) corners, and uses quotient escape to make
every nonempty corner value small simultaneously.  Thus it really does
isolate the empty-corner value and produces an exact bad correlation of
bounded coboundaries.

What it does not improve is arity.  Fixed shifts preserve separation by
(3.8), so the finite cloud contains no collision face at all.  Telescoping
the resulting fixed mixed derivative yields (4.4), which permits isolated
spikes exactly as (6.6) and (7.4) show.  R-563 was blocked because its
coefficient cloud did not isolate the target; R-657 isolates the target but
still has no mechanism converting a top mixed derivative into a proper-face
correlation.

## 11. Strongest theorem and exact gap strength

Combining Sections 1--3 gives the following unconditional statement.

**Theorem 11.1 (least-order bounded-coboundary extraction).**  Let \(T\) be
an invertible mixing probability-preserving transformation.  Suppose
mixing holds through order \(r-1\) and fails at order \(r\geq3\).  Then
there exist

1. a separated sequence of arbitrary signed integer \(r\)-rows;
2. fixed bounded centered real functions \(f_i\);
3. fixed pairwise distinct positive integers \(h_i\); and
4. fixed bounded centered coboundaries \(g_i=(I-U^{h_i})f_i\)

such that

\[
 \lim_m\int_X\prod_iU^{n_i^{(m)}}g_i\,d\mu=K\ne0.   \tag{11.1}
\]

Moreover, for each preassigned \(\eta>0\), set
\[
 \delta=\min\left\{\eta,\frac{|D|}{2(2^r-1)}\right\}
\]
and perform the simultaneous corner selection with tolerance \(\delta\).
The fixed \(h_i\) may then be selected so that in the exact expansion

\[
 K=\lim_m\sum_{S\subseteq[r]}(-1)^{|S|}
  \int_X\prod_iU^{n_i^{(m)}+h_i1_{i\in S}}f_i\,d\mu,             \tag{11.2}
\]

the limiting absolute value of every nonempty-corner term is less than
\(\delta\leq\eta\), while the empty-corner limit is the fixed nonzero
number \(D\).  In particular \(|K|>|D|/2\).  Every corner row in (11.2)
remains pairwise separated.

The theorem is valid for every finite \(r\) at which the least-failure
hypothesis is posed.  It does not prove that such an \(r\) cannot exist.

The missing assertion can be stated exactly:

> No off-diagonal cluster of a single mixing \(\mathbb Z\)-automorphism in
> the proper-product stratum can have a nonzero correlation of fixed
> bounded coboundaries in all roles.

By Theorem 11.1, this assertion would eliminate a least failed order.
Conversely, any least failed order produces precisely such a cluster and
correlation.  Therefore the assertion is equivalent in theorem strength to
the required induction step; it is not a lower-order lemma supplied by
telescoping, spectral zeros, finite capacity, or proper marginals.

A genuinely new continuation would have to derive an off-diagonal
graph-compatibility absent from the parity joining and sparse markers, and
then use it to rule out the isolated mixed derivative without assuming
pointwise-to-Cesaro promotion or weak convergence of the moving composite.

## 12. Self-audit

- **Signs and action convention.**  Equation (0.1) fixes \(B_v\) and \(U\).
  Expanding \(I-U^{h_i}\) gives sign \((-1)^{|S|}\) and pushforward
  \(B_{Mv_S}\), including the full subset.
- **Anchor.**  Distinct positive \(c_i\) make every nonempty \(v_S\)
  nonconstant.  In particular the all-role shift is not diagonal.  Choosing
  equal steps would invalidate (0.6).
- **Every quotient direction, not only axes.**  Lemma 2.1 treats repeated slopes by
  conditioning on one whole level set and uses twofold mixing only after an
  elementary-tensor approximation.
- **Finite simultaneous choice.**  The common \(M\) is a maximum over
  \(2^r-1\) thresholds.  No rate and no uniformity over infinitely many
  directions is claimed.
- **Fixed versus moving tests.**  \(M,h_i,g_i\) are fixed before
  \(m\to\infty\).  Section 5.6 explicitly rejects the illegal moving-scale
  interchange.
- **Separation and signs of times.**  Equation (3.8) handles arbitrary
  signed rows.  No time is assumed to tend to \(+\infty\), and no
  arithmetic-progression restriction is introduced.
- **Order audit.**  Every corner remains order \(r\).  Equation (5.6) is
  only a scalar lower-order limit and is never promoted to weak convergence
  of \(H_m\).
- **Ordinary versus averaged convergence.**  Equations (4.5), (4.6), and
  (5.3) are labeled Cesaro statements and are not used pointwise.
- **Stress-model scope.**  The parity object is an actual invariant
  self-joining of a mixing Bernoulli shift but is not claimed to be an
  off-diagonal limit.  The sparse array and finite cycle are not claimed to
  be mixing-system counterexamples.  The Gaussian example audits spectral
  reasoning only.
- **No hidden all-orders conclusion.**  Theorem 11.1 is a necessary
  consequence of a least failure.  Its final exclusion is explicitly
  unproved and classified as equivalent in theorem strength to that
  least-order step.

## 13. Mechanical verification

`verify_r657_bounded_coboundary_descent.py` checks:

1. quotient canonicalization and every nonempty-corner direction;
2. distinctness of all \(2^r\) subset sums for the chosen \(c_i\);
3. the signs in (3.4) and the delta/parity value in (6.8);
4. the exact multidimensional box identity (4.4) and one-role identity
   (4.6), including a dedicated \(105\)-parameter/\(81\)-point repeated
   quotient ledger;
5. the closed integer cycle (5.8)--(5.10);
6. hard and soft parity exponent ledgers;
7. preservation of separation for signed, superlacunary rows;
8. a sparse fixed-direction marker with persistent derivative spikes;
9. exact finite-cycle coboundary solutions and proper parity faces;
10. a primitive length-\(31\) LFSR circuit and its proper-face error; and
11. the finite support/difference calculation underlying (8.5)--(8.6).

The checker is deterministic and uses exact integer or rational arithmetic.
