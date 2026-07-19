# R-646: gap-lattice capacity as an independent mechanism

## Status in one paragraph

I tested three mechanisms which are mathematically incompatible with the
chart/joining routes in the mechanism map: external-field curvature of the
log-partition function, bounded cohomology of the ordered configuration
chamber, and discrete potential theory on the lattice of adjacent gaps.  The
first two have exact elementary obstructions.  The third gives a clean,
fully quantified all-order implication from a subcritical gap-gradient
bound, and it treats arbitrary signed separated tuples after passing to an
ordering chamber.  Aggressive audit, however, shows that the required energy
bound is not a consequence of qualitative mixing and is not even necessary
for multiple mixing: a bounded observable in an all-orders-mixing Gaussian
shift has infinite gap-gradient energy for every subcritical exponent at
each prescribed order.  In the
critical two-dimensional chamber, finite quadratic energy would not suffice
anyway, because logarithmic capacitary tents have summable energy and unit
spikes escaping to the corner.  Thus the strongest proved result here is a
new conditional Sobolev/capacity criterion plus two sharp no-go models, not a
proof of Rokhlin's implication.  The only unrefuted residue is a
source-specific high-level capacity charge; its natural thresholded form is
equivalent to the desired mixing conclusion, while quantitative global
forms are strictly stronger and false in benign all-orders-mixing systems.

## 1. Full-scope formulation in ordered gap chambers

Let \(T\) be an invertible probability-preserving transformation and write
\(U f=f\circ T\).  For bounded random variables \(Y_0,\ldots,Y_{r-1}\), put

\[
 \kappa(Y_0,\ldots,Y_{r-1})
 =\sum_{\mathcal P\in\Pi_r}
   (|\mathcal P|-1)!(-1)^{|\mathcal P|-1}
   \prod_{B\in\mathcal P}\mathbb E\prod_{i\in B}Y_i .                 \tag{1.1}
\]

Fix a chronological permutation \(\pi\) of \(\{0,\ldots,r-1\}\).  For
\(d=r-1\), positive adjacent gaps \(g=(g_1,\ldots,g_d)\), and
\(s_0=0\), \(s_k=g_1+\cdots+g_k\), define the ordered top cumulant

\[
 K_{\pi,f}(g)=
 \kappa\big(U^{s_0}f_{\pi(0)},U^{s_1}f_{\pi(1)},\ldots,
             U^{s_d}f_{\pi(d)}\big).                                 \tag{1.2}
\]

This loses none of the signed problem.  If
\((n_0^{(m)},\ldots,n_{r-1}^{(m)})\) is any signed integer row with

\[
 \operatorname{sep}(n^{(m)})=
 \min_{i\ne j}|n_i^{(m)}-n_j^{(m)}|\longrightarrow\infty,             \tag{1.3}
\]

then a subsequence has one fixed chronological permutation.  A common
translation makes the earliest time zero, and all its adjacent gaps satisfy
\(\min_j g_j^{(m)}\geq\operatorname{sep}(n^{(m)})\to\infty\).

Two elementary facts make cumulants the correct object here.

**Lemma 1.1 (coordinate-face cluster decay).**  Suppose \(T\) is mixing and
\(\|f_i\|_\infty\leq1\).  For each fixed choice of all gaps except \(g_j\),

\[
 K_{\pi,f}(g_1,\ldots,g_j,\ldots,g_d)\longrightarrow0
 \quad(g_j\to\infty).                                                  \tag{1.4}
\]

More quantitatively, split the roles at the \(j\)-th gap.  If, for every
subcollection \(S\subseteq\{0,\ldots,d\}\), its moment differs by at most
\(\epsilon\) from the product of the left and right subcollection moments,
then

\[
 |K_{\pi,f}(g)|\leq D_r\epsilon,
 \qquad D_r:=\sum_{k=1}^r {r\brace k}k!,                               \tag{1.5}
\]

where \({r\brace k}\) is a Stirling number of the second kind.

*Proof.*  With all internal gaps fixed, every left subproduct and every
right subproduct is one fixed bounded function.  Mixing factors their moment
as \(g_j\to\infty\).  Under exact factorization, a cumulant containing
variables from two independent nonempty groups is zero.  In (1.1), replacing
each moment by its factored value changes a product indexed by a partition
with \(k\) blocks by at most \(k\epsilon\).  Its coefficient has magnitude
\((k-1)!\), giving (1.5).  \(\square\)

**Lemma 1.2 (induction really reaches the top cumulant).**  Assume mixing of
orders \(<r\).  Along a row satisfying (1.3), after centering every \(f_i\),

\[
 \int\prod_{i=0}^{r-1}U^{n_i^{(m)}}f_i\,d\mu
       -K_{\pi,f}(g^{(m)})\longrightarrow0.                            \tag{1.6}
\]

Indeed, every non-one-block term in (1.1) is a product of moments involving
proper subsets of the roles, and each such moment tends to the product of
the individual means, hence to zero.  Thus controlling (1.2) at the corner
of every ordered chamber is a genuine induction at all finite orders, not a
positive-time-only or fixed-arity reduction.

## 2. Three incompatible candidate mechanisms

### 2.1 External-field curvature: exact identity, wrong localization

For a limiting law \(\lambda\) of the \(r\) roles, set

\[
 \Psi(t)=\log\int\exp\!\left(\sum_{i=0}^{r-1}t_i x_i\right)d\lambda(x).
                                                                            \tag{2.1}
\]

If every proper marginal is product, the first non-product derivative at the
origin can be the full derivative
\(\partial_0\cdots\partial_{r-1}\Psi(0)\).  One might tilt roles
\(2,\ldots,r-1\) and try to reveal it as a covariance of roles 0 and 1.
This is an exact information-geometric order lowering only syntactically:
the tilted density still reads every omitted role at its moving site.

The sharp falsification model is the parity law

\[
 \lambda_\rho(x)=2^{-r}\left(1+\rho\prod_{i=0}^{r-1}x_i\right),
 \qquad x_i\in\{-1,1\},\quad |\rho|\leq1.                              \tag{2.2}
\]

All proper marginals are product.  After applying fields \(s_i\) only to
roles \(i\geq2\), the exact tilted pair covariance is

\[
 \operatorname{Cov}_{s}(X_0,X_1)
   =\rho\prod_{i=2}^{r-1}\tanh s_i.                                    \tag{2.3}
\]

It vanishes when even one of the other roles is not tilted.  Consequently
the apparent pair witness is still a full-role reader.  This candidate is
discarded; using (2.3) as an endpoint would merely rename the missing role
deletion.

### 2.2 Bounded cohomology of the configuration chamber: contractible object,
no cocycle

The ordered gap chamber is contractible, and \(\mathbb Z\) has
cohomological dimension one.  If \(K_{\pi,f}\) were a bounded bar cocycle,
a contracting homotopy would turn a top obstruction into a lower cochain.
Stationary cumulants, however, obey cluster identities but not the bar
cocycle identity.

This fails already in a primitive two-state Markov chain.  Let \(f\) be its
centered nonconstant eigenfunction,
\(\mathbb E(f\circ T^n\mid X_0)=\lambda^n f(X_0)\), with
\(0<|\lambda|<1\).  Since the state space has two points, write
\(f^2=v+af\), where \(v>0\), and choose an asymmetric chain so \(a\ne0\).
For positive gaps \(p,q\),

\[
 C(p,q)=\mathbb E[f_0f_pf_{p+q}]=av\lambda^{p+q}.                       \tag{2.4}
\]

For the trivial-coefficient bar differential,

\[
 (\delta C)(p,q,s)
 =C(q,s)-C(p+q,s)+C(p,q+s)-C(p,q)
 =av\big(\lambda^{q+s}-\lambda^{p+q}\big),                            \tag{2.5}
\]

which is nonzero whenever, for example, \(p\ne s\).  There is no cocycle to
contract.  Adding a correction which forces (2.5) to vanish would itself be
a new full-order correlation identity.  This candidate is discarded.

### 2.3 Selected mechanism: subcritical capacity on the gap lattice

This route treats \(K_{\pi,f}\) as a function on \(\mathbb N^d\).  The
cluster limits (1.4) are boundary data, while a persistent bad row is a
sequence of fixed-height interior spikes escaping to the corner.  A
subcritical Sobolev energy makes points have positive capacity and rules out
such spikes.

For \(1\leq p<d\), let

\[
 \mathcal E_p(H)=
 \sum_{x\in\mathbb Z^d}\sum_{j=1}^d
       |H(x+e_j)-H(x)|^p.                                               \tag{2.6}
\]

Write \(D^{1,p}_0(\mathbb Z^d)\) for the completion of finitely supported
functions in this seminorm (with its canonical Sobolev representative).

**Lemma 2.1 (fully quantified capacity bound).**  Put
\(q=dp/(d-p)\).  There is a constant \(S_{d,p}<\infty\) such that every
\(H\in D^{1,p}_0(\mathbb Z^d)\) satisfies

\[
 \|H\|_{\ell^q}\leq S_{d,p}\mathcal E_p(H)^{1/p}.                     \tag{2.7}
\]

In particular, for any distinct points \(v_1,\ldots,v_N\),

\[
 \#\{m:|H(v_m)|\geq\rho\}
 \leq S_{d,p}^{q}\mathcal E_p(H)^{d/(d-p)}\rho^{-q}.                  \tag{2.8}
\]

For the quadratic case \(d\geq3,p=2\), this reads

\[
 \#\{m:|H(v_m)|\geq\rho\}
 \leq S_{d,2}^{2d/(d-2)}
       \mathcal E_2(H)^{d/(d-2)}\rho^{-2d/(d-2)}.                     \tag{2.9}
\]

*Proof.*  The discrete Sobolev inequality proves (2.7) first for finitely
supported functions and then by completion.  If \(N_\rho\) points have
modulus at least \(\rho\), then
\(N_\rho\rho^q\leq\|H\|_q^q\).  Apply (2.7) and note
\(q/p=d/(d-p)\).  \(\square\)

The exact dynamical derivative is also transparent.  Incrementing the
\(j\)-th adjacent gap translates the entire suffix of the ordered cluster by
one:

\[
 \Delta_jK_{\pi,f}(g)=
 \kappa\big(Y_0,\ldots,Y_{j-1},UY_j,\ldots,UY_d\big)
 -\kappa(Y_0,\ldots,Y_d),qquad 1\leq j\leq d,                         \tag{2.10}
\]

where the notation in the first term means that all suffix times, not the
underlying point, are increased by one.  Expanding (1.1) or telescoping the
suffix products gives an exact finite sum of correlations with a single
discrete derivative inserted at one suffix role.  Formula (2.10) is the
potential-theoretic place where scalar provenance would have to create an
energy budget.

**Conditional all-order theorem 2.2.**  Let \(T\) be mixing.  Suppose that
for every \(r\geq3\), every chronological permutation \(\pi\), and every
bounded centered tuple \(f\), there exist an exponent
\(p=p(r,\pi,f)\in[1,r-1)\), an integer
\(N=N(r,\pi,f)\geq1\), and
\(H=H_{r,\pi,f}\in D^{1,p}_0(\mathbb Z^{r-1})\) such that

\[
 H(g)=K_{\pi,f}(g)
 \quad\text{whenever }g\in\mathbb N^{r-1},\ \min_jg_j\geq N.          \tag{2.11}
\]

Then \(T\) is mixing of all finite orders along arbitrary signed
pairwise-separated tuples.

*Proof.*  Induct on \(r\).  Lemma 2.1 makes \(H(v_m)\to0\) along every
sequence of distinct corner points, hence (2.11) makes the top cumulant tend
to zero.  Lemma 1.2 turns this into order-\(r\) mixing.  The ordering reduction
following (1.3) covers every signed row.  \(\square\)

The theorem is a real all-order mechanism, but (2.11) is a new regularity
assertion, not something supplied by qualitative mixing.  Sections 3 and 4
show exactly how it fails.

## 3. Critical planar obstruction: finite quadratic energy is insufficient

Triple mixing corresponds to \(d=2\), the recurrent critical dimension for
quadratic capacity.  Define, for an integer \(R\geq3\),

\[
 b_R(x)=
 \begin{cases}
 1,&\|x\|_\infty\leq1,\\
 \displaystyle\frac{\log(R/\|x\|_\infty)}{\log R},
      &1<\|x\|_\infty<R,\\
 0,&\|x\|_\infty\geq R.
 \end{cases}                                                           \tag{3.1}
\]

There are \(8s+4\) unoriented nearest-neighbor edges crossing from the
\(\ell^\infty\)-square of radius \(s\) to that of radius \(s+1\), and

\[
 \log(1+1/s)\leq1/s.
\]

Consequently the exact shell ledger gives

\[
 \mathcal E_2(b_R)
 =\sum_{s=1}^{R-1}(8s+4)
       \left(\frac{\log(1+1/s)}{\log R}\right)^2
 \leq \frac{12H_{R-1}}{(\log R)^2}
 \leq\frac{24}{\log R}.                                                \tag{3.2}
\]

Choose \(R_m=\lceil e^{2^m}\rceil\), choose
\(L_m=R_m^3\) (enlarging the first few values if necessary), and set
\(v_m=(L_m,3L_m)\).  The squares
\(v_m+[-R_m,R_m]^2\) are disjoint and lie in the positive chamber.  Thus

\[
 H(x)=\sum_{m\geq1}b_{R_m}(x-v_m)                                      \tag{3.3}
\]

is a chosen bounded pointwise representative with finite classical
Dirichlet energy and obeys

\[
 \mathcal E_2(H)\leq24\sum_m2^{-m}<\infty,
 \qquad H(v_m)=1.                                                       \tag{3.4}
\]

If \(H_M=\sum_{m\leq M}b_{R_m}(\cdot-v_m)\), then every \(H_M\) is finitely
supported and
\(\mathcal E_2(H-H_M)\leq24\sum_{m>M}2^{-m}\to0\).  This is the precise
finite-support gradient approximation being used.  Point evaluation is not
continuous in the critical homogeneous space \(D^{1,2}(\mathbb Z^2)\), so
the assertion \(H(v_m)=1\) refers to the displayed pointwise representative,
not to an intrinsic value of an abstract energy-equivalence class.

Every fixed horizontal or vertical line meets only finitely many supports,
so \(H\) also has the separate coordinate-face decay (1.4).  At a spike
center the chronological sites are \(0,L_m,4L_m\), whose three pairwise
separations \(L_m,3L_m,4L_m\) tend to infinity.  Therefore finite
quadratic energy, even together with separate Rajchman-type face limits and
zero-boundary energy approximation, does not settle the triple case.

A planar replacement would have to charge a logarithmic transition by a
fixed amount.  For example, a weighted estimate of the schematic form

\[
 \sum_{x,j}(\log(2+\|x\|))^{1+\epsilon}
       |\Delta_jK(x)|^2<\infty                                         \tag{3.5}
\]

puts the associated weighted network on the transient side and defeats
(3.3) when the tents remain inside the collision-free chamber.  This is a
**planar logarithmic/Carleson input**, distinct from unweighted finite
energy.  It is strictly stronger than multiple mixing, has no derivation
from qualitative mixing, and is also defeated by the slow Gaussian model in
the next section.  A thresholded version applied only to
\((|K|-\rho/2)_+\) is circular: for subcritical \(p\), on a discrete
chamber it belongs to \(D^{1,p}_0\) for each \(\rho>0\) exactly when
\(K\in c_0\).  Under the lower-order induction hypotheses, this is
equivalent to the desired corner limit, as detailed in Section 6.

## 4. Mandatory dynamic audit: even all-order mixing gives infinite energy

This section rules out the possibility that qualitative twofold mixing
silently supplies any of the existential subcritical exponents allowed in
Theorem 2.2.  The counterexample works for every \(d\geq2\).

Fix \(r=d+1\geq3\) and choose one exponent

\[
 0<\alpha\leq\frac1r.                                                   \tag{4.0}
\]

The sequence

\[
 \rho(n)=(1+|n|)^{-\alpha}\cos(\pi n/2)                                \tag{4.1}
\]

is positive definite.  Indeed,

\[
 (1+|n|)^{-\alpha}
 =\frac1{\Gamma(\alpha)}\int_0^\infty
        t^{\alpha-1}e^{-t}e^{-t|n|}\,dt,                               \tag{4.2}
\]

and \(e^{-t|n|}\) is positive definite; multiplication by
\(\cos(\pi n/2)\) corresponds to convolution with the two-point spectral
measure at frequencies \(\pm\pi/2\).  Let \((X_n)_{n\in\mathbb Z}\) be the
stationary standard Gaussian process with covariance (4.1).  Since
\(\rho(n)\to0\), its shift is mixing.  Gaussian block laws show directly
that it is mixing of every finite order.

Use the bounded centered observable

\[
 \phi_t(x)=\cos(tx)-e^{-t^2/2},\qquad t\ne0.                            \tag{4.3}
\]

Its Hermite expansion begins

\[
 \phi_t(x)=-\frac{t^2e^{-t^2/2}}2H_2(x)+\text{higher even chaoses}.      \tag{4.4}
\]

Let \(K_r(g)\) be the cumulant (1.2) with every \(f_i=\phi_t(X_0)\).  Take
all gaps \(g_j\) even and in \([R,2R]\).  If \(s_i\) are the cumulative
times, replacing \(X_{s_i}\) by \((-1)^{s_i/2}X_{s_i}\) leaves (4.3)
unchanged and turns every off-diagonal covariance into the positive number
\((1+|s_i-s_j|)^{-\alpha}\), comparable to \(R^{-\alpha}\).

The connected Wick expansion of the cumulant is analytic in the
off-diagonal covariances.  Because (4.3) has only even nonconstant chaoses,
the lowest connected diagrams put degree two at every vertex.  They are the
connected \(r\)-cycles and have total covariance degree \(r\).  Their common
coefficient is nonzero by (4.4), all their terms have the same sign after the
above sign change, and every remaining connected diagram has at least
\(r+1\) edges.  Hence there are constants \(c_{r,t,\alpha}>0\) and \(R_0\)
such that

\[
 |K_r(g)|\geq c_{r,t,\alpha}R^{-\alpha r}
 \quad\text{for every even }g\in[R,2R]^d,\ R\geq R_0.                 \tag{4.5}
\]

Here is a direct uniform justification of the dominance assertion, avoiding
any pointwise use of a formal chaos series.  For a nonempty set of roles
\(B\), the Gaussian formula gives

\[
 \mathbb E\prod_{i\in B}\cos(tX_i)
 =2^{-|B|}\sum_{\varepsilon\in\{-1,1\}^{B}}
   \exp\!\left[-\frac{t^2}{2}
     \left(|B|+2\sum_{i<j\in B}\varepsilon_i\varepsilon_j\rho_{ij}
     \right)\right].                                                   \tag{4.5a}
\]

Substitution in the finite partition formula (1.1) makes the cumulant a
real-analytic function of the finitely many \(\rho_{ij}\) on a fixed
neighborhood of zero.  Averaging the signs in (4.5a) kills every multigraph
monomial having odd degree at some vertex; the cumulant partition sum kills
every disconnected multigraph.  A connected even-degree multigraph on
\(r\geq3\) labeled vertices has at least \(r\) edges, and equality forces a
spanning cycle.  If \(\mathcal C_r\) is the finite set of undirected
spanning cycles, the degree-\(r\) Taylor polynomial is exactly

\[
 (-t^2)^r e^{-rt^2/2}
 \sum_{C\in\mathcal C_r}\prod_{\{i,j\}\in E(C)}\rho_{ij}.              \tag{4.5b}
\]

Indeed, a connected graph can occur only in the one-block moment, and the
coefficient of a cycle, with every edge used once, is
\((-t^2)^re^{-rt^2/2}\).  Thus no partition coefficient can cancel a cycle,
and after the sign change all cycle monomials have the same sign.
Throughout the entire even box, every transformed covariance lies between
\(c_{d,\alpha}R^{-\alpha}\) and
\(C_{d,\alpha}R^{-\alpha}\).  Taylor's theorem on one fixed covariance
polydisc bounds the remainder uniformly by
\(C_{r,t,d,\alpha}R^{-\alpha(r+1)}\).  This is at most half of the cycle
lower bound after increasing one \(R_0\), proving (4.5) simultaneously on
the whole box.

Now increment one gap \(g_j\) by one.  All suffix times move by one relative
to all prefix times.  Every cross-cut distance becomes odd, so (4.1) makes
every cross-cut Gaussian covariance exactly zero.  The prefix and suffix
Gaussian vectors are independent.  A cumulant containing variables from
both independent groups vanishes, and therefore

\[
 K_r(g+e_j)=0                                                          \tag{4.6}
\]

at every even grid point used in (4.5).

There are at least \(c_dR^d\) such even grid points in a block, and the
positively oriented edges \((g,g+e_j)\) in (4.6) are distinct.  Taking
\(R=4^k\) makes the boxes \([R,2R]^d\) disjoint, so no edge is counted twice.
Fix any tail cutoff \(N\), and let \(H:\mathbb Z^d\to\mathbb C\) agree
with \(K_r\) whenever \(\min_jg_j\geq N\).  All sufficiently large boxes
and their odd-cut endpoints lie in that tail.  Hence, for every fixed finite
\(p\geq1\), (4.5)--(4.6) give the extension-independent lower bound

\[
 \mathcal E_p(H)
 \geq c'_{r,t,\alpha,p}\sum_{\substack{R=4^k\\R\geq R_1(N)}}
             R^{d-\alpha rp}.                                          \tag{4.7}
\]

The series diverges whenever \(\alpha rp\leq d\); at equality every block
already contributes a fixed positive amount.  With the single choice
(4.0), \(\alpha rp\leq p<d\) for **every** \(1\leq p<d\).  Hence one and the
same bounded cumulant array at the prescribed order lies in none of the
subcritical spaces admitted by (2.11).  Nevertheless the underlying
Gaussian shift mixes of all orders and \(K_r(g)\to0\) as
\(\min_jg_j\to\infty\).

This proves the requested strength classification:

* qualitative twofold mixing does not imply finite \(p\)-gap energy for any
  subcritical \(1\leq p<d\), even for bounded readers and even when the same
  system is already all-orders mixing;
* for \(d\geq3\), a tail extension in
  \(D^{1,2}_0(\mathbb Z^d)\) is sufficient by (2.9); bare finite quadratic
  energy without this zero-boundary extension is not what (2.9) asserts.
  Any such subcritical extension hypothesis is strictly stronger than the
  order-\(r\) conclusion and false as a universal hypothesis;
* for \(d=2\), finite quadratic energy is neither implied by mixing, by
  (4.7), nor sufficient for corner decay, by (3.3);
* a planar logarithmic/Carleson strengthening such as (3.5) is a separate,
  still stronger input, not a repair derived from qualitative mixing.

## 5. Further exact adversarial models

### 5.1 A line-Sidon spike array

Let \(d\geq2\), let \(Q_m=10^{2^m}\), and

\[
 A(g_1,\ldots,g_d)=
 \mathbf 1_{\{(g_1,\ldots,g_d)=(Q_m,2Q_m,\ldots,dQ_m)
                   \text{ for some }m\}}.                             \tag{5.1}
\]

Every axis-parallel line contains at most one nonzero value.  Each
one-dimensional slice is therefore the Fourier coefficient sequence of an
absolutely continuous complex measure with \(L^1\)-norm at most one: a
nonzero slice uses a single character times Haar measure, while a zero slice
uses the zero measure.  The bound is uniform over all slices.  All coordinate
face limits hold, but \(A\) has unit spikes at a fully separated corner row.
This refutes any capacity argument which uses only separate Rajchman
regularity or separate harmonic extensions.  Its infinite energy shows
precisely what a genuine joint energy input would have to detect.

### 5.2 An exact Bernoulli sparse-correlation compiler

The following benign model shows that even subcritical \(p<2\) gradient
summability in the planar chamber is too strong.  On a Bernoulli shift take
independent Rademacher lanes \((A_k),(B_k)\) and an independent standard
Gaussian lane \((Z_k)\), with the coordinate convention
\(U^nA_0=A_n\), and likewise for \(B,Z\).  Let \(L_m=10^m\), choose
\(w_m=m^{-\beta}\) with

\[
 \frac12<\beta\leq\frac1p,\qquad 1\leq p<2,                            \tag{5.2}
\]

and set

\[
 \eta_m=A_{-3L_m}B_{-2L_m},\quad
 S=\sum_mw_m\eta_m,\quad
 f_0=A_0,\quad f_1=B_0,\quad f_2=\tanh(Z_0+S).                         \tag{5.3}
\]

The series converges in \(L^2\) and almost surely, and \(f_2\) is bounded
and centered.  Direct Walsh orthogonality gives the exact adjacent-gap
array

\[
 \mathbb E\big[f_0\,U^{g_1}f_1\,U^{g_1+g_2}f_2\big]
 =\begin{cases}
 c_m,&(g_1,g_2)=(L_m,2L_m),\\
 0,&\text{otherwise},
\end{cases}                                                           \tag{5.4}
\]

where

\[
 c_m=\mathbb E\big[\eta_m\tanh(Z_0+S)\big].                            \tag{5.5}
\]

Indeed, with \(n=g_1+g_2\), the shifted variables read
\(U^n\eta_k=A_{n-3L_k}B_{n-2L_k}\).  In the Walsh expansion of the bounded
function \(U^nf_2\), a monomial can pair with the two external signs
\(A_0B_{g_1}\) only if it consists of one \(U^n\eta_k\): distinct \(k\)'s
use distinct coordinates in each lane, so any larger subset leaves an
unpaired sign.  The two matching equations are
\(n-3L_k=0\) and \(n-2L_k=g_1\), hence
\((g_1,g_2)=(L_k,2L_k)\).  This also rules out all additive-collision
supports, not just single-coordinate coincidences.

For completeness, let
\(V=1+\sum_mw_m^2\) and \(R=\sqrt{2V}\).  With
\(W_m=Z_0+\sum_{k\ne m}w_k\eta_k\), Chebyshev and the mean-value theorem
give, for \(w_m\leq1\),

\[
 \begin{aligned}
 c_m
 &=\frac12\mathbb E[\tanh(W_m+w_m)-\tanh(W_m-w_m)]\\
 &\geq \frac12\operatorname{sech}^2(R+1)w_m=:c_*w_m,                 \tag{5.6}
 \end{aligned}
\]

while \(c_m\leq w_m\).  Thus \(c_m\to0\), as multiple mixing requires,
but the isolated spikes and (5.2) imply

\[
 \sum_{g\in\mathbb N^2}\sum_{j=1}^2|\Delta_jK_3(g)|^p
 \geq\sum_mc_m^p=\infty.                                              \tag{5.7}
\]

Deleting finitely many initial spikes does not change the divergence, and
each outgoing edge of every remaining spike stays in the deep chamber.
Thus (5.7) also excludes every finite-energy whole-lattice extension which
agrees with this array beyond a tail cutoff, exactly as required in (2.11).

This is an exact all-orders-mixing, bounded-reader falsification of every
fixed subcritical planar \(p\)-energy hypothesis.  It also distinguishes the
capacity route from a hidden claim that pairwise-independent limiting
joinings must be product: the finite-row laws here are ordinary Bernoulli
laws and the correlations correctly tend to zero.

## 6. The strongest possible residue and its exact strength

After the audits, the only version of the capacity idea not explicitly
false is a **one-source high-level capacity-charge theorem**.  A useful form
would say that if a cumulant array from one fixed mixing generator has
infinitely many corner points with \(|K(v_m)|\geq\rho\), then scalar
provenance forces either

1. a subcritical-capacity charge bounded below at infinitely many disjoint
   locations, with a globally finite source budget; or
2. in the planar case, a logarithmically weighted charge which rules out the
   tent construction (3.3).

No such source budget was proved.  The unweighted global version is false by
(4.7).  The weighted global version is stronger still.  If one truncates at
height \(\rho\) to avoid slow-rate examples, the assertion

\[
 (|K|-\rho/2)_+\in D^{1,p}_0\quad\text{for every }\rho>0               \tag{6.1}
\]

is, for \(p<d\), equivalent on the discrete chamber to \(K\in c_0\):
Sobolev proves the forward implication, while \(K\in c_0\) makes every
truncation finitely supported.  At an order-\(r\) induction stage, lower-order
mixing supplies the missing boundary clusters: from any sequence escaping
finite subsets, pass to a subsequence on which each adjacent gap is either
fixed or tends to infinity.  If all tend to infinity, use the desired
corner limit.  Otherwise group each run of roles joined by fixed gaps; this
gives fewer than \(r\) moving blocks with fixed internal readers, which
lower-order mixing factors.  Hence at that stage \(K\in c_0\) is equivalent
to the desired corner limit, although it would be stronger for an arbitrary
array without the induction hypotheses.  Thus (6.1) is exactly
target-strength here, not a new intermediate lemma.  A fixed-radius
anti-tent inequality would be a uniform mixing modulus in disguise.  A
coordinate-resampling/Stein kernel which supplies the charge would be the
simultaneous-complement mechanism in disguise.  These variants are
therefore eliminated rather than claimed as progress.

## 7. Final ledger

**Strongest fully proved lemma.**  Lemma 2.1 and Conditional Theorem 2.2:
a finite subcritical \(p\)-energy extension of every ordered top-cumulant
tail forces all finite mixing orders, with the explicit spike count (2.8),
for arbitrary signed pairwise-separated rows by a genuine induction.

**Strongest proved negative statement.**  The bounded Gaussian construction
(4.0)--(4.7) is all-orders mixing but, at every prescribed order
\(r=d+1\geq3\), one fixed choice \(0<\alpha\leq1/r\) has infinite
\(p\)-gap energy simultaneously for every \(1\leq p<d\).  Thus qualitative
twofold mixing supplies none of the proposed subcritical global energy
inputs.  Independently, (3.1)--(3.4) shows that planar finite quadratic
energy would not suffice.

**Exact unresolved step.**  A provenance-specific, fixed-height capacity
charge which excludes both line-Sidon spikes and logarithmic tents without
asserting the thresholded energy condition (6.1).  Its natural global
energy and log-Carleson formulations are strictly stronger than the target
and false in all-orders-mixing systems; its thresholded formulation is
equivalent to the target.  No intermediate-strength formulation survived
the audit.

**Conclusion.**  Gap-lattice potential theory is genuinely different from
pairwise-independent-joining rigidity, uniform conditional deletion, and
SC.  It gives a sharp geometric explanation of why order three is critical,
but it does not currently furnish a viable proof route.  The Gaussian and
Bernoulli stresses should be retained as falsification tests for any future
Sobolev, Besov, Carleson, or gap-gradient proposal.

The companion checker `verify_r646_capacity.py` performs finite Toeplitz PSD,
odd-cut, small-order cosine-cumulant, cycle-scaling, and logarithmic-tent
checks.  It is only a finite arithmetic sanity check; the Laplace-mixture,
analytic remainder, and divergence arguments above are the proofs.
