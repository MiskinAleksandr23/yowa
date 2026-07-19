# R-645 — Multiwindow conjugate tails and the anchored-core wall

**Status.**  Completed independent audit.  Starting from the single
residual product chart of R-635, one can place any fixed finite signed time
configuration in arbitrarily many mutually remote good windows.  After
pulling every window back to the same anchor, all original relative readers
are simultaneously approximately fixed by the moving families

\[
 F_{i,c}:=U^{-c}E_iU^c.                               \tag{0.1}
\]

This is an exact and useful strengthening of the one-window ledger, but it
does not put the anchored readers in the fixed scalar core
\(\bigcap_i\operatorname {ran}E_i=\mathbb C1\).  The absolute locations
\(c\) move; the internal time differences do not.  Finite tail products,
alternating projections, shared-source resampling, and mixing between the
starts all preserve this distinction.

The obstruction is quantitative as well as logical.  The finite-head tail
expectations

\[
 P_p:=E_1E_2\cdots E_p                               \tag{0.2}
\]

converge strongly to the scalar expectation, but never in operator norm on
the centered space.  The vector to which strong convergence would have to
be applied is \(U^{c(p)}f\), chosen only after the head depth \(p\); a
Bernoulli typewriter makes it an exact fixed vector of \(P_p\).  Likewise,
families of conditional expectations can have scalar common range and
arbitrarily small mutual angle.  Alternating products contract only after a
location-dependent number of steps, while the residual-window accuracy and
location were selected using a contraction length fixed earlier.

A diagonal choice of longer windows, larger deletion heads, and smaller
errors does have one exact limit: it produces the R-641 hyperorbit copy

\[
 a\longmapsto[U^{c_\ell}a]_{\mathcal U}             \tag{0.3}
\]

inside the common deletion core of an ultrapower.  Mixing makes this copy
orthogonal to the diagonal centered algebra.  It does not return an
anchored standard reader to the standard scalar core; scalar intersection
is not preserved by ultrapowers.

Thus the multiwindow construction yields a nonstandard common core, not a
rate-free scalarization.  A uniform spectral-gap/angle estimate, an
orbit-uniform tail estimate, or a stationary ergodic Markov kernel commuting
with \(U\) and retaining the window invariance would close the argument.
Each is classified below as theorem-strength.  None follows from twofold
mixing or from the residual finite-window quantifiers.

---

## 0. Setup and verdict

Let \((X,\mathcal B,\mu,T)\) be an invertible mixing automorphism of a
standard atomless probability space and use the Koopman convention

\[
 Uf=f\circ T^{-1}.                                    \tag{0.4}
\]

Fix a product chart from the residual set constructed in R-635.  Its
coordinate-deletion conditional expectations are

\[
 E_i=E(\,\cdot\mid\mathcal A_i),
 \qquad
 \mathcal A_i=\sigma(\xi_j:j\ne i).                  \tag{0.5}
\]

They are commuting self-adjoint Markov projections and satisfy

\[
 \bigcap_{i\ge1}\operatorname {ran}E_i=\mathbb C1.    \tag{0.6}
\]

Let \(P_0f=\tau(f)1\), where \(\tau(f)=\int f\,d\mu\).  The exact R-635
residual statement, written for the countable dense Boolean-algebra family
of finite partitions \(\mathscr Q\), is

\[
 \begin{aligned}
 &\forall\mathcal Q\in\mathscr Q\ \forall p,m,L,M_0\in\mathbb N_{\ge1}
 \ \exists W\ge M_0\ \forall i\le p\ \forall 0\le u\le L:\\
 &\hspace{42mm}
 H(U^{W+u}\mathcal Q\mid\mathcal A_i)<1/m.
 \end{aligned}                                       \tag{0.7}
\]

The start \(W\) is chosen after \(p,m,L,M_0\).  Formula (0.7) has no
eventual tail and no bound on how large \(W\) must be.

The audit proves the following exact conclusions.

1. For every fixed finite signed shape, finite family of \(L^2\) readers,
   deletion head \(p\), accuracy \(\delta\), number of windows \(q\),
   and requested separation \(R\), there are \(q\) common translations
   satisfying (0.1) simultaneously.  Section 1 gives all quantifiers.
2. Common translation changes absolute locations but leaves every time
   difference and the anchored correlation unchanged.  Mixing between
   starts sees translates of one composite word, not its internal roles.
3. \(P_p\to P_0\) strongly, while
   \(\|P_p-P_0\|_{L^2_0\to L^2_0}=1\) for every \(p\).  Strong convergence
   cannot be evaluated uniformly on the moving vectors \(U^{c(p)}f\).
4. Scalar common fixed space is qualitative.  Turning approximate
   invariance under many projections into distance from constants requires
   a spectral gap, a Friedrichs-angle bound, or an equivalent linear
   regularity estimate.  Explicit conditional-expectation models make all
   such constants arbitrarily bad.
5. Repeated shared-source resampling retains the correct coupling identity,
   but it resamples different transported coordinates at different
   windows.  Without a contraction estimate its alternating chain stays
   close to the same nonconstant reader.
6. Twofold mixing permits far starts for which the average of centered
   composite words is small.  It does not make any individual word small,
   and multiplying many start-copies would invoke the multiple-mixing
   conclusion being sought.
7. Diagonalizing (0.7) constructs the full hyperorbit copy (0.3) in an
   ultrapower common core.  This is a valid surviving step and the natural
   limit of the construction, but it is diagnostic rather than closing.
8. Bernoulli time/lane charts, a commuting ergodic Markov mixture,
   typewriter supports, stationary paired keys, zero-entropy names, and the
   R-641 core all realize the claimed boundary exactly.

No unrestricted multiple-mixing conclusion is drawn.

---

## 1. Exact multiwindow placement

### 1.1 From conditional entropy to reader energy

We first make the passage from the partition statement (0.7) to fixed
readers quantitative.

**Lemma 1.1 (bounded reader from one finite label).**  Let \(\mathcal Q\)
be a finite partition, let \(f\) be \(\mathcal Q\)-measurable with
\(\|f\|_\infty\le B\), and let \(E_{\mathcal A}\) be conditional
expectation onto a subalgebra \(\mathcal A\).  Then

\[
 \|(I-E_{\mathcal A})f\|_2^2
 \le 2B^2 H(\mathcal Q\mid\mathcal A).               \tag{1.1}
\]

**Proof.**  Conditional on \(\mathcal A\), let \(Y,Y'\) be independent
labels with conditional probabilities \((p_a)_a\).  The conditional
disagreement probability is \(1-\sum_ap_a^2\).  Shannon entropy dominates
collision entropy, and \(-\log x\ge1-x\), so pointwise

\[
 1-\sum_ap_a^2\le-\log\sum_ap_a^2
                 \le-\sum_ap_a\log p_a.              \tag{1.2}
\]

The squared difference of two values of \(f\) is at most \(4B^2\) and is
zero when the labels agree.  On the other hand, conditional iid sampling
gives

\[
 \mathbb E|f(Y)-f(Y')|^2
   =2\,\mathbb E\operatorname {Var}(f\mid\mathcal A)
   =2\|(I-E_{\mathcal A})f\|_2^2.                    \tag{1.3}
\]

Combine (1.2)--(1.3). \(\square\)

For an arbitrary \(f\in L^2\), choose a bounded simple \(g\), measurable
with respect to a partition in the dense Boolean algebra, and use

\[
 \|(I-E_{\mathcal A})f\|_2
 \le\|f-g\|_2+\|(I-E_{\mathcal A})g\|_2.             \tag{1.4}
\]

For finitely many readers, take the join of their simple approximating
partitions; this join is again in the enumerated Boolean-algebra family.

### 1.2 Arbitrary signed shapes in many remote windows

Let

\[
 \mathbf t=(t_0,\ldots,t_{r-1})\in\mathbb Z^r,
 \quad t_-:=\min_jt_j,
 \quad t_+:=\max_jt_j,
 \quad D:=t_+-t_-.                                   \tag{1.5}
\]

No positivity or ordering of the roles is assumed.

**Theorem 1.2 (multiwindow placement, exact quantifiers).**  Fix the
residual chart satisfying (0.7).  Then

\[
 \begin{aligned}
 &\forall r,p,q\ge1\ \forall\mathbf t\in\mathbb Z^r,\\
 &\forall f_0,\ldots,f_{r-1}\in L^2\quad
   \forall\delta>0\ \forall R,M\in\mathbb N_{\ge0},\\
 &\exists c_1<\cdots<c_q\text{ in }\mathbb Z:\\
 &\quad c_1+t_-\ge M,\\
 &\quad c_{\ell+1}+t_--(c_\ell+t_+)\ge R
       \quad(1\le\ell<q),\\
 &\quad \|(I-F_{i,c_\ell})U^{t_j}f_j\|_2<\delta
       \quad(1\le\ell\le q,\ 1\le i\le p,\ 0\le j<r),
 \end{aligned}                                       \tag{1.6}
\]

where \(F_{i,c}=U^{-c}E_iU^c\).

**Proof.**  Approximate the finitely many \(f_j\)'s by bounded simple
\(g_j\)'s with a common finite partition \(\mathcal Q\in\mathscr Q\), so
that \(\|f_j-g_j\|_2<\delta/2\).  Let
\(B=\max_j\|g_j\|_\infty\).  Choose \(m\) so large that
\(\sqrt2B/\sqrt m<\delta/2\).  Apply (0.7) with deletion head \(p\),
window length \(\max\{D,1\}\), and this \(m\).

For the first window take lower cutoff \(\max\{M,1\}\), obtaining
\(W_1\ge\max\{M,1\}\).
After \(W_\ell\) is chosen, apply (0.7) again with lower cutoff

\[
 M_{0,\ell+1}=W_\ell+D+\max\{R,1\}.              \tag{1.7}
\]

to obtain \(W_{\ell+1}\).  Put \(c_\ell=W_\ell-t_-\).  Then
\(c_\ell+t_j=W_\ell+(t_j-t_-)\) lies in the good interval
\([W_\ell,W_\ell+D]\), and (1.7) gives the first two lines of (1.6).
By Lemma 1.1 and unitarity,

\[
 \begin{aligned}
 \|(I-F_{i,c_\ell})U^{t_j}f_j\|_2
 &=\|(I-E_i)U^{c_\ell+t_j}f_j\|_2\\
 &\le\|f_j-g_j\|_2
   +\sqrt{2B^2H(U^{c_\ell+t_j}\mathcal Q\mid\mathcal A_i)}
 <\delta.
 \end{aligned}                                       \tag{1.8}
\]

This proves every quantified clause. \(\square\)

The recursive proof also gives infinitely many starts for fixed
\((p,\delta,\mathbf t,\bar f,R)\).  More generally, one may prescribe
stage-dependent finite values \(p_\ell,q_\ell,L_\ell\) and positive
\(\delta_\ell\), and choose the next start after all data for that stage
are fixed.  The start necessarily depends on those data.

### 1.3 Shared-source Leibniz control for the anchored word

For a conditional expectation \(F\), let \(\rho_F\) be the relatively
independent self-coupling over its range.  For every \(h\in L^2\),

\[
 \int|h(x)-h(y)|^2\,d\rho_F(x,y)
   =2\|(I-F)h\|_2^2.                                 \tag{1.9}
\]

This is the exact shared-source resampling energy used in R-635.

**Lemma 1.3 (conditional-expectation Leibniz inequality).**  For bounded
\(h_0,\ldots,h_{r-1}\),

\[
 \left\|(I-F)\prod_{j<r}h_j\right\|_2
 \le\sum_{j<r}
    \left(\prod_{k\ne j}\|h_k\|_\infty\right)
    \|(I-F)h_j\|_2.                                  \tag{1.10}
\]

**Proof.**  Telescope
\(\prod_jh_j(x)-\prod_jh_j(y)\) one factor at a time under
\(\rho_F\), take the \(L^2(\rho_F)\) norm, and use (1.9) for each factor
and for the product.  The factors \(\sqrt2\) cancel. \(\square\)

In particular, for the anchored composite reader

\[
 Z_{\mathbf t}:=\prod_{j<r}U^{t_j}f_j,               \tag{1.11}
\]

with \(\|f_j\|_\infty\le B_j\), Theorem 1.2 gives

\[
 \|(I-F_{i,c_\ell})Z_{\mathbf t}\|_2
 \le\delta\sum_{j<r}\prod_{k\ne j}B_k.             \tag{1.12}
\]

Thus the same sampled point may legally be used for all roles inside each
window.  What moves with \(\ell\) is the resampling kernel itself.

### 1.4 Absolute locations are not internal gaps

For every common translation \(c\),

\[
 (c+t_j)-(c+t_k)=t_j-t_k,                            \tag{1.13}
\]

and invariance of \(\mu\) gives

\[
 \tau\!\left(\prod_{j<r}U^{c+t_j}f_j\right)
 =\tau(U^cZ_{\mathbf t})
 =\tau(Z_{\mathbf t}).                               \tag{1.14}
\]

The windows in (1.6) can be arbitrarily far from one another while the
row inside each window has exactly the original signed gaps.  Any argument
which treats \(|c_\ell-c_k|\) as an additional gap between roles in
(1.14) changes the expression being studied.

For a sequence of shapes \(\mathbf t^{(m)}\) whose diameter tends to
infinity, (0.7) must first be invoked with
\(L=D_m\), and only then chooses a start \(c_m\).  Twofold mixing gives no
uniform estimate for the resulting moving composite readers
\(Z_{\mathbf t^{(m)}}\).

---

## 2. Finite-head tail expectations and the typewriter escape

### 2.1 What the product tail really proves

Because the product deletions commute,

\[
 P_p=E_1\cdots E_p
   =E\!\left(\,\cdot\mid\sigma(\xi_j:j>p)\right).     \tag{2.1}
\]

The decreasing martingale theorem and (0.6) give

\[
 P_p\longrightarrow P_0\quad\text{strongly on }L^2. \tag{2.2}
\]

This convergence is maximally nonuniform.  If \(g_{p+1}\) is any centered
unit reader of coordinate \(\xi_{p+1}\), then

\[
 P_pg_{p+1}=g_{p+1},
 \qquad
 \|P_p-P_0\|_{L^2_0\to L^2_0}=1                    \tag{2.3}
\]

for every finite \(p\).

At absolute start \(c\), define

\[
 Q_{p,c}:=U^{-c}P_pU^c
          =\prod_{i=1}^pF_{i,c}.                     \tag{2.4}
\]

For a fixed \(c\), \(Q_{p,c}\to P_0\) strongly as \(p\to\infty\).
The multiwindow construction has the opposite quantifier order: it chooses
\(c=c(p,\delta,L,M_0)\) after \(p\).

### 2.2 The exact triangular inequality and its missing term

For commuting orthogonal projections \(R_1,\ldots,R_p\), their product
\(R=R_1\cdots R_p\) is the projection onto the intersection.  The operator
inequality

\[
 I-R\le\sum_{i=1}^p(I-R_i)                           \tag{2.5}
\]

gives, for every \(f\),

\[
 \|(I-R)f\|_2^2
 \le\sum_{i=1}^p\|(I-R_i)f\|_2^2.                   \tag{2.6}
\]

Apply this to \(F_{i,c}\).  If a window gives errors \(\delta_i\), then

\[
 \|(I-Q_{p,c})f\|_2
 \le\left(\sum_{i=1}^p\delta_i^2\right)^{1/2}.       \tag{2.7}
\]

The only direct comparison with the scalar core is

\[
 \boxed{
 \|f-P_0f\|_2
 \le
 \left(\sum_{i=1}^p\delta_i^2\right)^{1/2}
 +\|(P_p-P_0)U^cf\|_2.}                              \tag{2.8}
\]

The first term can be made small by requesting a more accurate window.
Strong convergence (2.2) controls the second term for a vector fixed
before \(p\), whereas the vector in (2.8) is \(U^{c(p)}f\).  Replacing the
second term by \(\|P_p-P_0\|\|f\|\) silently invokes the false operator-norm
limit excluded by (2.3).

**Lemma 2.1 (the exact sufficient orbit-tail input).**  Suppose
\(p_\ell\to\infty\), and starts \(c_\ell\) satisfy

\[
 \|(I-Q_{p_\ell,c_\ell})f\|_2\to0,
 \qquad
 \|(P_{p_\ell}-P_0)U^{c_\ell}f\|_2\to0.             \tag{2.9}
\]

Then \(f=P_0f\).

**Proof.**  Use (2.8). \(\square\)

The second clause of (2.9), not the first, is the new input.  It would
follow if the relevant moving orbit set were norm precompact, because
strong convergence of uniformly bounded operators is uniform on compact
sets.  For a mixing \(U\) and centered nonzero \(f\), however,
\(U^{c_\ell}f\rightharpoonup0\) whenever \(c_\ell\to\infty\), while all
norms equal \(\|f\|_2\).  Such a sequence has no norm-precompact
subsequence.  Orbit compactness here already forces the desired scalar
conclusion.

### 2.3 Exact Bernoulli typewriter

Let \(X=\{-1,1\}^{\mathbb Z}\) with its fair product measure and let
\(U\) be the Bernoulli shift.  Enumerate the sites by a bijection
\(e:\mathbb N\to\mathbb Z\), and let \(E_i\) resample site \(e(i)\).
For a finite Walsh support \(S\subset\mathbb Z\), write

\[
 \chi_S(x)=\prod_{s\in S}x_s.                       \tag{2.10}
\]

If \(H_p=\{e(1),\ldots,e(p)\}\), then

\[
 P_p\chi_S=
 \begin{cases}
  \chi_S,&S\cap H_p=\varnothing,\\
  0,&S\cap H_p\ne\varnothing.
 \end{cases}                                        \tag{2.11}
\]

Fix a nonempty \(S\).  For every \(p,R,M\), there are infinitely many
pairwise \(R\)-separated starts \(c_\ell\ge M\) such that

\[
 (c_\ell+S)\cap H_p=\varnothing.                    \tag{2.12}
\]

For these starts,

\[
 P_pU^{c_\ell}\chi_S=U^{c_\ell}\chi_S,
 \qquad
 Q_{p,c_\ell}\chi_S=\chi_S.                         \tag{2.13}
\]

The anchored reader is centered with norm one.  Equations (2.11)--(2.13)
are an exact typewriter realization of the missing term in (2.8):

\[
 \|(P_p-P_0)U^{c_\ell}\chi_S\|_2=1.                \tag{2.14}
\]

This is not a pathological nonmixing model.  It is the standard Bernoulli
time-site chart, which satisfies the full SC property.  Any tail argument
that declared \(\chi_S\) scalar from (2.13) would therefore contradict the
positive model it is meant to generalize.

The same ledger describes intersections.  A conjugated site deletion
removes one transported site.  The intersection of finitely many such
ranges consists of functions omitting the union of those sites.  If all
the projections fix \(\chi_S\) exactly, that union misses \(S\), and the
intersection still contains \(\chi_S\).  Far absolute starts do not force
coordinate coverage; exact goodness forces noncoverage of the reader.

### 2.4 The head-depth/location loop

For a fixed vector \(v\) and tolerance \(\eta\), (2.2) supplies some tail
depth \(p_0(v,\eta)\).  The attempted loop is

\[
 p\ \longrightarrow\ c(p,\delta,L,M_0)
 \ \longrightarrow\ v_p=U^{c(p)}f
 \ \longrightarrow\ p_0(v_p,\eta).                 \tag{2.15}
\]

Increasing \(p\) to exceed the last quantity invokes (0.7) again and
changes \(c\), hence changes \(v_p\) and its required tail depth.  No
fixed point or monotonicity is present.  The typewriter (2.13) realizes
this loop with \(p_0(U^{c(p)}\chi_S,1/2)>p\) at every stage.

---

## 3. Alternating products, intersections, and Markov gaps

### 3.1 The exact sufficient contraction lemma

The alternating-product idea is valid if one supplies a quantitative
contraction that is absent from the window theorem.

**Lemma 3.1 (block contraction scalarizes).**  Let
\(R_1,\ldots,R_M\) be bistochastic contractions on \(L^2\), put
\(Q=R_M\cdots R_1\), and suppose

\[
 \|Q|_{L^2_0}\|\le\kappa<1.                          \tag{3.1}
\]

Then every \(f\in L^2\) satisfies

\[
 (1-\kappa)\|f-P_0f\|_2
 \le\sum_{j=1}^M\|(I-R_j)f\|_2.                     \tag{3.2}
\]

**Proof.**  Repeatedly use

\[
 \|f-R_m\cdots R_1f\|_2
 \le\|f-R_mf\|_2+
      \|f-R_{m-1}\cdots R_1f\|_2                   \tag{3.3}
\]

to bound \(\|f-Qf\|_2\) by the sum in (3.2).  Apply this to
\(g=f-P_0f\), observe that every bistochastic \(R_j\) preserves the
centered subspace, and use
\(\|g\|_2\le\|g-Qg\|_2+\kappa\|g\|_2\). \(\square\)

Thus alternating conjugated deletions would close the anchored reader if
one proved a \(\kappa<1\) whose deficit dominates the accumulated window
errors.  Scalar common fixed space alone is not (3.1).

For orthogonal projections \(R_1,\ldots,R_M\), the averaged Markov
operator

\[
 A_M=\frac1M\sum_{j=1}^MR_j                         \tag{3.4}
\]

has fixed space \(\bigcap_j\operatorname {ran}R_j\), and

\[
 \langle(I-A_M)g,g\rangle
 =\frac1M\sum_{j=1}^M\|(I-R_j)g\|_2^2.              \tag{3.5}
\]

If one additionally had the Poincare inequality

\[
 \langle(I-A_M)g,g\rangle\ge\gamma\|g\|_2^2
 \quad(g\perp1)                                      \tag{3.6}
\]

for some controlled \(\gamma>0\), then

\[
 \|f-P_0f\|_2^2
 \le\frac1{\gamma M}
      \sum_{j=1}^M\|(I-R_j)f\|_2^2.                 \tag{3.7}
\]

Equations (3.1) or (3.6) are the precise surviving quantitative inputs.
Neither follows from the assertion that the intersection is scalar.

### 3.2 A finite conditional-expectation angle countermodel

Let \(X,Y\in\{-1,1\}\) be fair signs with

\[
 \mathbb P(X\ne Y)=\eta,
 \qquad 0<\eta<\tfrac12,
 \qquad \rho=1-2\eta.                                \tag{3.8}
\]

All four pairs have positive probability.  Hence

\[
 L^2(\sigma(X))\cap L^2(\sigma(Y))=\mathbb C1.       \tag{3.9}
\]

Indeed, an equality \(a(X)=b(Y)\) on all four pairs forces all four values
of \(a,b\) to coincide.  Let \(E_X,E_Y\) be the two conditional
expectations.  Directly,

\[
 E_YX=\rho Y,
 \qquad E_XY=\rho X,                                 \tag{3.10}
\]

so the centered unit reader \(X\) obeys

\[
 \|(I-E_X)X\|_2=0,
 \qquad
 \|(I-E_Y)X\|_2=\sqrt{1-\rho^2}=2\sqrt{\eta(1-\eta)},             \tag{3.11}
\]

while

\[
 (E_XE_Y)^mX=\rho^{2m}X.                             \tag{3.12}
\]

As \(\eta\downarrow0\), the two projection ranges have scalar
intersection but arbitrarily small angle.  For every contraction length
\(m\) fixed in advance and every \(\varepsilon>0\), one can choose
\(\eta\) so that both defects in (3.11) are below \(\varepsilon\) and
\(\rho^{2m}>1-\varepsilon\).  Rational \(\eta\) realizes the model on a
finite uniform probability space by splitting the four joint atoms into
equal micro-atoms.  The symmetry \((X,Y)\mapsto(Y,X)\) conjugates
\(E_X\) to \(E_Y\).

This finite model audits exactly the inference from approximate membership
in several ranges to membership in their intersection.  A uniform
Friedrichs-angle or linear-regularity constant is additional data.

There is also a literal finite deletion version.  Let
\(\Omega_M=\mathbb Z/(2M)\) with uniform measure.  Let \(\mathcal A\)
partition it into the pairs

\[
 \{0,1\},\{2,3\},\ldots,\{2M-2,2M-1\},              \tag{3.13}
\]

and let \(\mathcal B\) use the shifted pairs

\[
 \{1,2\},\{3,4\},\ldots,\{2M-1,0\}.                 \tag{3.14}
\]

Each conditional expectation is deletion of the binary coordinate in a
finite product presentation, and the two are conjugate by the cyclic
shift.  The graph formed by the two perfect matchings is one \(2M\)-cycle,
so

\[
 L^2(\mathcal A)\cap L^2(\mathcal B)=\mathbb C1.     \tag{3.15}
\]

For \(\omega=e^{\pi i/M}\) and the centered unit character
\(f(k)=\omega^k\), direct pair averaging gives

\[
 \|(I-E_{\mathcal A})f\|_2
 =\|(I-E_{\mathcal B})f\|_2
 =\sin\frac{\pi}{2M}.                                \tag{3.16}
\]

Consequently, with \(R=E_{\mathcal A}E_{\mathcal B}\),

\[
 \|R^mf\|_2
 \ge1-2m\sin\frac{\pi}{2M}.                         \tag{3.17}
\]

Indeed, (3.3) first gives \(\|f-Rf\|_2\le2\sin(\pi/(2M))\), and
telescoping the powers gives (3.17).  For every preassigned \(m\), the
right side tends to one as \(M\to\infty\), despite the exact scalar
intersection (3.15).

An entirely rational ledger uses
\(d(k)=\min\{k,2M-k\}\).  Its mean is \(M/2\), its centered variance is
\((M^2+2)/12\), and the squared projection defect for either matching is
exactly \(1/4\).  After normalizing the centered reader to unit norm, each
defect squared is therefore

\[
 \frac{3}{M^2+2}.                                    \tag{3.17a}
\]

This is the formula checked by the companion script.

### 3.3 A mixing Bernoulli model with commuting ergodic Markov conjugates

The failure persists with an actual mixing \(U\).  On the Bernoulli shift
\(\{-1,1\}^{\mathbb Z}\), let \(E_s\) resample coordinate \(s\).  Choose

\[
 a_s>0\quad(s\in\mathbb Z),
 \qquad \sum_{s\in\mathbb Z}a_s=1,                  \tag{3.18}
\]

and define the reversible Markov operator

\[
 K=\sum_{s\in\mathbb Z}a_sE_s.                      \tag{3.19}
\]

For every finite Walsh support \(S\),

\[
 K\chi_S=\left(1-\sum_{s\in S}a_s\right)\chi_S.    \tag{3.20}
\]

Consequently \(\operatorname {Fix}K=\mathbb C1\).  Nevertheless,

\[
 \|K^m-P_0\|_{L^2_0\to L^2_0}=1                   \tag{3.21}
\]

for every finite \(m\), because the positive summable weights have
arbitrarily small values.

Let \(K_N=U^{-N}KU^N\), with the shift convention
\(U\chi_{\{s\}}=\chi_{\{s+1\}}\).  Then

\[
 K_N\chi_{\{0\}}=(1-a_N)\chi_{\{0\}}.              \tag{3.22}
\]

All the \(K_N\)'s commute: they are diagonal in the common Walsh basis.
Every one of them has scalar fixed space.  Yet the following fully
quantified failure holds.

**Proposition 3.2 (preassigned blocks can be evaded).**  For every
\(q\ge1\), positive integers \(m_1,\ldots,m_q\), error targets
\(\delta_1,\ldots,\delta_q>0\), total loss \(\varepsilon>0\), and
spacing/lower bounds \(R,M\in\mathbb N_{\ge0}\), there are

\[
 M\le N_1<\cdots<N_q,
 \qquad N_{\ell+1}-N_\ell\ge R,                     \tag{3.23}
\]

such that

\[
 \|(I-K_{N_\ell})\chi_{\{0\}}\|_2=a_{N_\ell}<\delta_\ell,       \tag{3.24}
\]

and

\[
 \left\|K_{N_q}^{m_q}\cdots K_{N_1}^{m_1}
             \chi_{\{0\}}\right\|_2
 =\prod_{\ell=1}^q(1-a_{N_\ell})^{m_\ell}
 >1-\varepsilon.                                     \tag{3.25}
\]

**Proof.**  Since \(a_N\to0\) as \(N\to+\infty\), choose the starts
recursively so far out that they satisfy (3.23)--(3.24) and

\[
 m_\ell a_{N_\ell}<\varepsilon/q.                  \tag{3.26}
\]

Bernoulli's inequality and multiplication give

\[
 \prod_\ell(1-a_{N_\ell})^{m_\ell}
 \ge1-\sum_\ell m_\ell a_{N_\ell}>1-\varepsilon.   \tag{3.27}
\]

Use (3.22). \(\square\)

This model simultaneously has:

* a mixing automorphism \(U\);
* commuting conjugated Markov operators \(K_N\);
* scalar fixed space for each \(K_N\); and
* arbitrarily remote almost-invariant windows with no preassigned block
  contraction.

It therefore excludes any hidden uniform operator norm or spectral gap.

### 3.4 What if the ergodic Markov operator commutes with \(U\)?

There is a short positive statement, but it assumes the desired
stationarization.

**Lemma 3.3 (commuting-kernel closure).**  If \(KU=UK\),
\(\operatorname {Fix}K=\mathbb C1\), and for some \(f\)

\[
 \|(I-U^{-N_\ell}KU^{N_\ell})f\|_2\longrightarrow0, \tag{3.28}
\]

then \(f\) is constant.

**Proof.**  The norm in (3.28) is the fixed number
\(\|(I-K)f\|_2\).  It must be zero. \(\square\)

The natural kernel (3.19), or \(K=\sum_iw_iE_i\) in an arbitrary product
chart, is ergodic but need not commute with \(U\).  Averaging its remote
conjugates need not retain the scalar fixed space in the resulting strong
stationary limit.  In (3.19), for every finite Walsh support \(S\),

\[
 K_N\chi_S-\chi_S
 =-\left(\sum_{s\in S}a_{s+N}\right)\chi_S
 \longrightarrow0,                                  \tag{3.29}
\]

so remote conjugates, and their late Cesaro averages, converge strongly to
the identity on cylinders.  The stationary limit has the entire space as
fixed space.  Producing a \(U\)-commuting limit which remains ergodic and
retains (3.28) is therefore a genuine new theorem, not an averaging
formality.

---

## 4. Shared-source resampling and mixing between starts

### 4.1 Repeated resampling preserves the moving-kernel problem

Inside one window, Lemma 1.3 is exactly the right shared-source operation:
one conditional sample is used for every role, so the graph integral is
preserved up to the defects in (1.12).  Sampling a separate point for each
role would replace the original common-source graph law and is not a legal
factorization argument.

Across windows, put \(R_\ell=F_{i_\ell,c_\ell}\).  From (3.3),

\[
 \|Z_{\mathbf t}-R_q\cdots R_1Z_{\mathbf t}\|_2
 \le\sum_{\ell=1}^q
       \|(I-F_{i_\ell,c_\ell})Z_{\mathbf t}\|_2.     \tag{4.1}
\]

Thus a summably accurate sequence of resamplings keeps the alternating
chain close to the anchored word.  To make the chain scalar one still
needs a contraction such as (3.1).  Proposition 3.2 gives a shared-source
Markov chain for which the right side is arbitrarily small and every
preassigned product remains arbitrarily close to the centered unit reader.

The R-635 closing proof has a different quantifier.  It fixes one
unconjugated deletion \(E_i\), then uses the eventual assertion

\[
 U^{-d}E_iU^d\longrightarrow I
 \quad(d\to+\infty)                                  \tag{4.2}
\]

on every remote role gap \(d\).  Equation (4.2) allows the limiting joining
to be invariant under the same \(E_i\), for every \(i\), and hence invokes
the fixed scalar core (0.6).  Multiwindow invariance instead uses
\(F_{i,c_\ell}\) with a different \(c_\ell\) at each stage.  There is no
single limiting standard conditional expectation to which (0.6) applies.

### 4.2 The exact rate-free consequence of mixing between starts

Mixing does give a useful finite averaging lemma.

**Lemma 4.1 (remote-start average).**  Let \(Z\in L^2\), put
\(Z_0=Z-P_0Z\), and fix \(q\ge1\), \(\eta>0\), and lower-spacing
requirements.  The good starts in Theorem 1.2 may be chosen still farther
apart so that

\[
 |\langle U^{c_\ell}Z_0,U^{c_k}Z_0\rangle|<\eta
 \quad(\ell\ne k).                                   \tag{4.3}
\]

For those starts,

\[
 \left\|\frac1q\sum_{\ell=1}^qU^{c_\ell}Z-P_0Z\right\|_2^2
 \le\frac{\|Z_0\|_2^2}{q}+\frac{q-1}{q}\eta.        \tag{4.4}
\]

**Proof.**  Mixing gives a gap threshold for the one fixed pair of readers
\(Z_0,Z_0\).  In the recursive construction (1.7), enlarge the requested
spacing beyond that threshold.  Expanding the squared norm of the average
gives \(q\) diagonal terms and \(q(q-1)\) ordered cross terms, yielding
(4.4). \(\square\)

Formula (4.4) is rate-free: only a finite threshold for fixed
\((Z,q,\eta)\) is used.  It does not say that \(Z=P_0Z\).  An orthonormal
family has individual norm one and average norm \(q^{-1/2}\); separated
Bernoulli coordinates realize this ledger exactly.  A reverse estimate
from the average to one summand would be another spectral/alignment input.

For the row word (1.11), every start-copy is

\[
 \prod_{j<r}U^{c_\ell+t_j}f_j=U^{c_\ell}Z_{\mathbf t}.             \tag{4.5}
\]

Mixing between starts therefore treats the whole anchored word as one
reader.  Its mean is the unknown correlation
\(\tau(Z_{\mathbf t})\); (4.4) estimates fluctuations around that mean but
does not identify it with \(\prod_j\tau(f_j)\).

### 4.3 Why products of start-copies are circular

One might try to replace the average by

\[
 \tau\!\left(\prod_{\ell=1}^qU^{c_\ell}Z_{\mathbf t}\right).      \tag{4.6}
\]

For \(q=2\), twofold mixing sends (4.6) to
\(\tau(Z_{\mathbf t})^2\), which still contains the same unknown anchored
correlation.  For arbitrary \(q\), convergence of (4.6) to
\(\tau(Z_{\mathbf t})^q\) is precisely higher-order mixing applied to the
composite reader \(Z_{\mathbf t}\).  It cannot be used to prove
higher-order mixing.

If the signed shape itself varies with a row index \(m\), then
\(Z_{\mathbf t^{(m)}}\) varies as well.  Ordinary mixing supplies no
uniform gap threshold for this moving family.  Substituting the large
absolute window gaps for the fixed internal gaps, or applying mixing
uniformly to the moving composites, is the same quantifier error in two
different forms.

---

## 5. Diagonal schedules and the R-641 hyperorbit core

### 5.1 The four circular dependencies

The residual input has the order

\[
 (p,\delta,L,M_0)
 \quad\longmapsto\quad
 \text{some start }c=c(p,\delta,L,M_0).              \tag{5.1}
\]

Every proposed contraction introduces a parameter determined only after
that start is known.

1. **Tail depth versus location.**  The depth needed in (2.2) is
   \(p_0(U^cf,\eta)\).  Increasing \(p\) changes \(c\) and hence changes
   this depth, as displayed in (2.15).
2. **Accuracy versus spectral gap.**  If an alternating block at the
   chosen location has contraction \(\kappa(c,p)\), Lemma 3.1 needs total
   error \(o(1-\kappa(c,p))\).  Requesting that smaller error calls (5.1)
   again and changes \(c\) and \(\kappa\).
3. **Contraction length versus accuracy.**  Choosing a block length \(m\)
   before the window is defeated by Proposition 3.2.  Choosing \(m\) after
   the window makes the preservation bound grow at most linearly,

   \[
    \|f-R^mf\|_2\le m\|(I-R)f\|_2,                  \tag{5.2}
   \]

   and a block which genuinely contracts \(f\) cannot simultaneously be
   treated as an approximate identity on \(f\).  In the finite angle model,
   the two quantities are exactly \(1-\rho^{2m}\) and \(\rho^{2m}\).
4. **Mixing threshold versus moving test.**  A fixed composite reader
   \(Z\) has a qualitative mixing threshold.  If \(p,L\), or the signed
   shape changes the reader to \(Z_m\), that threshold is chosen after
   \(Z_m\) and has no uniform relation to the next good-window start.

The combined attempted recursion is

\[
 m\longrightarrow\delta\longrightarrow c
 \longrightarrow\{p_0(U^cf,\eta),\,\kappa(c,p)\}
 \longrightarrow\{p,m\},                            \tag{5.3}
\]

with the last update changing \(c\) again.  Neither monotonicity nor a
compact parameter set supplies a fixed point.  This is not merely missing
bookkeeping: (2.13), (3.12), and Proposition 3.2 realize the loop.

### 5.2 What a diagonal schedule does produce

Let \(D=\{a_1,a_2,\ldots\}\) be a countable bounded
\(U^{\pm1}\)-invariant algebra dense in \(L^2(\mathcal B)\).  Applying
Theorem 1.2 recursively to the first \(\ell\) readers, deletion head
\(p_\ell=\ell\), and error \(\delta_\ell=1/\ell\), with starts forced to
infinity (use the repeated signed shape
\(t_0=\cdots=t_{\ell-1}=0\)), gives

\[
 c_\ell\longrightarrow+\infty,
 \qquad \forall q,i\quad
 \|(I-E_i)U^{c_\ell}a_q\|_2\longrightarrow0.         \tag{5.4}
\]

The quantifiers in (5.4) are legitimate: for fixed \(q,i\), both indices
are below the stage head for every sufficiently large \(\ell\).  Density
and contractivity extend (5.4) to every \(a\in L^2\).

Fix a nonprincipal ultrafilter \(\mathcal U\) and define

\[
 \iota(a)=[U^{c_\ell}a]_{\mathcal U}.                \tag{5.5}
\]

**Theorem 5.1 (multiwindow hyperorbit survival).**  On \(L^\infty\), the
map (5.5) is a unital trace-preserving injective \(*\)-homomorphism.  It
extends isometrically to every \(L^p\) sort, and

\[
 \iota(Ua)=U^{\mathcal U}\iota(a).                  \tag{5.6}
\]

It is elementary in the probability-algebra language expanded by \(U\).
Moreover,

\[
 \iota(L^2(\mathcal B))
 \subseteq\bigcap_{i\ge1}\operatorname {ran}E_i^{\mathcal U}.     \tag{5.7}
\]

If \(U\) is mixing, then for every diagonal \(b\in L^2\),

\[
 \tau^{\mathcal U}(\iota(a)b)=\tau(a)\tau(b).        \tag{5.8}
\]

**Proof.**  Multiplication, trace, norm, and (5.6) hold coordinatewise.
Every \(U^{c_\ell}\) is an automorphism of the structure containing
\(U\), so Łoś's theorem gives elementarity in that reduct.  For every
fixed \(i\), (5.4) gives

\[
 \|(I-E_i^{\mathcal U})\iota(a)\|_2
 =\lim_{\ell\to\mathcal U}
   \|(I-E_i)U^{c_\ell}a\|_2=0,                      \tag{5.9}
\]

which is (5.7).  Finally, mixing and \(c_\ell\to\infty\) give

\[
 \tau^{\mathcal U}(\iota(a)b)
 =\lim_{\ell\to\mathcal U}\tau(U^{c_\ell}a\,b)
 =\tau(a)\tau(b).                                   \tag{5.10}
\]

\(\square\)

This theorem strengthens the diagnostic point of R-641: the residual
finite-window chart itself already supplies a subsequence whose ultrapower
common core contains a full moving source copy.  Full SC is not needed for
this selected subsequence.

### 5.3 Why the hyperorbit does not descend to the anchor

The standard and ultrapower intersections differ:

\[
 \left(\bigcap_i\operatorname {ran}E_i\right)^{\mathcal U}
 =\mathbb C1
 \quad\subsetneq\quad
 \bigcap_i\operatorname {ran}E_i^{\mathcal U}.       \tag{5.11}
\]

The right side contains (5.7).  Scalar common core is a countable external
intersection and is not an elementary assertion.

Coordinatewise pulling (5.5) back by \(U^{-c_\ell}\) sends \(\iota(a)\)
to the diagonal anchor \(a\), but simultaneously sends the named
deletions to the moving operators:

\[
 [U^{-c_\ell}]_{\mathcal U}\circ E_i^{\mathcal U}
 \circ[U^{c_\ell}]_{\mathcal U}
 =[F_{i,c_\ell}]_{\mathcal U}.                       \tag{5.12}
\]

Thus the anchor lies in the common core of a nonconstant sequence of
transported ranges, not in the standard intersection (0.6).  Replacing the
right side of (5.12) by \(E_i\) is exactly the prohibited loss of absolute
window location.

The finite Walsh cubes give the same ledger.  On \(d\) independent signs,
after deleting the first \(p<d\) coordinates, the common range has
dimension \(2^{d-p}\) and contains the fresh centered sign \(x_{p+1}\).
After all \(d\) deletions only constants remain.  Sending \(p,d\to\infty\)
moves the witness past every fixed head and produces (5.11); no finite
fragment sees the final standard intersection.

---

## 6. Required dynamical stress tests

### 6.1 One Bernoulli system, time chart versus lane chart

Let

\[
 \Omega=\{-1,1\}^{\mathbb Z\times\mathbb N},
 \qquad (Tx)_{t,j}=x_{t-1,j},                        \tag{6.1}
\]

and let \(U\) be its Koopman operator.  This is a Bernoulli mixing
automorphism.  It has two exact product charts
with opposite deletion behavior.

* In the **time chart**, one product coordinate is the whole atomless time
  slice \(Y_t=(x_{t,j})_{j\in\mathbb N}\), and the slices are enumerated
  over \(t\in\mathbb Z\).  A finite cylinder reader uses finitely many time
  slices.  For every fixed deleted slice, \(U^nf\) eventually avoids it,
  so the corresponding translated deletion expectation eventually fixes
  \(f\) exactly.  This chart satisfies SC.
* In the **lane chart**, one product coordinate is the whole atomless path
  \(L_j=(x_{t,j})_{t\in\mathbb Z}\), and lanes are enumerated over
  \(j\in\mathbb N\).  Deleting lane \(j\) commutes with \(U\):

  \[
   U^{-n}E_j^{\mathrm{lane}}U^n=E_j^{\mathrm{lane}}.  \tag{6.2}
  \]

  For \(f=x_{0,j}\),
  \(E_j^{\mathrm{lane}}U^nf=0\) and the defect is one for every \(n\).
  There is not even one good window for that reader/deletion.

Thus mixing is the same, while absolute motion of the deleted information
depends on the chart.  The R-635 residual theorem selects many good charts;
mixing alone does not turn an arbitrary lane chart into a time chart, and a
multiwindow proof cannot discard the chart marks after choosing them.

### 6.2 The paired key under stationarity

For sign-valued readers, the nonstationary paired-key ledger

\[
 h_{2n-1}=r_n,
 \qquad h_{2n}=r_0r_n,
 \qquad h_{2n-1}h_{2n}=r_0                           \tag{6.3}
\]

recovers one fixed key.  It cannot be made into two stationary orbit rows
unless the key is invariant.  Indeed, if \(r_n=U^nr\) and

\[
 U^nb=r_0U^nr\quad\text{for every }n,                \tag{6.4}
\]

then \(b=(U^{-n}r_0)r\) for every \(n\), so
\(U^{-n}r_0\) is independent of \(n\).  Ergodicity makes the sign \(r_0\)
constant.

The stationary replacement is

\[
 a_n=U^nr,
 \qquad b_n=U^n(r_0r),
 \qquad a_nb_n=U^nr_0.                               \tag{6.5}
\]

The recovered key now moves with the common start.  Mixing makes its far
translates weakly decorrelate from fixed diagonal readers; it does not make
the anchored \(r_0\) constant.  Along a multiwindow ultrafilter, (6.5)
becomes another element of the hyperorbit copy (5.5).  This is precisely
the R-641 distinction between a prohibited fixed diagonal secret and an
allowed moving nonstandard core.

### 6.3 Zero entropy forbids the summable repair

Let \(\mathcal P\) be a finite zero-entropy generator.  The future
half-line identity is

\[
 \bigvee_{n\ge N}U^n\mathcal P=\mathcal B
 \quad\text{for every }N.                            \tag{6.6}
\]

For any subalgebra \(\mathcal A\), R-635 proves

\[
 \sum_{n\ge0}H(U^n\mathcal P\mid\mathcal A)<\infty
 \quad\Longrightarrow\quad\mathcal A=\mathcal B.    \tag{6.7}
\]

The analogous statement holds for summable shared-source resampling
mismatch by Borel--Cantelli.  Since every product deletion
\(\mathcal A_i\) is proper, a successful SC chart on this stress must have

\[
 \sum_{n\ge0}H(U^n\mathcal P\mid\mathcal A_i)=\infty
 \quad\text{for every }i.                            \tag{6.8}
\]

The windows guaranteed by (0.7) may be selected sparsely, and their gaps are
uncontrolled.  Thus (0.7) by itself gives no cover of the half-line in
(6.6), and summing only over selected windows does not invoke (6.7).
Conversely, a diagonal scheme whose windows tiled every sufficiently late
time and whose induced *per-time* entropy bounds were summable (including
the multiplicity of all times in all windows) would force
\(\mathcal A_i=\mathcal B\), contradicting the product chart.

This rules out the tempting schedule “summable total per-time error, then
windows covering every later name, then Borel--Cantelli.”  It does not rule
out SC; it proves that any all-time conditional-entropy rate (and likewise
any all-time shared-source mismatch rate) for a proper deletion must be
nonsummable, so the usual summable-error compactification cannot supply it.

### 6.4 Stress summary

The models test logically different failures.

* The time/lane pair shows chart dependence even for Bernoulli mixing.
* The Walsh typewriter (2.13) shows failure of uniform tail convergence on
  moving orbit vectors.
* The correlated bits (3.8)--(3.12) show failure of uniform angles for
  finite conditional expectations with scalar intersection.
* The Markov mixture (3.18)--(3.27) combines a mixing source, commuting
  conjugates, scalar fixed spaces, and arbitrarily slow block contraction.
* The stationary paired key becomes a moving hyperorbit key, not a fixed
  diagonal secret.
* Zero entropy forbids the summable schedule that would otherwise hide the
  uncovered gaps.
* The R-641 core identifies the exact nonstandard limit that all finite
  head tests fail to remove.

None is asserted to disprove existence of an SC chart for an arbitrary
mixing automorphism.  Together they disprove the proposed rate-free
inferences from the multiwindow statement.

---

## 7. Surviving statements classified by theorem strength

The following table separates proved consequences from genuine new inputs.

| statement | status | strength and limitation |
|---|---|---|
| Theorem 1.2: finitely many remote placements of any fixed signed shape | proved from R-635 | qualitative twofold mixing and the residual chart; no tail |
| Lemma 1.3: one shared-source sample controls a whole finite word | proved functional analysis | kernel depends on the window start |
| Lemma 4.1: remote averages of one composite word approach its mean | proved from twofold mixing | does not identify that mean or an individual word |
| Theorem 5.1: a diagonal schedule yields a hyperorbit common core | proved from the residual windows | lives in an ultrapower, where scalar intersection fails |
| Lemma 2.1 with the second limit in (2.9) | sufficient | requires orbit-uniform tail erasure absent from strong convergence |
| Lemma 3.1 with \(\kappa<1\), or (3.6) with \(\gamma>0\) | sufficient | requires a quantitative angle/spectral gap; countermodels make it vanish |
| Lemma 3.3 with a \(U\)-commuting ergodic \(K\) | sufficient | constructing such a retained kernel is the missing stationarization |
| one fixed chart satisfying the eventual tail (4.2) for every \(E_i\) | closing/target-strength | this is SC and already implies every finite mixing order by R-635 |

Two exact conditional closing statements are worth isolating.

**Proposition 7.1 (anchored block criterion).**  Let \(f\in L^2\).  If for
each \(m\) there is a finite block of bistochastic contractions
\(R_{m,1},\ldots,R_{m,k_m}\) such that

\[
 \left\|R_{m,k_m}\cdots R_{m,1}|_{L^2_0}\right\|
 \le\kappa<1                                        \tag{7.1}
\]

with one \(\kappa\) independent of \(m\), and

\[
 \sum_{j=1}^{k_m}\|(I-R_{m,j})f\|_2\longrightarrow0, \tag{7.2}
\]

then \(f\) is constant.

**Proof.**  Apply Lemma 3.1 and let \(m\to\infty\). \(\square\)

**Proposition 7.2 (moving-tail criterion).**  Let \(p_m\to\infty\) and
\(c_m\to\infty\).  If

\[
 \|(I-U^{-c_m}P_{p_m}U^{c_m})f\|_2\to0              \tag{7.3}
\]

and the convergence \(P_p\to P_0\) is uniform on the selected set
\(\{U^{c_m}f:m\ge1\}\) in the triangular sense

\[
 \|(P_{p_m}-P_0)U^{c_m}f\|_2\to0,                   \tag{7.4}
\]

then \(f\) is constant.

**Proof.**  This is Lemma 2.1. \(\square\)

Propositions 7.1--7.2 identify, rather than solve, the frontier.  The
Bernoulli typewriter violates (7.4) exactly.  The Markov and finite-angle
models violate every uniform version of (7.1).  Equality of fixed spaces,
qualitative ergodicity of the averaged kernel, or strong convergence on
each fixed vector cannot replace these quantitative hypotheses.

### 7.1 No hidden operator norm

The prohibited shortcuts can be summarized as

\[
 \begin{array}{rcl}
 P_p\to P_0\text{ strongly}
 &\not\Rightarrow&
 \|P_p-P_0\|_{L^2_0\to L^2_0}\to0,\\
 \operatorname {Fix}K=\mathbb C1
 &\not\Rightarrow&
 \|K^m-P_0\|_{L^2_0\to L^2_0}<1,\\
 \bigcap_j\operatorname {ran}R_j=\mathbb C1
 &\not\Rightarrow&
 \text{a uniform angle or Poincare constant},\\
 U\text{ mixing}
 &\not\Rightarrow&
 \text{uniform decorrelation for moving }Z_m.
 \end{array}                                         \tag{7.5}
\]

Every failed implication in (7.5) is realized by an exact model above.

---

## 8. Executable finite audit

The companion checker is
[`verify_r645_multiwindow_tails.py`](verify_r645_multiwindow_tails.py).
Run

```bash
python3 math/rokhlin/verify_r645_multiwindow_tails.py
python3 -m py_compile math/rokhlin/verify_r645_multiwindow_tails.py
```

It uses exact integer and rational arithmetic to check:

1. common translation of a signed shape preserves every internal
   difference while the enclosing windows are mutually remote;
2. finite-head Walsh tail expectations fix moving typewriter supports and
   all-coordinate deletion leaves only the empty support;
3. the correlated-bit formulas (3.10)--(3.12), decreasing projection
   defects, and ineffective preassigned alternating lengths;
4. two conjugate perfect-matching deletion expectations whose common range
   is scalar and whose exact normalized angle energy is \(3/(M^2+2)\);
5. finite commuting ergodic Markov mixtures with scalar fixed space and a
   product block retaining at least \(199/200\) of a centered character;
6. the exact factor two in the shared-source energy identity (1.9);
7. norm \(q^{-1/2}\) for an average of \(q\) orthogonal unit translates;
   and
8. the stationary Walsh identity “mask times encoded mask equals the
   translated key.”

The checker does not infer mixing from a finite permutation, decide an
infinite common core, or simulate an operator-norm limit.  Its role is to
verify the finite formulas that invalidate those inferences.  No public
search for an exact benchmark or for the R-645 conclusion was used.

---

## 9. Final boundary and checklist

The exact construction/limit diagram is

\[
 \begin{array}{c}
 \text{one residual chart with arbitrarily late finite good windows}\\
 \Downarrow\\
 \text{many remote absolute placements of one unchanged signed shape}\\
 \Downarrow\\
 \text{approximate invariance under moving }F_{i,c_\ell}\\
 \Downarrow\\
 \text{a full hyperorbit source copy in an ultrapower common core}.
 \end{array}                                         \tag{9.1}
\]

The missing arrow is

\[
 \text{moving/nonstandard common core}
 \quad\not\Longrightarrow\quad
 \text{anchored reader in }\bigcap_i\operatorname {ran}E_i=\mathbb C1.
                                                               \tag{9.2}
\]

Any claimed completion must answer all of the following.

1. Is the relevant distance an absolute window distance
   \(|c_\ell-c_k|\), or an invariant role gap \(|t_j-t_k|\)?
2. Are the approximately fixing operators the same \(E_i\), or the moving
   conjugates \(F_{i,c_\ell}\)?
3. Is strong tail convergence applied to one fixed vector, or to the
   triangular vector \(U^{c(p)}f\)?
4. Where is the quantitative spectral gap, angle, or linear-regularity
   constant, and how does it depend on \(p,\delta,c\), and block length?
5. Was the contraction length chosen before the window, or was the
   accuracy re-requested after seeing the location-dependent contraction?
6. Is twofold mixing used on one fixed composite reader, or uniformly on a
   moving family?  Is a product of three or more start-copies silently
   assuming higher-order mixing?
7. Does the limit live in the standard scalar intersection or only in the
   ultrapower intersection (5.11)?
8. Does a summable error schedule cover the entire zero-entropy future?  If
   so, why does it not force the deletion algebra to equal \(\mathcal B\)?

Without a new answer to at least one quantitative question in this list,
multiwindow alternation reorganizes the finite-window information but does
not strengthen it to SC.  The strongest unconditional new statement is
Theorem 5.1: after a diagonal-schedule and ultrafilter choice, the windows
create the R-641 nonstandard core that explains why the scalar-core
recapture fails.
