# R-662: toric overlap elimination as an independent order-descent test

## 0. Status and scope

This branch tests one operation from algebraic statistics which is not a
compactness, entropy, spectral, automaton, or product-chart argument:
**toric elimination of a shared face by the conditional-independence
binomial**.  The useful positive statement is an exact, rate-free descent
lemma.  Its first tempting input, however, is false: two pure-top faces do
not determine their toric fibre product.  The missing input is isolated
below as a conditional-covariance (equivalently, conditional table-minor)
defect.

Throughout, an order is the number of sites.  A signed row is a family

\[
  (n_{0,m},\ldots,n_{r-1,m})\in\mathbb Z^r,
  \qquad
  \Delta_m:=\min_{i\ne j}|n_{i,m}-n_{j,m}|\longrightarrow\infty.
\]

No ordering or positivity of the integers is assumed.  A common translation
normalizes one coordinate to zero without changing any moment.

## 1. The toric two-face lemma

Let \(\mathcal A\) be a sigma-field and let \(X,Y\in[-1,1]\).  Put

\[
 a=\mathbb E(X\mid\mathcal A),\qquad
 b=\mathbb E(Y\mid\mathcal A),\qquad
 D=\mathbb E(XY\mid\mathcal A)-ab.
\]

Then, exactly,

\[
 \mathbb E(XY)=\mathbb E(ab)+\mathbb E D                         \tag{1.1}
\]

and hence

\[
 \left|\mathbb E(XY)-\mathbb E(ab)\right|
 \leq \mathbb E|D|.                                               \tag{1.2}
\]

For binary \(X,Y\in\{-1,1\}\), write their conditional table given
\(\mathcal A\) as \(p_{xy}\).  Direct expansion gives

\[
 D=4(p_{++}p_{--}-p_{+-}p_{-+}).                                  \tag{1.3}
\]

Thus \(D/4\) is precisely the quadratic toric binomial for the
conditional-independence model \(X\perp Y\mid\mathcal A\).  Equations
(1.1)--(1.3) are pointwise in the conditioning variable and require no
finite alphabet, convergence rate, or compactness argument.

### Quantified pure-top descent

Let \(A_1,\ldots,A_{r-1},X,Y\) be fair signs and
\(\chi_A=\prod_{i=1}^{r-1}A_i\).  Suppose, for numbers \(\alpha,\beta\),

\[
 \mathbb E(X\mid A_1,\ldots,A_{r-1})=\alpha\chi_A,
 \qquad
 \mathbb E(Y\mid A_1,\ldots,A_{r-1})=\beta\chi_A.                 \tag{1.4}
\]

Because \(\chi_A^2=1\), (1.2) becomes

\[
  |\mathbb E(XY)-\alpha\beta|\leq \mathbb E|D|.                  \tag{1.5}
\]

Consequently, for an ordinary sequence of such catalogues, if

\[
 |\alpha_m|\geq a_*>0,\quad |\beta_m|\geq b_*>0,\quad
 \mathbb E|D_m|\to0,\quad \mathbb E(X_mY_m)\to0,                 \tag{1.6}
\]

then (1.5) is impossible.  Here the fair signs in (1.4) are already
centered; no later recentering is being folded into the hypotheses.  In a
one-automorphism realization \(X_m=f\circ T^{u_m}\),
\(Y_m=g\circ T^{v_m}\) by centered readers, the last limit in (1.6) is
ordinary twofold mixing whenever \(|u_m-v_m|\to\infty\).  This is a literal descent from two
overlapping order-\(r\) responses to order two.

The robust version, needed for prelimit orbit laws, is just as explicit.  If
\(\chi\in\{-1,1\}\) is \(\mathcal A\)-measurable, \(X,Y\in[-1,1]\),
\(\alpha,\beta\in[-1,1]\), and

\[
 e_X=\|\mathbb E(X\mid\mathcal A)-\alpha\chi\|_2,
 \qquad
 e_Y=\|\mathbb E(Y\mid\mathcal A)-\beta\chi\|_2,
 \qquad \delta=\mathbb E|D|,
\]

then

\[
 \boxed{|\alpha\beta|
 \leq |\mathbb E(XY)|+\delta+e_X+e_Y.}                            \tag{1.7}
\]

Indeed, put
\(\ell_X=\mathbb E|a-\alpha\chi|\) and
\(\ell_Y=\mathbb E|b-\beta\chi|\).  Since
\(ab-\alpha\beta=(a-\alpha\chi)b+
\alpha\chi(b-\beta\chi)\) and \(|b|\leq1\), the slightly sharper general
coefficient bound is

\[
 |\alpha\beta|
 \leq |\mathbb E(XY)|+\delta+\ell_X+|\alpha|\ell_Y.               \tag{1.8}
\]

Now \(\ell_X\leq e_X\), \(\ell_Y\leq e_Y\), and the explicitly assumed
\(|\alpha|\leq1\) give (1.7).  In the intended orbit application,
\(\alpha=\beta=\rho_m=\mathbb E(\chi_mX_m)\), so this boundedness is
automatic.  Without the stated coefficient restriction, the boxed version
is false: for trivial \(\mathcal A\), \(\chi=1\), \(X=Y=0\), and
\(\alpha=\beta=3\), it would assert \(9\leq6\).  The general bound (1.8)
correctly gives \(9\leq12\).

Thus no relative rate is hidden: if its four terms on the right tend to
zero, a fixed response product on the left is impossible.

The statement is conditional: its nontrivial hypothesis is
\(\mathbb E|D_m|\to0\).  Sections 2--5 show why proper-product faces alone
do not provide it.

## 2. Exact finite stress: the fibre product is not determined by its faces

For \(|\rho|\leq 1/2\), define a law on
\((A_1,\ldots,A_{r-1},X,Y)\in\{-1,1\}^{r+1}\) by

\[
 p^{(0)}_\rho(a,x,y)
 =2^{-(r+1)}\{1+\rho\chi_A(a)x+\rho\chi_A(a)y\}.                  \tag{2.1}
\]

The bracket takes the three possible values
\(1+2\rho,1,1-2\rho\) (up to replacing \(\rho\) by \(|\rho|\)), so
this is a probability law; it has full support for \(|\rho|<1/2\).
Walsh orthogonality gives the complete nonzero Fourier ledger

\[
 \mathbb E(\chi_AX)=\rho,\qquad
 \mathbb E(\chi_AY)=\rho,                                        \tag{2.2}
\]

besides the constant coefficient.  In particular:

* each selected \(r\)-face \((A_1,\ldots,A_{r-1},X)\) and
  \((A_1,\ldots,A_{r-1},Y)\) has all of its proper marginals equal to
  the fair product law;
* the combined \((r+1)\)-variable catalogue is **not** claimed to have
  every proper marginal product: its two displayed \(r\)-faces are
  deliberately nonproduct;
* \(\mathbb E(XY)=0\);
* conditionally on \(A=(A_1,\ldots,A_{r-1})\),

\[
 \mathbb E(X\mid A)=\rho\chi_A,\quad
 \mathbb E(Y\mid A)=\rho\chi_A,\quad
 \mathbb E(XY\mid A)=0,
 \quad D=-\rho^2.                                                  \tag{2.3}
\]

Thus the desired lower-order conclusion already holds, but it is paid for
by a nonvanishing toric gluing defect of the exact size \(\rho^2\).

For contrast, the conditional fibre product of the same two face laws is

\[
 p^{(B)}_\rho(a,x,y)
 =2^{-(r+1)}(1+\rho\chi_Ax)(1+\rho\chi_Ay).                        \tag{2.4}
\]

It has \(D=0\) and \(\mathbb E(XY)=\rho^2\).  More generally

\[
 p_{\rho,\tau}(a,x,y)
 =2^{-(r+1)}\{1+\rho\chi_Ax+\rho\chi_Ay+\tau xy\}                \tag{2.5}
\]

is nonnegative exactly when

\[
 2|\rho|-1\leq\tau\leq1.                                         \tag{2.6}
\]

All these laws have the same two selected \(r\)-face marginals.  Their
petal coefficient is \(\tau\), and their conditional covariance is
\(D=\tau-\rho^2\).  Hence face data, positivity, and all proper-subface
product identities do not select the Bethe/toric fibre product.

For a numerical smallest-order instance, take \(r=3\), \(\rho=1/4\), and
condition on \(A_1A_2=1\).  In the order
\((X,Y)=(++),(+-),(-+),(--)\), the conditional table of (2.1) is

\[
 (3/8,\ 1/4,\ 1/4,\ 1/8).                                       \tag{2.7}
\]

Its determinant is \(-1/64\), so (1.3) gives conditional covariance
\(-1/16=-\rho^2\).  Conditioning on \(A_1A_2=-1\) reverses the table.

## 3. Literal one-orbit collision ledger

Let a row shape be the labelled set

\[
 S_m=\{n_{0,m},\ldots,n_{r-1,m}\}\subset\mathbb Z.
\]

Two literal translated copies have time sets \(S_m+a\) and \(S_\ell+b\).
A matched role pair \((i,j)\) is a physical collision precisely when

\[
 a+n_{i,m}=b+n_{j,\ell}.                                          \tag{3.1}
\]

If there are \(c\) distinct collisions and each row is internally
collision-free, the union has exactly \(2r-c\) physical sites.  A toric
two-face catalogue with one common \((r-1)\)-block therefore requires
\(c=r-1\), not merely convergence of either face joining.

For two translates of the *same* finite set \(S\), a nonzero displacement
\(d=b-a\) gives \(r-1\) collisions iff

\[
 |S\cap(S+d)|=r-1.                                                 \tag{3.2}
\]

This forces \(S\) to be an arithmetic progression.  Indeed, draw an edge
\(s\to s+d\) whenever both endpoints lie in \(S\).  The graph is a disjoint
union of finite directed chains.  With \(r\) vertices and \(r-1\) edges it
has one component, hence
\(S=\{s_0,s_0+d,\ldots,s_0+(r-1)d\}\) (with the orientation reversed if
\(d<0\)).  Equivalently, the negative-\(d\) case follows on replacing
\(d\) by \(-d\), because
\(|S\cap(S+d)|=|S\cap(S-d)|\).  Conversely such a progression plainly has
the overlap.

Therefore an arbitrary signed separated row supplies no literal twin face.
For different stages \(m\ne\ell\), the requirement is that two
\((r-1)\)-subsets be translates of one another, another exact arithmetic
coincidence not implied by \(\Delta_m,\Delta_\ell\to\infty\).

The complete cardinality ledger is:

| copy relation | collision count \(c\) | union sites | consequence |
|---|---:|---:|---|
| identical translate, \(a=b,m=\ell\) | \(r\) | \(r\) | no distinct petals |
| same-stage AP shifted by one AP step | \(r-1\) | \(r+1\) | the desired two-face geometry |
| generic nonzero same-stage shift | \(0\leq c\leq r-2\) | \(r+2\) through \(2r\) | no common \((r-1)\)-core |
| different stages | number of solutions of (3.1) | \(2r-c\) | needs an unforced translated-subset match |
| disjoint remote anchor | \(0\) | \(2r\) | raises rather than lowers physical arity |

There is a second, labelled collision requirement.  At a common physical
time, the first copy may read \(f_i(T^n x)\) while the second reads
\(f_j(T^n x)\).  These are not the same share unless the role readers agree
(or one conditions on the entire underlying state at that time).  For an AP
shift the overlap matches adjacent role labels, not equal labels.  Thus
(3.1) is necessary for literal origin, but by itself is not enough for the
sign cancellation or the pure-top response form (1.4).

### Exact AP two-face law from one scalar orbit

The homogeneous-sign sector shows exactly what genuine origin does give.
Let \(Z:X\to\{-1,1\}\) be fair and let

\[
 Z_{j,m}=Z\circ T^{a_m+jD_m},\qquad |D_m|\longrightarrow\infty.
\]

For the AP face \(S_m=\{a_m,a_m+D_m,\ldots,a_m+(r-1)D_m\}\), set

\[
 X_m=Z_{0,m},\quad A_m=(Z_{1,m},\ldots,Z_{r-1,m}),
 \quad Y_m=Z_{r,m},\quad
 \chi_m=\prod_{j=1}^{r-1}Z_{j,m}.                                 \tag{3.3}
\]

The first and second faces are literal translates:

\[
 \chi_mX_m=\prod_{j=0}^{r-1}Z_{j,m},\qquad
 \chi_mY_m=\prod_{j=1}^{r}Z_{j,m}.                                \tag{3.4}
\]

Their expectations are equal by stationarity.  Suppose they tend to
\(\rho\) and order \(<r\) already mixes.  Every proper Walsh coefficient
of each face then tends to zero, so finite-table convergence gives

\[
 \|\mathbb E(X_m\mid A_m)-\rho_m\chi_m\|_2\to0,
 \qquad
 \|\mathbb E(Y_m\mid A_m)-\rho_m\chi_m\|_2\to0,                  \tag{3.5}
\]

where \(\rho_m=\mathbb E(\chi_mX_m)=\mathbb E(\chi_mY_m)\to\rho\).
Also \(\mathbb E(X_mY_m)\to0\) by ordinary twofold mixing, since the
petal gap is \(r|D_m|\).  Applying (1.7) yields the exact necessary ledger

\[
 \liminf_m \mathbb E\left|
 \mathbb E(X_mY_m\mid A_m)
 -\mathbb E(X_m\mid A_m)\mathbb E(Y_m\mid A_m)
 \right|\ \geq |\rho|^2.                                         \tag{3.6}
\]

Thus same-one-\(T\) AP origin does not make the toric minor small; if the
top defect survives, it forces the opposite, a quantitatively nonvanishing
minor.  Formula (2.3) attains (3.6) exactly.  A descent mechanism must use
additional infinite-catalogue coherence to contradict this required minor.

For different role readers, (3.4) is no longer a cancellation of identical
overlap variables: at time \(a_m+jD_m\), the two faces read \(f_j\) and
\(f_{j-1}\).  Conditioning on the full state at each common time preserves
literal provenance, but (3.5) need not reduce to one character \(\chi_m\).
This is an additional role-alignment obstruction, not suppressed in the
classification below.

The collision table also explains the provenance error in taking a
conditional fibre product of a limiting joining: one may always manufacture
two conditionally independent replicas over a common limiting core, but the
replicas then have duplicated coordinates.  Unless (3.1) holds at the
finite graph stages, they are not two off-diagonal configurations of the
same scalar orbit.

## 4. Current theorem-strength classification

The proved implication is:

> **Toric overlap criterion.**  At a least failed order \(r\), if every
> persistent pure-top row can be promoted, along the full ordinary row, to
> two literal one-orbit \(r\)-faces sharing \(r-1\) physical sites, with
> escaping petals and vanishing \(L^1\) conditional table minor, then that
> row factors by (1.5) and twofold mixing.

The first unresolved assertion is precisely the promotion in the quoted
criterion.  It is **target-sufficient but not presently derived from the
target's hypotheses**.  In its literal-overlap form it is stronger than the
target for a particular row, because generic signed shapes fail the exact
collision requirement (3.2) even in systems already mixing of all orders.
A weakened assertion producing an approximate common core with a controlled
minor would still be order-descent strength: (2.1)--(2.6) prove that no
identity of arbitrary proper-product probability models supplies the
control.

## 5. A genuine one-\(T\), finite-catalogue completion

The static stress (2.1) can be realized exactly as a finite orbit block of a
mixing automorphism.  This rules out any purported *finite-stage* identity
that would force the toric minor to vanish merely because the coordinates
come from one scalar orbit.

Fix \(r\geq3\), \(K\geq1\), and
\((K+1)|\rho|<1\).  On signs
\(z_0,\ldots,z_{r+K-1}\), put

\[
 C_j(z)=\prod_{i=0}^{r-1}z_{j+i}\quad(0\leq j\leq K)
\]

and define

\[
 \Omega_{r,K,\rho}(z)
 =2^{-(r+K)}\left(1+\rho\sum_{j=0}^{K}C_j(z)\right).               \tag{5.1}
\]

This law has full support by the displayed bound.  Its only nonconstant
Walsh coefficients are

\[
 \mathbb E_{\Omega}C_j=\rho\quad(0\leq j\leq K).                  \tag{5.2}
\]

In particular every set of fewer than \(r\) sites is fair product.  The
marginal on any \(r+1\) consecutive coordinates supporting adjacent
characters \(C_j,C_{j+1}\) is exactly (2.1): its two order-\(r\) faces have
coefficient \(\rho\), its two petals have correlation zero, and its
conditional toric defect is \(-\rho^2\).

The prefix and suffix marginals of length \(r+K-1\) in (5.1) agree after
reindexing.  Marginalizing the last sign deletes only \(C_K\); marginalizing
the first deletes only \(C_0\).  Therefore (5.1) is the stationary
\((r+K)\)-block law of the canonical order-\((r+K-1)\) Markov chain:

\[
 P(z_{r+K-1}\mid z_0,\ldots,z_{r+K-2})
 =\frac{\Omega_{r,K,\rho}(z_0,\ldots,z_{r+K-1})}
 {\Omega^-_{r,K,\rho}(z_0,\ldots,z_{r+K-2})}.                     \tag{5.3}
\]

Here \(\Omega^-\) is the common prefix marginal.  Every allowed de Bruijn
edge has positive probability.  The state chain on
\(\{-1,1\}^{r+K-1}\) is irreducible and has a positive self-loop, hence is
primitive.  Its two-sided path shift \(R\) is an invertible
probability-preserving automorphism mixing of all finite orders.

For \(K=1\), (5.3) is especially transparent.  With
\(A=\prod_{i=1}^{r-1}z_i\), it reads

\[
 P(z_r\mid z_0,\ldots,z_{r-1})
 =\frac{1+\rho A(z_0+z_r)}{2(1+\rho Az_0)}.                       \tag{5.4}
\]

This is strictly between zero and one when \(2|\rho|<1\), and its exact
\((r+1)\)-block law is (2.1).

One can place the catalogue at an arbitrarily large *fixed* physical gap
\(D\).  Take \(D\) independent copies of the path system and set

\[
 T_D(\omega_0,\ldots,\omega_{D-1})
   =(\omega_1,\ldots,\omega_{D-1},R\omega_0).                     \tag{5.5}
\]

Then \(T_D^D=R^{\times D}\).  Thus \(T_D\) mixes of all orders: on a
putative bad row, pass to one of the finitely many constant residue patterns
modulo \(D\) and apply all-order mixing of \(T_D^D\).  If
\(F(\omega)=\omega_0(0)\), then

\[
 (F,F\circ T_D^D,\ldots,F\circ T_D^{(r+K-1)D})
 \quad\hbox{has law }\Omega_{r,K,\rho}.                            \tag{5.6}
\]

This is a genuine one-automorphism orbit realization at each fixed
catalogue, not a persistent bad row.  The automorphism (and its finite-state
memory/lane count) is allowed to change with \(D\).  Since each fixed
\(T_D\) is all-order mixing, it cannot retain (5.6) along gaps tending to
infinity.  What remains special in the Rokhlin problem is one fixed \(T\),
one fixed family of readers, and an infinite escaping catalogue with a
uniform nonzero defect.

## 6. Why a third remote anchor does not force the minor

Taking \(K=2\) in (5.1), for \(3|\rho|<1\), gives three consecutive
overlapping order-\(r\) faces \(C_0,C_1,C_2\), each with top coefficient
\(\rho\), while every fewer-than-\(r\)-site marginal is product.  Each of
the two adjacent two-face marginals still has

\[
 \mathbb E(z_jz_{j+r})=0,
 \qquad D_j=-\rho^2.                                               \tag{6.1}
\]

Section 5 realizes this exact three-anchor table in one primitive Markov
shift, and at any prescribed finite physical gap by (5.5).  More generally,
(5.1) handles every fixed number \(K+1\) of anchors when
\((K+1)|\rho|<1\).

The reason lower-order mixing cannot remove (6.1) is visible in the
conditioning identity itself.  Testing \(D_j=0\) against an arbitrary
function of the common \((r-1)\)-block is an assertion about the whole
\((r+1)\)-site union.  Least-order induction controls configurations with
fewer than \(r\) separated sites, not this union.  Adding a disjoint remote
copy only raises the physical arity.  Adding an adjacent literal copy is
possible only under the arithmetic collision condition in Section 3, and
even then (5.1) shows that any fixed finite overlap chain is compatible with
the complete lower-order ledger.

There is no hidden contradiction with an arbitrarily long chain at one
fixed \(\rho\): the elementary positive stress (5.1) requires
\((K+1)|\rho|\leq1\).  Any argument extracting unboundedly many useful
overlaps at fixed strength would be a genuinely new recurrence/capacity
input.  Arbitrary signed separated rows supply no such overlaps.

## 7. Biased finite alphabets: Hoeffding-coordinate form

The sign model is a stress sector, not a claim that every least-order defect
is binary parity.  The exact descent lemma (1.1)--(1.2) is alphabet-free.
Here is its finite-alphabet pure-top form.

Let \((A_i,\mu_i)\) be finite probability spaces and choose bounded real
coordinates \(h_i\) with
\(\mathbb E_{\mu_i}h_i=0\), \(\mathbb E_{\mu_i}h_i^2=1\).  Put
\(H=\prod_{i=1}^{r-1}h_i(A_i)\), and choose similarly normalized petal
coordinates \(h_X,h_Y\).  Relative to the product base law, consider

\[
 1+\alpha Hh_X+\beta Hh_Y+\tau h_Xh_Y.                            \tag{7.1}
\]

A sufficient full-support condition is

\[
 |\alpha|\|Hh_X\|_\infty+|\beta|\|Hh_Y\|_\infty
   +|\tau|\|h_Xh_Y\|_\infty<1.                                  \tag{7.2}
\]

Every proper subface of either selected order-\(r\) face is product, while

\[
 \mathbb E(h_X\mid A)=\alpha H,\qquad
 \mathbb E(h_Y\mid A)=\beta H,\qquad
 \mathbb E(h_Xh_Y\mid A)=\tau.                                   \tag{7.3}
\]

Consequently the conditional covariance in these coordinates is

\[
 D_h=\tau-\alpha\beta H^2,
 \quad \mathbb E(h_Xh_Y)=\tau,
 \quad \mathbb E\{\mathbb E(h_X\mid A)\mathbb E(h_Y\mid A)\}
       =\alpha\beta.                                               \tag{7.4}
\]

Taking \(\tau=0\) and small nonzero \(\alpha,\beta\) gives the same exact
obstruction as (2.1), now for biased alphabets.  The true conditional fibre
product instead has density

\[
 (1+\alpha Hh_X)(1+\beta Hh_Y),                                   \tag{7.5}
\]

whose cross term is the core-dependent
\(\alpha\beta H^2h_Xh_Y\).  Thus replacing (7.1) by (7.5) is additional
gluing information, not a consequence of vanishing proper Hoeffding
projections.

## 8. Least-failed-order and convergence audit

Assume \(T\) is invertible, probability preserving, and twofold mixing.  If
the desired conclusion fails, let \(r\geq3\) be its least failed order.
There are bounded readers \(f_0,\ldots,f_{r-1}\), a signed separated row,
and (after choosing a bad subsequence) a fixed \(\epsilon>0\) such that the
order-\(r\) defect has modulus at least \(\epsilon\).  Expanding
\(f_i=\int f_i+f_i^\circ\), every term involving fewer than \(r\) centered
readers tends to zero by the least-order hypothesis on the inherited signed
subrow.  Hence the full centered moment alone retains the defect.

If an origin-valid toric promotion supplied (1.4)--(1.6) for that centered
moment, ordinary twofold mixing of the escaping petals would contradict
(1.5).  This closes order \(r\).  Induction beginning at order two would
then close every finite order.  The argument applies to a bad subsequence
only as the standard contradiction to failure of an ordinary limit; it
contains no Cesaro average, density-one replacement, ultrafilter, or final
subsequence-only conclusion.

All gap statements use absolute differences.  A common translation and a
finite permutation may normalize or order a chosen subsequence, but no
one-sided assumption enters (1.1), (3.1), or the mixing of the petals.  No
quantitative rate is compared: the two required ordinary limits are simply
\(\mathbb E|D_m|\to0\) and \(\mathbb E(X_mY_m)\to0\).

## 9. Final boundary

The operation succeeds exactly once the conditional toric minor of a
literal shared-core orbit catalogue tends to zero.  The first inference

\[
 \text{proper-product subfaces + one-source graph origin}
 \quad\Longrightarrow\quad
 \text{vanishing shared-core toric minor}
\]

is false at every fixed finite catalogue, even for a primitive finite-state
mixing Markov shift, by Sections 5--6.  What those countermodels do not
provide is the same fixed automorphism/readers at infinitely many escaping
scales with a uniform defect.  Conversely, an arbitrary limiting
proper-product joining or its chosen conditional fibre product does not
provide the finite physical collisions (3.1).

Accordingly, the first unresolved step is an **origin-sensitive,
infinite-catalogue toric gluing theorem**: from one fixed scalar orbit and
one persistent arbitrary signed row, manufacture either

1. literal/approximate shared cores and escaping petals with
   \(\mathbb E|D_m|\to0\), or
2. directly a fixed lower-order correlation of size bounded below by a
   function of the top defect.

Deriving either alternative under qualitative mixing is theorem-strength:
combined with least-order induction it proves the target.  Literal
\((r-1)\)-site overlaps are stronger than necessary and fail for generic
shapes, so a viable revision must be approximate and must retain the
same-one-\(T\) collision/provenance ledger.  Static toric geometry, a third
anchor, or any finite catalogue cannot supply it.

## 10. Verification and frozen checker

`verify_r662_independent_order_descent.py` uses exact `Fraction` arithmetic
to check:

* every Walsh coefficient and conditional determinant in (2.1)--(2.5),
  including the exact feasibility interval (2.6);
* the corrected bounded-coefficient inequality (1.7), by exhaustive and
  seeded-random exact rational conditional tables, together with the
  excluded \(\alpha=\beta=3\) regression and the general bound (1.8);
* a genuinely biased finite-alphabet Hoeffding example for (7.1)--(7.4);
* the positive- and negative-displacement collision criterion (3.2) by
  exhaustive finite regression;
* the complete Fourier ledger of (5.1), prefix/suffix consistency,
  stationarity and primitivity of (5.3), every adjacent stress marginal,
  and the lane identity \(T_D^D=R^{\times D}\).

The frozen verification commands are

```text
python3 -m py_compile verify_r662_independent_order_descent.py
./verify_r662_independent_order_descent.py
```

with output

```text
R-662 robust-bound, toric, tau-family, biased-Hoeffding, collision, Markov, and lane checks passed
```

The checker was frozen before hashing.  Its SHA-256 is

```text
4dffe8dc9e1d07b75f4dfb716c5e79889f306accd2a1f56f72b47482ff13906a  verify_r662_independent_order_descent.py
```
