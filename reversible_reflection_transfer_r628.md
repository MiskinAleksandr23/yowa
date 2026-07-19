# R-628 — Reversible envelopes, positive reverse joinings, and the chirality wall

**Status.**  This note proves an exact rigidity theorem for reflection-positive
reverse joinings and audits whether a least-order off-diagonal defect produces
one.  The universal reversible envelope preserves and reflects every mixing
order, but the graph defect enters its reverse joining in an off-diagonal
chirality sector.  That sector is necessarily Hilbert-indefinite.  Thus the
rigidity theorem is a genuine sufficient endpoint, while positivity of the
originating reverse channel is the unresolved order-descent step.  No full
multiple-mixing conclusion is claimed here.

## 1. Conventions and the reversible envelope

Let (T) be an invertible p.m.p. automorphism of ((X,\mu)).  Put

\[
 S=T\times T^{-1}\quad\hbox{on }Z=X\times X,
 \qquad J(x,y)=(y,x).
\]

Then

\[
 J^2=I,\qquad JSJ=S^{-1}.                                      \tag{1.1}
\]

For all operator identities below use (Uf=f\circ T), and take the complex
inner product linear in its first variable.

For an integer (q\ge2), `mixing of order q` below always means ordinary
convergence along every signed tuple whose pairwise differences escape.

### Proposition 1.1 (preservation and reflection, at every fixed order)

For every finite (q\ge2),

\[
 T\text{ is mixing of order }q
 \quad\Longleftrightarrow\quad
 T\times T^{-1}\text{ is mixing of order }q.                  \tag{1.2}
\]

#### Proof

The reverse implication follows by projecting to the first coordinate.  For
the forward implication, (T^{-1}) is order-(q) mixing because replacing
all times by their negatives preserves pairwise separation.  For rectangles
(A_i\times B_i), the correlation for (S) factors exactly into the
order-(q) correlations of (T) at the given row and of (T) at the
negated row.  Both converge to their product marginals.  Finite linear
combinations of rectangles are dense in (L^1(\mu^2)).  For indicators,

\[
 \left|\mu^2\!\left(\bigcap_i S^{-n_i}C_i\right)
      -\mu^2\!\left(\bigcap_i S^{-n_i}D_i\right)\right|
 \le \sum_i\mu^2(C_i\triangle D_i),                            \tag{1.3}
\]

uniformly in all signed times.  The same estimate controls the products of
marginals.  Rectangle approximation therefore proves (1.2) for all
measurable sets.  \(\square\)

Consequently the full Rokhlin assertion is equivalent to its restriction to
reversible mixing automorphisms.  This equivalence is exact, but by itself is
only a change of category.

## 2. The natural reflection form is positive but rank one

Write (R_c=S^cJ).  Then (R_c^2=I) and (R_cSR_c=S^{-1}).  On complex
functions define the anti-linear reflection

\[
 \Theta_cF=\overline{F\circ R_c}.                              \tag{2.1}
\]

Let \(\mathcal H_x=L^2(X)\otimes1\subset L^2(Z)\), the chiral first-copy
algebra.

### Proposition 2.1 (rank-one Osterwalder--Schrader form)

For every (c\in\mathbb Z) and (F,G\in\mathcal H_x),

\[
 \int_Z F\,\Theta_cG\,d\mu^2
   =\left(\int_XF\,d\mu\right)
      \overline{\left(\int_XG\,d\mu\right)}.                 \tag{2.2}
\]

In particular the form is positive, but its OS quotient is one-dimensional.

#### Proof

If (G=G(x)), then

\[
 \Theta_cG(x,y)=\overline{G(T^cy)}.
\]

The two coordinates are independent and (T) preserves \(\mu\), giving
(2.2).  Every centered chiral function is consequently a null vector of the
form.  \(\square\)

There is no universal extension of this positive form to the full doubled
algebra.  At (c=0), for a nonconstant real (a\in L^2(X)),

\[
 F(x,y)=a(x)-a(y),\qquad \Theta_0F=-F,
\]

so

\[
 \int F\Theta_0F\,d\mu^2=-\|F\|_2^2<0.                       \tag{2.3}
\]

Thus reversibility is not reflection positivity of the whole dynamical
algebra.

## 3. Exact square identity and its quantifier audit

For bounded (f_0,\ldots,f_{r-1}) and an arbitrary signed row
\(n=(n_0,\ldots,n_{r-1})\), put

\[
 C(n)=\int_X\prod_i f_i(T^{-n_i}x)\,d\mu(x),
 \qquad F_n(x,y)=\prod_i f_i(T^{-n_i}x).                       \tag{3.1}
\]

Then for every integer (c),

\[
 \int_Z F_n\,\Theta_{2c}F_n\,d\mu^2=|C(n)|^2.                \tag{3.2}
\]

Expanded as a correlation of (S), the first (r) roles occur at the
times (n_i) with readers (f_i\circ\operatorname{pr}_x); the reflected
roles occur at the times (2c-n_i) with readers
\(\overline{f_i}\circ\operatorname{pr}_y).

If (n(m)) is pairwise separated, choose (c_m) so large that

\[
 \min_{i,j}|2c_m-n_i(m)-n_j(m)|\longrightarrow\infty.         \tag{3.3}
\]

For example, after setting (M_m=1+\max_i|n_i(m)|), any integer
(c_m>3M_m+m) works.  The combined (2r)-tuple is then pairwise separated:
differences inside either reflected half are the old differences, and cross
differences are controlled by (3.3).

This identity retains arbitrary negative and interlaced original rows, and
it uses ordinary rather than Cesaro convergence.  It nevertheless raises the
arity from (r) to (2r).  Moreover, applying twofold mixing to the two
large reflected blocks is tautological: for each fixed (m), (2.2) already
says that their correlation is the product of their block means, and the
unknown block mean is exactly (C(n(m))), not
\(\prod_i\int f_i\,d\mu\).  No uniformity issue can change this identity.

## 4. A rigidity theorem for positive reverse joinings

The following endpoint is the strongest surviving lemma of this route.

### Theorem 4.1 (positive reverse-intertwiner rigidity)

Let (U) be a unitary with

\[
 \operatorname{Fix}(U^2)=\mathbb C1.                              \tag{4.0}
\]

(In particular, (U) may be the Koopman unitary of a weakly mixing
invertible probability automorphism.)  Suppose
(K\in\mathcal B(L^2)\) is Hilbert-positive,

\[
 K=K^*,\qquad \langle Kf,f\rangle\ge0,
\]

and satisfies the reverse intertwining equation

\[
 KU=U^{-1}K.                                                  \tag{4.1}
\]

Then the range of (K) is contained in the constants.  If in addition
(K) is a Markov operator with (K1=1), then

\[
 K=\Pi,                                                       \tag{4.2}
\]

the orthogonal projection onto the constants.

#### Proof

Equation (4.1) also gives (UK=KU^{-1}).  Hence

\[
 K^2U=K(U^{-1}K)=(KU^{-1})K=UK^2.                            \tag{4.3}
\]

Because (K\ge0), (K=(K^2)^{1/2}).  Functional calculus in the commutant
of (U) applied to (4.3) shows that (KU=UK).  Combining this with (4.1)
gives

\[
 (U-U^{-1})K=0,\qquad U^2K=K.                                \tag{4.4}
\]

Hypothesis (4.0) now shows that the range of (K) is constant.  If
(K1=1), self-adjointness gives
\(Kf=\langle f,1\rangle1\), proving (4.2).  \(\square\)

### Corollary 4.2 (reflection-positive reverse joinings are product)

Let \(\rho\) be a joining of two copies of \((X,\mu)\), invariant under
\(T\times T^{-1}\), and symmetric under coordinate swap.  Define its
Markov operator by

\[
 \langle Kf,g\rangle
   =\int f(x)\overline{g(y)}\,d\rho(x,y).                       \tag{4.5}
\]

If \(\rho\) is reflection positive on the first coordinate, i.e.

\[
 \int f(x)\overline{f(y)}\,d\rho(x,y)\ge0
 \quad\text{for every }f\in L^2(\mu),                          \tag{4.6}
\]

then \(\rho=\mu\otimes\mu\).

#### Proof

Swap symmetry makes (K) self-adjoint, (4.6) makes it Hilbert-positive,
and invariance under (T\times T^{-1}) gives (KU=U^{-1}K) (with either
standard Koopman convention after reversing all displayed powers).  The
operator is Markov.  Theorem 4.1 gives (K=\Pi), which is exactly the
product joining.  \(\square\)

The distinction between **order positivity** (a Markov kernel sends
nonnegative functions to nonnegative functions) and **Hilbert positivity**
\(\langle Kf,f\rangle\ge0\) is essential.  Every joining gives the first;
only reflection-positive joinings give the second.

## 5. Folding a genuine higher joining: exact orientation

Let \(\lambda\) be an (r)-fold off-diagonal cluster of (T), invariant
under (T^{\times r}), with every proper marginal equal to product.  On
\(Z^r=(X\times X)^r\), form

\[
 \Lambda=\lambda_x\otimes\mu_y^r.                              \tag{5.1}
\]

This is invariant under (S^{\times r}).  Split the roles into nonempty
proper sets (I,J), and apply the flip (J(x_j,y_j)=(y_j,x_j)) to every
role in the second block.  The resulting two-block law has product
marginals and is invariant under

\[
 S^{\times I}\times (S^{\times J})^{-1}.                       \tag{5.2}
\]

Thus it gives a genuine **directed** reverse Markov channel.  Countable
Cartesian powers can equalize unequal block sizes without changing this
statement.

The full defect survives, but in different chirality sectors.  If the
roles have first been homogenized to one centered sign (G), set

\[
 h_x=\prod_{i\in I}G(x_i),\qquad h_y=\prod_{i\in I}G(y_i),
\]

and use the analogous functions in the other block.  The folded channel
pairs (h_x) on the first block with (h_y) on the second block.  It does
not pair (h_x) with the same (h_x).

To obtain a self-adjoint channel with both off-diagonal chirality entries,
(5.1) alone is not enough.  Put independent copies of \(\lambda\) in both
the (x)- and (y)-coordinates, identify the two (possibly padded) block
systems, and symmetrize the folded coupling with its transpose.  Provided
the real coefficient is not canceled by that transpose, its compression on
the span of \(h_x,h_y\), after harmless normalization, is

\[
 \begin{pmatrix}0&\rho\\ \overline\rho&0\end{pmatrix},         \tag{5.3}
\]

where \(\rho\ne0\) is the top defect.  Its eigenvalues are
\(\pm|\rho|\).  Hence the reverse channel is self-adjoint and
order-positive as a Markov operator, but it is not Hilbert-positive.

The zero diagonal in (5.3) is forced by the proper-product marginals: a
same-chirality quadratic entry omits at least one role from one of the two
independent chiral clusters.  Therefore the simplest possible use of
Corollary 4.2 is excluded by an exact negative direction, not by a missing
estimate.

More generally, if (A\ge0) and
\(\langle Ae,e\rangle=0\), then (A^{1/2}e=0), hence (Ae=0).
Thus no finite or countable zero-diagonal chirality completion can be
positive while retaining a nonzero cross entry.

## 6. Finite parity stress and why Fourier positivity does not repair it

For even (r=2k), the pure-top law

\[
 \nu_\theta(z)=2^{-r}\left(1+\theta\prod_{i<r}z_i\right),
 \qquad 0<\theta<1,                                           \tag{6.1}
\]

has every proper marginal product.  Across the ordinary (k|k) split, its
Markov operator is

\[
 K_{\rm ord}=\Pi+\theta\,|\chi\rangle\langle\chi|,             \tag{6.2}
\]

so it is Hilbert-positive.  This is the static form behind homogeneous
Fourier-square reductions.

Place two independent copies of (6.1) in the two chiral coordinates and
flip the second block as in Section 5.  On the two top characters the
reverse channel is instead

\[
 K_{\rm rev}|_{\operatorname{span}(\chi_x,\chi_y)}
   =\theta\begin{pmatrix}0&1\\1&0\end{pmatrix}.                \tag{6.3}
\]

The positive and negative eigenvectors are \(\chi_x\pm\chi_y\).  Entrywise
nonnegative Walsh coefficients, tensor squaring, and role homogenization do
not remove the negative eigenvalue.  The absolute value of (6.3) is
\(\theta I\), but it commutes with the forward Koopman action instead of
reversing it.  Taking the positive part likewise destroys (4.1).

The iid-in-time process with one-time law (6.1) is Bernoulli, reversible,
and all-orders mixing under the diagonal time shift.  It has product proper
role factors and a nonproduct full role law.  It is not asserted to be an
off-diagonal cluster of one transformation; it is an exact stress against
any static inference from diagonal mixing, role-product faces, or Fourier
positivity to (4.6).

## 7. Other attempted completions

1. **Add the identity.**  If (R) is a reversing involution, then
   ((I+R)/2\ge0), but the identity does not satisfy (IU=U^{-1}I).
   Replacing (I) by \(\Pi\) restores reverse intertwining but cannot
   dominate a nonzero negative direction on (L^2_0).
2. **Square the channel.**  For a self-adjoint reverse channel (K),
   (K^2\ge0) and commutes with (U).  It is an ordinary self-joining
   channel, not a reverse channel.  Nontrivial ordinary self-joinings of a
   mixing system are allowed.
3. **Positive part or absolute value.**  Functional calculus gives
   \(|K|=(K^2)^{1/2}\) in the forward commutant.  Neither \(|K|\) nor
   (K_+) retains the reverse equation unless (K) was already trivial.
4. **Unequal splits and countable products.**  Dummy independent roles or
   countable Cartesian powers identify the two block systems, but the
   surviving coefficient still occupies an off-diagonal two-sector
   compression of the form (5.3).
5. **Repeated Cauchy--Schwarz/reflections.**  They turn the coefficient into
   a separated (2r)-point square as in (3.2), or into (K^2) in the
   forward commutant.  Neither is evaluated by the induction hypothesis at
   the least failed order.
6. **Toeplitz versus Hankel positivity.**  Correlation squares give positive
   Toeplitz matrices ([|c(n-m)|^2]).  A reverse channel requires the
   Hankel matrices ([b(n+m)]) to be positive.  These implications differ
   even for a Bernoulli shift: for
   (f=(\xi_0+\xi_1)/\sqrt2), the squared correlations have
   (c_0^2=1,c_1^2=1/4,c_2^2=0), so the Hankel minor

   \[
     \begin{pmatrix}1&1/4\\1/4&0\end{pmatrix}
   \]

   has determinant (-1/16).  Conditional squares and CP/Gram
   completions therefore change reverse orientation to forward
   commutation.
7. **Finite or infinite orientation tags.**  The algebra behind Theorem
   4.1 gives, for any unitary (W),

   \[
      G\ge0,\quad GW=W^{-1}G\quad\Longrightarrow\quad W^2G=G. \tag{7.1}
   \]

   If an extension retains the (U)-factor, the factor projection of
   \(\operatorname{ran}G\) lies in \(\operatorname{Fix}(U^2)\); hence every
   centered factor compression is zero.  A tag can evade this only by
   canceling the base evolution so that (W^2=I), which installs a
   period-two sector instead of a mixing extension.

## 8. Exact frontier and theorem-strength classification

Corollary 4.2 would finish a folded branch if one could construct, from a
nonzero off-diagonal cluster, a nonproduct Hilbert-positive reverse joining
of a weakly mixing Cartesian power.  The literal fold constructs a
nonproduct **order-positive** reverse joining, and its top compression has a
forced negative eigenvalue.  Supplying positive same-chirality diagonal
energy while retaining (5.2) would amount to coupling a forward copy of
(T) nontrivially to a reverse copy.  For a mixing system Corollary 4.2
shows that a reflection-positive version of precisely that coupling cannot
exist.

Thus the surviving endpoint is a sharp rigidity theorem, but no mechanism
here manufactures its missing positivity without either:

* raising the arity,
* replacing reverse intertwining by ordinary commutation,
* adding a nonmixing tag, or
* assuming the desired graph-origin compatibility uniformly.

The report keeps all signed-time, ordinary-limit, factor-reflection, and
indicator-extension quantifiers explicit.  It proves no unrestricted order
descent.

## 9. Verification

`reversible_reflection_transfer_audit_r628.md` gives the independent
line-by-line orientation, cyclic/Hankel, CP, countable-product, and tag-Gram
audit.  `verify_r628_reversible_reflection.py` checks exactly, with rational
finite matrices, the rank-one chiral OS form, the positive ordinary parity
channel, the order-positive folded parity kernel, its off-diagonal top
compression and negative quadratic direction, the Bernoulli Hankel minor,
and the reverse/tag block identities.
