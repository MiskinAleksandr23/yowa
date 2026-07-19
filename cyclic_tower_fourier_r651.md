# R-651 — Cyclic Rokhlin-tower Fourier localization and the fixed-configuration obstruction

## 0. Verdict

There is an exact and useful one-row tower reduction, but the proposed
finite Fourier descent is false.

Let (T) be invertible and probability preserving, let
(f_0,\ldots,f_{r-1}) be fixed bounded readers, and let
(n_0,\ldots,n_{r-1}) be one arbitrary signed row.  Put

\[
 a=\min_i n_i,\qquad p_i=n_i-a,\qquad
 L=\max_i p_i=\max_i n_i-\min_i n_i.
\]

If (B,TB,\ldots,T^{H-1}B) is a Rokhlin tower, write

\[
 \beta=\mu(B),\qquad \delta=1-H\beta,
 \qquad \nu_B=\beta^{-1}\mu|_B.
\]

The honest cyclic level word is not normally scalar.  It is the
(L^\infty(B,\nu_B))-valued word

\[
 F_i(j,b)=f_i(T^j b),\qquad j\in\mathbb Z/H\mathbb Z.
\]

For (H>L), its cyclic pattern satisfies the exactly quantified elementary transfer
bound

\[
 \left|
 \int_X\prod_i f_i\circ T^{n_i}\,d\mu
 -{1\over H}\sum_{j\in\mathbb Z/H\mathbb Z}
       \int_B\prod_iF_i(j+p_i\bmod H,b)\,d\nu_B(b)
 \right|
 \leq 2\Bigl(\prod_i\|f_i\|_\infty\Bigr)(\delta+L\beta).
 \tag{0.1}
\]

Thus the loss is at most
(2(\prod_i\|f_i\|_\infty)(\kappa+L/H)) when the tower complement is at
most (\kappa).  The identical formula with (L) replaced by (|d|)
transfers every fixed-reader two-point correlation at lag (d).  This is
an ordinary, pointwise tail statement; no Cesaro limit occurs.

The obstruction is finite and exact.  For every (r\geq3), every gap
(D\geq1), and every (Q\geq2), there is a real sign word of length

\[
 H=rDQ
\]

over a finite probability fibre such that:

* every collection of fewer than (r) distinct cyclic levels is jointly
  independent;
* hence every proper-order correlation ledger and every nonzero-lag pair
  correlation are exactly product, while the complete pair Gram matrix is
  the identity;
* nevertheless, at the one fixed configuration
  (p_i=iD),

  \[
  {1\over H}\sum_j\mathbb E\prod_{i=0}^{r-1}F(j+iD)={1\over r}.
  \tag{0.2}
  \]

The gap (D) and the ratio (H/L=rQ/(r-1)) can tend to infinity
independently.  A role-specific parity/quasigroup word has the still
stronger top value (1) while making every pair of distinct named levels
independent.  Scalar quadratic-phase words give an asymptotic top value
of modulus one and uniform pair error (O(H^{-1/2})).  A checked primitive
LFSR gives a same-reader scalar word with pair error (O(H^{-1})) and an
exact top value one.

Consequently no dimension-free local-to-global modulus can turn even the
entire proper-order cyclic ledger, or any pair Fourier/cut/(U^2) norm
deduced from it, into control of one prescribed (r)-fold shifted
pattern.  Fourier estimates do control averages over additional internal
shift variables.  The bad row asks for one fixed internal configuration,
and replacing it by such an average would replace ordinary convergence by
a different Cesaro assertion.

These finite words are not counterexamples to multiple mixing.  They are
periodic finite models and their fibres can contain invariant secrets.
Turning successive words into restrictions of the same fixed readers in
one mixing transformation would require a new inter-tower compatibility
or pasting theorem.  The Rokhlin lemma supplies no such theorem, no
uniform mixing modulus for moving Fourier modes, and no finite-rank or
rank-one approximation.

---

## 1. Input, centering, and the ordinary mixing ledger

Write (U^nf=f\circ T^n).  At a least failed order (r\geq3), the
standard lower-order expansion permits fixed real bounded centered
readers (g_i), a number (\rho>0), and rows (n_i(m)) such that

\[
 \left|\int\prod_{i<r}U^{n_i(m)}g_i\,d\mu\right|\geq\rho,
 \qquad
 \gamma_m:=\min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty.
 \tag{1.1}
\]

Indeed, expand each original reader into its mean plus its centered part.
Every proper centered term tends to zero by lower-order mixing, so a
persistent full defect leaves a persistent fully centered term after
thinning.  Splitting real and imaginary parts first loses only a fixed
finite factor.

For a fixed ordered pair of centered readers define the ordinary mixing
tail

\[
 \omega_{ij}(R)=
 \sup_{|d|\geq R}
 \left|\int g_i\,U^d g_j\,d\mu\right|.
 \tag{1.2}
\]

Twofold mixing says exactly

\[
 \omega_{ij}(R)\longrightarrow0\qquad(R\longrightarrow\infty).
 \tag{1.3}
\]

There are only finitely many reader pairs, so their maximum has the same
property.  This is already uniform over every integer in the tail.  It is
not an average over (d), and no rate is asserted.

For the least-order induction it is useful to record the stronger proper
ledger.  For a nonempty (I\subsetneq[r]), with the minimum over an empty
pair set understood as (+\infty), put

\[
 \omega_I(R)=
 \sup_{\min_{a\ne b}|q_a-q_b|\geq R}
 \left|\int\prod_{i\in I}U^{q_i}g_i\,d\mu\right|.
 \tag{1.4}
\]

Mixing of order (|I|) gives (\omega_I(R)\to0).  A common translation
of all (q_i) is immaterial.  The supremum includes arbitrary signs and
orders.

For one row set

\[
 a_m=\min_i n_i(m),\qquad p_i(m)=n_i(m)-a_m,\qquad
 L_m=\max_i p_i(m).
 \tag{1.5}
\]

Invariance under the change of variable (y=T^{a_m}x) gives

\[
 \int\prod_iU^{n_i(m)}g_i\,d\mu
 =\int\prod_iU^{p_i(m)}g_i\,d\mu.
 \tag{1.6}
\]

The role labels need not be put in temporal order.  Formula (1.5) handles
negative, interlaced, and arbitrarily permuted times without changing a
reader.

---

## 2. Exact tower-to-cycle transfer

### Theorem 2.1 (normalized-base cyclicization)

Let (f_0,\ldots,f_{s-1}\in L^\infty(X)), let
(0\leq p_i\leq L<H), and let

\[
 B,TB,\ldots,T^{H-1}B
\]

be pairwise disjoint, with (\beta=\mu(B)>0).  Put
(\delta=1-H\beta), and normalize the base measure as
(d\nu_B=\beta^{-1}d\mu|_B).  Define

\[
 F_i(j,b)=f_i(T^jb),\qquad 0\leq j<H, b\in B,
 \tag{2.1}
\]

and extend only the level index cyclically.  Then

\[
 A_H(p;F)=
 {1\over H}\sum_{j=0}^{H-1}
 \int_B\prod_{i<s}F_i(j+p_i\bmod H,b)\,d\nu_B(b)
 \tag{2.2}
\]

satisfies

\[
 \left|\int_X\prod_{i<s}U^{p_i}f_i\,d\mu-A_H(p;F)\right|
 \leq 2M(\delta+L\beta),\qquad
 M=\prod_{i<s}\|f_i\|_\infty.
 \tag{2.3}
\]

In particular, if (\delta\leq\kappa),

\[
 |\cdots|\leq2M(\kappa+L/H).
 \tag{2.4}
\]

#### Proof

The good starting levels are (j=0,\ldots,H-L-1).  On them no shifted
point leaves the tower, so with

\[
 a_j=\int_B\prod_iF_i(j+p_i,b)\,d\nu_B(b)
\]

the contribution to the physical integral is
(\beta\sum_{j<H-L}a_j).  The physical bad set is the tower complement
plus its top (L) levels.  Its exact mass is

\[
 E_L=1-(H-L)\beta=\delta+L\beta.
 \tag{2.5}
\]

Therefore

\[
 \int_X\prod_iU^{p_i}f_i\,d\mu
 =\beta\sum_{j<H-L}a_j+R,\qquad |R|\leq ME_L.
 \tag{2.6}
\]

Write (c_j) for the artificial wrapped fibre integral in (2.2) on a
top starting level.  Then (|a_j|,|c_j|\leq M), and

\[
 A_H={1\over H}\sum_{j<H-L}a_j
      +{1\over H}\sum_{j\geq H-L}c_j.
 \tag{2.7}
\]

Since (\beta=(1-\delta)/H\leq1/H), (2.6)--(2.7) give

\[
\begin{aligned}
 |\text{physical}-A_H|
 &\leq M\left[
    (H-L)(H^{-1}-\beta)+E_L+L/H\right]\\
 &=M\left[
    \delta(1-L/H)+(\delta+L\beta)+L/H\right]\\
 &=2M(\delta+L\beta).
\end{aligned}
 \tag{2.8}
\]

This proves (2.3); use (\beta\leq1/H) for (2.4).  (\square)

The factor (2) has a transparent source.  One pays once for the physical
bad mass and once for replacing it by an artificial cyclic wrap while
renormalizing the tower mass to one.  If one keeps the subprobability
normalization (\beta\sum_j), a different but less convenient formula
results; it does not improve the local-to-global issue.

### Corollary 2.2 (signed pair transfer)

For centered real (g_i,g_j), define

\[
 C^H_{ij}(d)=
 {1\over H}\sum_{k\in\mathbb Z/H\mathbb Z}
 \int_B F_i(k,b)F_j(k+d,b)\,d\nu_B(b),
 \tag{2.9}
\]

where the second index is cyclic.  If (|d|<H), then

\[
 \left|C^H_{ij}(d)-\int g_iU^dg_j\,d\mu\right|
 \leq2\|g_i\|_\infty\|g_j\|_\infty
       (\delta+|d|\beta).
 \tag{2.10}
\]

For (d<0), translate the two offsets to ((-d,0)), or equivalently
swap their temporal order.  This proves (2.10) with no positivity
assumption on (d).

Consequently, for (R\leq|d|\leq W<H),

\[
 |C^H_{ij}(d)|
 \leq\omega_{ij}(R)
 +2\|g_i\|_\infty\|g_j\|_\infty(\delta+W\beta).
 \tag{2.11}
\]

This is the exact cyclic form of the legitimate twofold ledger.  It is a
uniform tail inherited from (1.2), not a Cesaro estimate.

### Corollary 2.3 (proper-order aperture ledger)

Assume the transformations mix through order (r-1).  If
(I\subsetneq[r]), if the offsets (q_i\in[0,W]) have minimum pairwise
gap at least (R), and if (W<H), then

\[
 \left|
 {1\over H}\sum_k\int_B\prod_{i\in I}F_i(k+q_i,b)\,d\nu_B
 \right|
 \leq \omega_I(R)
 +2\Bigl(\prod_{i\in I}\|g_i\|_\infty\Bigr)
       (\delta+W\beta).
 \tag{2.12}
\]

The same tower works simultaneously for the finitely many fixed role
subsets.  It does not give a fibrewise estimate for most (b\in B): the
left side is averaged jointly over the base and levels, and signed
cancellation prevents disintegration of (2.12).

### One-row choice of height

Given row (m) and a desired \(\eta_m>0\), first read its finite span
(L_m).  Then choose

\[
 H_m>L_m/\eta_m,\qquad \delta_m\leq\eta_m
 \tag{2.13}
\]

by the Rokhlin lemma.  Equations (2.3) and (2.12) then have error
(O(\eta_m)).  There is no height/span circle in this one-row operation:
the height is chosen after the row.

There is also no single tower here.  Both (B_m) and (H_m) depend on
the row.  A circle appears if one forms a new partition or Fourier mode
from that tower, asks qualitative mixing for the new moving object, and
then tries to enlarge the same tower beyond the resulting threshold.
Rebuilding the tower changes the object and hence changes its unknown
threshold.

---

## 3. Why the word is Hilbert-valued

Put ({\cal A}_B=L^\infty(B,\nu_B)) and
(\tau_B(h)=\int_Bh\,d\nu_B).  Each level label in (2.1) is an element of
the commutative probability algebra ({\cal A}_B), or a vector in
(L^2(B,\nu_B)).  Pair data are

\[
 \tau_B(F_i(j)F_{i'}(j')),
 \tag{3.1}
\]

whereas the desired cell uses the common-fibre multiplication form

\[
 \tau_B\left(\prod_iF_i(j+p_i)\right).
 \tag{3.2}
\]

Replacing a level by its scalar mean

\[
 a_i(j)=\tau_B(F_i(j))
 \tag{3.3}
\]

would replace (3.2) by (\prod_i a_i(j+p_i)).  There is no such identity.
The circuit example below has (a_i(j)=0) at every level and still has
the positive value (0.2).

One may cut the base into finitely many atoms and approximate each (F_i(j))
by constants on those atoms.  This produces a mixture of scalar column
words, not one scalar word.  The same column index must be retained in all
factors of (3.2).  Bounding the number of columns uniformly, deleting the
column index, or declaring the readers nearly constant on each whole
tower level is a finite-rank assumption.  The ordinary Rokhlin lemma does
not provide it.

A single high tower covering most of the space is available for every
aperiodic transformation.  Rank one requires a sequence of tower
partitions which approximates the measurable algebra.  Conflating these
statements would make the tower argument prove a property that every
aperiodic system manifestly does not have.

---

## 4. The exact local-to-global statement that would suffice

The following formulation exposes exactly the aperture supplied by
(2.12).  A still stronger complete cyclic ledger will be useful for
stating the counterexample.

For a real sign word (F:\mathbb Z/H\mathbb Z\to L^\infty(\Omega)), put

\[
 \ell_{<r}(F)=
 \max_{1\leq s<r}
 \max_{\substack{q_1,\ldots,q_s\in\mathbb Z/H\mathbb Z\\
                  q_a\ {\rm distinct}}}
 \left|\mathbb E_{k,\omega}
       \prod_{a=1}^sF(k+q_a,\omega)\right|.
 \tag{4.1}
\]

For real role words \({\bf F}=(F_0,\ldots,F_{r-1})\) satisfying
\(\|F_i\|_\infty\leq1\), an aperture \(0<R\leq W<H\), and the convention
that a one-point family has infinite minimum gap, define

\[
 \ell_{<r}^{R,W}({\bf F})=
 \max_{\varnothing\ne I\subsetneq[r]}
 \sup_{\substack{q_i\in[0,W]\cap\mathbb Z\ (i\in I)\\
       \min_{a\ne b}|q_a-q_b|\geq R}}
 \left|\mathbb E_{k,\omega}
       \prod_{i\in I}F_i(k+q_i,\omega)\right|.
 \tag{4.1a}
\]

For offsets represented by \(0\leq p_i\leq L<H\), set

\[
 g(p)=\min_{i\ne j}|p_i-p_j|,\qquad
 \Lambda_p({\bf F})=
 \mathbb E_{k,\omega}\prod_{i<r}F_i(k+p_i,\omega).
 \tag{4.2}
\]

### Hypothetical fixed-configuration descent lemma

For each (r\geq3), there is a bounded modulus
(\Phi_r(\epsilon,u,v)) such that

\[
 \Phi_r(\epsilon,u,v)\longrightarrow0
 \quad\hbox{as }(\epsilon,u,v)\longrightarrow(0,0,0),
 \tag{4.3}
\]

and, uniformly over \(H\), the probability fibre, the role words, and all
parameters satisfying \(g(p)\geq R\) and \(L\leq W<H\),

\[
 |\Lambda_p({\bf F})|
 \leq\Phi_r\left(\ell_{<r}^{R,W}({\bf F}),
                  {1\over R},{W\over H}\right).
 \tag{4.4}
\]

A proposed pair-only route restricts the maximum in (4.1a) to
\(|I|\leq2\).  The complete homogeneous ledger (4.1) is stronger than
every aperture ledger when all \(F_i=F\).  Both the all-proper and
pair-only versions of (4.4) will be false.

Why would (4.4) suffice?  First normalize the fixed readers so that
\(\|g_i\|_\infty\leq1\); the nonzero fixed rescaling only changes \(\rho\).
Apply Theorem 2.1 to (1.1), choose
(\delta_m+L_m/H_m\to0), and use (2.12).  The cyclic top moment stays at
least (\rho-o(1)), while Corollary 2.3 makes
\(\ell_{<r}^{\gamma_m,L_m}({\bf F}^{(m)})=o(1)\),
\(\gamma_m\to\infty\), and \(L_m/H_m\to0\).  Formula (4.4) would force
the top moment to zero.  This is exactly the desired least-order
contradiction.

Uniformity in (H) and fibre complexity is essential.  A bound whose
constant can grow arbitrarily with the tower height, number of base
atoms, or a mixing threshold of a tower-dependent Fourier mode gives no
conclusion along (2.13).  Such dependence is precisely the missing
quantitative hypothesis.

The next section sets every \(F_i=F\) and disproves (4.4) with the
stronger identity \(\ell_{<r}(F)=0\).
The circuit words are signs and hence belong to the normalized unit-ball
class, so they refute the universal normalized modulus just stated.

---

## 5. Homogeneous binary circuit words: every proper ledger is exact

Fix

\[
 r\geq3,\qquad D\geq1,\qquad Q\geq2,\qquad H=rDQ.
 \tag{5.1}
\]

Let the binary coordinate index be

\[
 E=\{(q,t,u):0\leq q<Q, 0\leq t<D, 0\leq u<r-1\},
 \tag{5.2}
\]

and let (Omega=\mathbb F_2^E) have uniform measure.  Denote the standard
basis of the dual space by (e_{q,t,u}).

Every level (j\in\{0,\ldots,H-1\}) has a unique representation

\[
 j=qrD+sD+t,\qquad
 0\leq q<Q,\quad 0\leq s<r,\quad 0\leq t<D.
 \tag{5.3}
\]

Define its nonzero label vector by

\[
 v_j=
 \begin{cases}
 e_{q,t,s},&0\leq s<r-1,\\[2mm]
 \displaystyle\sum_{u=0}^{r-2}e_{q,t,u},&s=r-1,
 \end{cases}
 \tag{5.4}
\]

and define the real sign

\[
 F(j,\omega)=(-1)^{\langle v_j,\omega\rangle}.
 \tag{5.5}
\]

The pair ((q,t)) is a cell.  Its (r) labels are

\[
 e_{q,t,0},\ldots,e_{q,t,r-2},
 \quad e_{q,t,0}+\cdots+e_{q,t,r-2}.
 \tag{5.6}
\]

### Lemma 5.1 (direct-sum circuit ledger)

Every set of fewer than (r) distinct vectors among the (v_j) is
linearly independent.  The only dependence supported inside one cell is
the sum of all its (r) vectors.

#### Proof

Inside one cell, a selection not containing the last vector is a
selection of distinct basis vectors.  If it contains the last vector but
omits at least one basis vector, the coefficient of any omitted basis
coordinate remains one in the sum of the selected vectors.  Thus every
proper selection from that cell is independent, while the sum of all
(r) displayed vectors is zero.

Different cells use disjoint coordinate sets in (5.2).  A linear relation
therefore splits into separate relations in the direct sum of the cell
spaces.  Fewer than (r) vectors cannot contain a full cell circuit, so
every cell component is trivial.  (\square)

For binary characters,

\[
 \mathbb E_\omega\prod_{j\in J}F(j,\omega)
 =\mathbf1_{\{\sum_{j\in J}v_j=0\}}.
 \tag{5.7}
\]

Lemma 5.1 and the standard character criterion therefore prove more than
vanishing moments:

\[
 \text{any fewer than \(r\) distinct level signs are jointly iid fair.}
 \tag{5.8}
\]

In particular,

\[
 \ell_{<r}(F)=0,\qquad
 \mathbb E_{j,\omega}F(j,\omega)F(j+d,\omega)=0
 \quad(d\not\equiv0\pmod H).
 \tag{5.9}
\]

### Lemma 5.2 (the fixed shifted pattern)

For (p_i=iD),

\[
 \Lambda_p(F)={1\over r}.
 \tag{5.10}
\]

#### Proof

Write the starting level as in (5.3).  Adding (D) advances the segment
index and leaves (t) unchanged.

If (s=0), the (r) levels

\[
 j,j+D,\ldots,j+(r-1)D
\]

are exactly all (r) labels of the cell ((q,t)).  Their vector sum is
zero by (5.6), so their sign product is one for every (\omega).

If (1\leq s<r), cyclic wrap splits those (r) levels into a nonempty
proper tail of cell ((q,t)) and a nonempty proper head of cell
((q+1\bmod Q,t)).  Because (Q\geq2), these are distinct cells even
when (q=Q-1).  Lemma 5.1 says that each cell component of the total
vector sum is nonzero, and the components lie in disjoint coordinate
summands.  Hence the total sum is nonzero and the fibre expectation is
zero.

Exactly one of the (r) possible segment starts has value one.  Averaging
over (q,t,s) gives (1/r).  \(\square\)

Here

\[
 g(p)=D,\qquad L=(r-1)D,\qquad {L\over H}={r-1\over rQ}.
 \tag{5.11}
\]

Letting (D,Q\to\infty) contradicts (4.3)--(4.4).  It also defeats an
aperture version, because (5.8) holds for every distinct cyclic level,
not merely for offsets in the prescribed span.

The construction is an (r)-column binary circuit, or a minimal MDS-like
secret-sharing cell, placed in a direct sum and ordered around a cycle.
It is homogeneous: all roles use the same one-bit reader (F).

---

## 6. Exact pair Fourier and cut computations

Regard (F_j=F(j,\cdot)) as a vector in (L^2(\Omega)).  Equations
(5.7)--(5.9) give the complete Gram matrix

\[
 \langle F_j,F_k\rangle=\delta_{jk}.
 \tag{6.1}
\]

Thus no unrecorded pair correlation is hiding in the example.

With normalized Fourier transform

\[
 \widehat F(\xi)={1\over H}\sum_{j=0}^{H-1}
       F_j e^{-2\pi i\xi j/H},
 \tag{6.2}
\]

one has exactly

\[
 \langle\widehat F(\xi),\widehat F(\eta)\rangle
 ={1\over H}\mathbf1_{\{\xi=\eta\}},
 \qquad
 \|\widehat F(\xi)\|_2=H^{-1/2}.
 \tag{6.3}
\]

The cyclic autocorrelation is

\[
 C(d)=\mathbb E_j\langle F_j,F_{j+d}\rangle
 =\mathbf1_{\{d=0\}}.
 \tag{6.4}
\]

Consequently the correlation (U^2)-quantity and normalized Gram cut norm
are

\[
 \left({1\over H}\sum_d|C(d)|^2\right)^{1/4}=H^{-1/4},
 \tag{6.5}
\]

\[
 \|G\|_{\square,H}:=
 {1\over H^2}\sup_{|a_j|,|b_k|\leq1}
 \left|\sum_{j,k}a_jb_k\langle F_j,F_k\rangle\right|
 ={1\over H}.
 \tag{6.6}
\]

Both tend to zero, while (5.10) stays (1/r).  Deleting the diagonal
makes the Gram cut norm exactly zero.

For scalar or commutative-algebra-valued words, Fourier inversion gives

\[
 \Lambda_p(F_0,\ldots,F_{r-1})
 =\sum_{\xi_0+\cdots+\xi_{r-1}=0}
 e^{2\pi i\sum_i\xi_i p_i/H}
 \tau\left(\prod_i\widehat F_i(\xi_i)\right),
 \tag{6.7}
\]

up to the harmless sign convention in (6.2).  Pair correlations control
only inverse Fourier transforms of the same-frequency Gram products

\[
 \tau(\widehat F_i(\xi)\overline{\widehat F_j(\xi)}).
 \tag{6.8}
\]

The fixed top pattern uses the full zero-sum frequency tensor in (6.7).
Small individual Fourier vectors do not help: there are (H^{r-1})
zero-sum frequency tuples, and the common-fibre multiplication form is
not bounded by the pair Gram ledger in a dimension-free way.

There is an earlier aperture obstruction as well.  Corollary 2.2 controls
cyclic lags only up to \(W\) with error \(O(W/H)\), whereas a complete
discrete Fourier transform uses all \(H\) lags.  Taking \(W\) comparable
to \(H\) makes the tower-boundary error order one; increasing \(H\) does
not make \(W/H\) small when \(W=H\).  Chopping a taller tower into cyclic
blocks only replaces \(H\) by the block length and leaves the same ratio.
The circuit example is stronger than this aperture objection because its
pair ledger is exact at every nonzero cyclic lag.

### Fixed versus averaged internal shifts

The average over (j) in (\Lambda_p) is only a common translate of the
one fixed shape.  It is forced by stationarity and retains (5.10).

If the internal offsets are instead averaged independently, put

\[
 \overline F(\omega)=H^{-1}\sum_jF(j,\omega).
\]

Then

\[
 \mathbb E_{p_1,\ldots,p_{r-1}}
 \mathbb E_{j,\omega}
 F(j,\omega)\prod_{i=1}^{r-1}F(j+p_i,\omega)
 =\mathbb E_\omega(\overline F)^r.
 \tag{6.9}
\]

By (6.1), (|\overline F\|_2^2=1/H), and
(|\overline F|\leq1), so

\[
 \left|\mathbb E_\omega(\overline F)^r\right|\leq{1\over H}.
 \tag{6.10}
\]

Thus an internal-shift Cesaro average is small in the very example whose
one prescribed shape is large.  Generalized von Neumann and Gowers-norm
arguments naturally estimate expressions like (6.9), not the point mass
at (p_i=iD).  Substituting (6.9) for the bad row would change the
quantifier of the problem.

---

## 7. Role-specific parity/quasigroup word with top value one

This simpler model isolates exactly what a pair-only ledger cannot see.
Let (H\geq2), let (p_0,\ldots,p_{r-1}) be distinct modulo (H), and
let

\[
 \{Z_{a,j}:0\leq a<r-1, j\in\mathbb Z/H\mathbb Z\}
 \tag{7.1}
\]

be independent fair signs.  Define role words

\[
 F_a(j)=Z_{a,j}\quad(a<r-1),
 \tag{7.2}
\]

\[
 F_{r-1}(j)=
 \prod_{a=0}^{r-2}Z_{a,j-p_{r-1}+p_a}.
 \tag{7.3}
\]

Then, for every common translate (k),

\[
 \prod_{i=0}^{r-1}F_i(k+p_i)=1.
 \tag{7.4}
\]

Every named variable in (7.2)--(7.3) is a nonzero binary character of the
independent coordinates.  Any two distinct named variables have distinct
character masks: two source variables use different coordinates; two
last-role variables at different levels shift every track; and a last-role
mask has (r-1\geq2) coordinates, so it cannot equal a source mask.
Over (\mathbb F_2), two distinct nonzero characters are linearly
independent.  Hence every pair of distinct named variables is exactly
independent.

Moreover, at the prescribed row every proper role subtuple is jointly
independent.  If it omits the last role, this is immediate from the
source coordinates.  If it includes the last role but omits source role
(a), the (Z_{a,k+p_a}) coordinate in (7.3) remains unpaired in every
nonempty character product involving the last role.  The binary character
criterion proves product law.

The claim is deliberately limited.  Arbitrary larger collections from
several translated rows can contain parity relations, and the finite
level cycle has exact returns at multiples of (H).  The model is not a
mixing process and is not asserted to satisfy every block-reader ledger.
It satisfies the complete pair ledger and every proper named algebra of
the one prescribed row, which is exactly enough to refute a pair-only
fixed-configuration inequality.  Formula (7.3) is the quasigroup decoder:
the last share is the product of all source shares.

---

## 8. Scalar quadratic phases

The fibre in Section 5 is essential for its exact all-proper-order
statement, but pair-only failure already occurs for scalar cyclic words.

Let (P>5) be prime, let (D\not\equiv0\pmod P), and take

\[
 (p_0,p_1,p_2)=(0,D,3D),\qquad
 (c_0,c_1,c_2)=D(-2,3,-1).
 \tag{8.1}
\]

Assume (3D<P), and put

\[
 F_i(k)=\exp(2\pi i c_i k^2/P),\qquad k\in\mathbb Z/P\mathbb Z.
 \tag{8.2}
\]

The two cancellation identities are

\[
 \sum_i c_i=0,\qquad \sum_i c_ip_i=0.
 \tag{8.3}
\]

Therefore

\[
 \mathbb E_k\prod_{i=0}^2F_i(k+p_i)
 =\exp(-2\pi i\,6D^3/P),
 \tag{8.4}
\]

which has modulus one.

For an odd prime and (A\ne0), completing the square and evaluating the
quadratic Gauss sum gives

\[
 \left|{1\over P}\sum_ke^{2\pi i(Ak^2+Bk+C)/P}\right|=P^{-1/2}.
 \tag{8.5}
\]

Here every pair sum

\[
 c_0+c_1=D,\quad c_0+c_2=-3D,\quad c_1+c_2=2D
 \tag{8.6}
\]

and every pair difference is nonzero modulo \(P\).  Thus for two distinct
roles all bilinear and sesquilinear correlations, at every lag, have
modulus \(P^{-1/2}\).  For one role against a remote translate, its
bilinear correlation has that modulus and its sesquilinear correlation is
zero.  Consequently every nonzero-lag pair ledger is bounded by
\(P^{-1/2}\).  Each mean has modulus \(P^{-1/2}\).

If \(\widetilde F_i=F_i-\mathbb EF_i\), then

\[
 \left|\mathbb E\widetilde F_i(k)\widetilde F_j(k+d)\right|
 \leq P^{-1/2}+P^{-1},
 \tag{8.7}
\]

while direct expansion gives

\[
 \left|
 \mathbb E_k\prod_i\widetilde F_i(k+p_i)
 -e^{-2\pi i6D^3/P}
 \right|
 \leq {3\over P}+{2\over P^{3/2}}.
 \tag{8.8}
\]

Choose (D\to\infty) and, by Bertrand's theorem, a prime
(D^3<P<2D^3).  Then the physical gap tends to infinity,
(L/H=3D/P\to0), every pair error tends to zero uniformly in its lag,
and the fixed triple remains of modulus one.

These words are complex.  Rotate one role by a constant to make (8.4)
real, then expand each word into real and imaginary parts.  One of the
eight real triple terms has magnitude at least (1/8-o(1)), while all
real pair correlations remain (O(P^{-1/2})).  Hence complex scalars are
not the source of the obstruction.

---

## 9. A checked primitive LFSR stress

The polynomial

\[
 q(u)=u^{31}+u^3+1\in\mathbb F_2[u]
 \tag{9.1}
\]

is primitive.  Here is the full finite certificate used by the companion
script:

\[
 N=2^{31}-1=2147483647\ \text{ is prime},
 \tag{9.1a}
\]

\[
 u^{2^{31}}\equiv u\pmod q,\qquad
 \gcd(q,u^2-u)=1.
 \tag{9.1b}
\]

Because \(31\) is prime, (9.1b) is exactly Rabin's irreducibility
criterion in degree \(31\): the only prime divisor of the degree is
\(31\), so the required proper-subfield test is at exponent
\(2^{31/31}=2\).  Thus \(q\) is irreducible.  Its constant term is one,
and division of the first congruence in (9.1b) by the nonzero residue
class of \(u\) gives

\[
 u^N\equiv1\pmod q.
 \tag{9.1c}
\]

Since \(N\) is prime and \(u\not\equiv1\pmod q\), the residue class of
\(u\), hence a root \(\alpha\in\mathbb F_{2^{31}}\), has order exactly
\(N\).  The checker proves primality by deterministic trial division
through \(\lfloor\sqrt N\rfloor\) and evaluates every polynomial
remainder by exact bit arithmetic; no numerical irreducibility test is
used.

Let (V) be uniform in (\mathbb F_{2^{31}}) and define the same-reader
fibre word

\[
 F(k,V)=(-1)^{\operatorname{Tr}(V\alpha^k)},\qquad
 k\in\mathbb Z/N\mathbb Z.
 \tag{9.2}
\]

Distinct powers of \(\alpha\) are distinct nonzero binary linear
functionals.  Hence every two distinct levels are independent.  Raising
(9.1) to the (2^s)-th power gives

\[
 1+\alpha^{3\cdot2^s}+\alpha^{31\cdot2^s}=0,
 \tag{9.3}
\]

so

\[
 F(k,V)F(k+3\cdot2^s,V)F(k+31\cdot2^s,V)=1
 \tag{9.4}
\]

for every (k,V), provided the exponents are read modulo (N).
For example (s=10) gives minimum ordinary gap (3072), span (31744),
and (N/L>67650).

There is also a deterministic scalar word: fix (V\ne0).  As (k) runs
around the cycle, (V\alpha^k) runs through the nonzero field elements.
For every (d\ne0\pmod N), additive-character orthogonality gives

\[
 \mathbb E_kF(k,V)=-{1\over N},\qquad
 \mathbb E_kF(k,V)F(k+d,V)=-{1\over N},
 \tag{9.5}
\]

while (9.4) remains exact.  Centering changes the pair and triple values
only by (O(1/N)).

This is a particularly sharp scalar stress, but its scope is only one
finite triple model.  It supplies the proper ledger for \(r=3\), not the
all-proper-order ledger for arbitrary \(r\).  Its displayed large gap is
finite, and the allowed Frobenius dilations are bounded by the one period.
It is a periodic LFSR, not a mixing source.  Repeating it on taller towers
would introduce large pair returns at multiples of \(N\), so it cannot be
pasted unchanged into an ordinary mixing tail.  The direct-sum circuit of
Section 5 is the arbitrary-\(D,Q\), general-\(r\) obstruction and does not
make that overclaim.

---

## 10. Audits of the dynamical passage

### 10.1 Tower height versus time span

For one known row, (2.13) is legitimate and rate free.  What is not
legitimate is to choose one height in advance for an unbounded row, or to
claim that the tower word is uniform in (m).  The order of quantifiers is

\[
 \text{row }m\ \longrightarrow\ L_m\ \longrightarrow\
 (H_m,B_m)\ \longrightarrow\ F^{(m)}.
 \tag{10.1}
\]

Twofold mixing may be applied before this construction to the original
fixed pairs (g_i,g_j), yielding (1.2).  It cannot be reapplied uniformly
to the (H_m) Fourier modes or fibre atoms of (F^{(m)}).  Those are
moving functions whose number and complexity grow with (m).

### 10.2 Base-fibre variation

The tower algebra generated only by its levels does not normally
approximate a fixed reader.  The values (g_i(T^jb)) may vary maximally
with (b).  Conditioning them to level means deletes the multiplication
form (3.2).  Cutting the base retains the information but produces an
unbounded family of columns.  Any compactness of these columns, uniform
bound on their number, or approximation by one column is a new rank or
finite-rank input.

There is also no right to divide a global error by (\beta\asymp1/H) and
claim a good base fibre.  A global exceptional set much larger than
(1/H) can contain the entire base.  Theorem 2.1 avoids conditioning
claims and uses only the joint level/base average.

### 10.3 Negative times and role order

The common translation (1.5)--(1.6) preserves the correlation exactly.
It does not replace (T^{-1}) by a noninvertible operation and does not
permute readers.  All normalized offsets lie in ([0,L]); signed pair
lags use Corollary 2.2.  Thus neither the proof nor the countermodels rely
on a positive ordered row.

### 10.4 General (r) and induction

At a least failed order, (2.12) legitimately imports every proper-order
mixing ledger.  Lemma 5.1 was designed for this stronger input: every
proper collection of distinct levels has its full product law, not just
zero covariance.  Yet the fixed full cell is (1/r).  Therefore an
induction which merely replaces the pair ledger by all already-proved
orders still has the same finite obstruction.

The missing fact would have to use compatibility of the translated full
cells as graph restrictions of one source across unbounded scales, not
only their proper marginals at each individual scale.

### 10.5 Finite rank and rank one

Rokhlin approximation of one finite orbit window is universal for
aperiodic transformations.  Approximation of fixed readers by scalar
level labels along a generating sequence is not.  Nor does zero entropy
bound the number of base name columns.  Invoking either property here
would narrow the problem to finite-rank or rank-one systems without
proof.

The same warning applies to Fourier truncation.  For each fixed tower the
cyclic Fourier expansion is finite, but its rank is (H_m).  Qualitative
mixing gives a threshold for each fixed Fourier-mode function only after
that function is fixed.  Taking a maximum over a growing rank silently
adds a uniform rate.

### 10.6 Successive tower pasting

The finite examples do not construct one automorphism.  To paste stage
(m+1) over stage (m), one would need at least:

1. a common refinement or nested-tower rule preserving the already fixed
   reader values on most old levels;
2. compatibility of the common-fibre multiplication tensors, not just
   their pair Gram matrices;
3. error control strong enough that later changes define fixed limiting
   readers;
4. ordinary twofold mixing for those limiting readers, including all
   lags between old and new stages.

Independent Rokhlin towers provide none of these.  Relabeling each new
tower makes the readers move with (m).  Putting stages on disjoint rare
sets makes their normalized selectors unbounded or their fixed
correlation weights vanish.  Repeating a finite word creates periodic pair
returns.  Requiring summable modifications, nested exceptional
reservoirs, or a compatible cutting-and-stacking schedule is a new
construction theorem, not a corollary of the one-tower lemma.

Conversely, if a hypothetical bad (T) and fixed readers already exist,
their tower restrictions are automatically compatible in the ambient
space.  The finite counterexamples show only that no stagewise pair or
proper-ledger inequality can exploit that provenance.  A successful
route must formulate and prove a genuinely cross-stage compatibility
principle.

---

## 11. Exact frontier

The completed statement is:

> **Cyclic tower transfer and no-go theorem.**  Every one signed finite
> orbit configuration of fixed bounded readers admits the cyclic
> (L^\infty(B))-valued representation (2.2), with exact error
> (2(\prod_i\|f_i\|_\infty)(\delta+L\mu(B))).  Ordinary twofold mixing
> transfers to the uniform finite aperture ledger (2.11), and lower-order
> mixing transfers to (2.12).  No uniform finite local-to-global inequality
> can bound the one fixed (r)-fold cyclic pattern from even all proper
> cyclic level laws: the homogeneous binary circuit words (5.1)--(5.10)
> have exact product proper laws and fixed top value (1/r), with arbitrary
> separation and arbitrary height/span ratio.  Pair Fourier, Gram cut, and
> correlation (U^2) quantities tend to zero in the same examples.

The route can be reopened only by a theorem using information absent from
one finite tower, for example a compactness or compatibility statement for
the common-fibre (r)-linear tensors across a nested sequence of towers,
while retaining the original fixed readers and an ordinary uniform mixing
tail.  Such a statement is already a substantive graph-provenance theorem.
It is not supplied by the Rokhlin lemma, Fourier inversion, qualitative
twofold mixing, zero entropy, or finite proper-order induction.

The exact finite calculations are checked by
`verify_r651_cyclic_tower_fourier.py`.
