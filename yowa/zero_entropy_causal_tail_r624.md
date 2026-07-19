# R-624 — Zero-entropy causality, fitted gap predictors, and the diffuse merger wall

**Status:** completed/registered exact localization, causal-prediction, and
order-reduction audit; no unrestricted order descent is claimed.

## 0. Verdict

Assume that an invertible twofold-mixing probability automorphism first
fails mixing at a finite order \(r\geq 3\).  Keep one ordinary bad
subsequence, one tuple of fixed bounded centered readers, and the literal
off-diagonal graph laws.  The genuinely one-dimensional zero-entropy route
has the following exact endpoint.

1. **Pinsker localization is an identity of cluster joinings.**  If
   \(\lambda\) is a separated off-diagonal cluster and
   \(\bar\lambda\) is its image on the Pinsker factor, then

   \[
   \lambda=\int_{Y^r}
      \mu_{y_0}\otimes\cdots\otimes\mu_{y_{r-1}}\,
      d\bar\lambda(y_0,\ldots,y_{r-1}).                 \tag{0.1}
   \]

   Thus the cluster is relatively independent over its Pinsker image.  In
   particular, a nonproduct least-order cluster has a nonproduct Pinsker
   image, and the same fixed rows and the conditional expectations of the
   original fixed readers retain the defect.  This uses relative-K multiple
   mixing; it does not assume the desired multiple-mixing conclusion.

2. **Every remote half-line is exactly the whole zero-entropy coded
   factor.**  For a finite generator \(\mathcal P\), with
   \(X_n=\mathcal P\circ T^n\),

   \[
   \sigma(X_k:k\leq -N)=\sigma(X_k:k\geq N)=\mathcal B
   \quad\text{for every }N.                            \tag{0.2}
   \]

   Consequently the remote-past tail, remote-future tail, and bilateral
   exterior tail all equal \(\mathcal B\), not the trivial algebra.
   Finite-window conditional expectations converge in \(L^2\), and finite
   MAP decoders have the exact posterior error recorded below.

3. **There is a real causal relay mechanism, with a two-parameter
   limitation.**  If
   \(d_L:\mathcal A^L\to\mathcal A\) predicts \(X_0\) from
   \(X_{[1,L]}\) with error \(e_L\), then iterating the same local decoder
   backwards gives a deterministic map

   \[
   \Phi_{L,s}:\mathcal A^L\to\mathcal A,\qquad
   \Pr\{\Phi_{L,s}(X_{[s,s+L)})\ne X_0\}\leq s e_L.    \tag{0.3}
   \]

   For fixed relay distance \(s\), this becomes accurate as \(L\to\infty\),
   but then the right endpoint \(s+L\) moves.  If \(L<d\), the input block
   can instead be the last \(L\) sites of an open gap and \(s=d-L\).
   Taking \(L=d-1\) always gives an accurate predictor in a growing gap,
   but its input spans essentially the whole gap.  A thin boundary layer
   \(L=o(d)\) needs \(d e_L\to0\), which does not follow from
   \(e_L\to0\).  Formula (0.3) is an exact one-dimensional placement lemma,
   not a heuristic appeal to determinism.

4. **Causal transport does not make a fixed reader.**  In the frame of the
   right endpoint of a gap \(d_m\to\infty\), the exact transported left
   reader is \(U^{-d_m}f\).  For nonzero centered \(f\) and nonzero bounded
   \(g\),

   \[
   G_m=(U^{-d_m}f)g \rightharpoonup0,\qquad
   \|G_m\|_p^p\longrightarrow
      \|f\|_p^p\|g\|_p^p>0.                            \tag{0.4}
   \]

   Hence \((G_m)\) has no norm-precompact subsequence in any finite
   \(L^p\).  Any finite causal decoder which accurately reconstructs the
   left reader inherits the same escape after multiplication by the right
   reader.  This is an exact compactness obstruction, independent of any
   unknown mixing rate.

5. **Bilateral prediction produces a moving two-point witness, and exactly
   nothing fixed.**  Predict a central reader from the left boundary and
   from the right boundary.  The two physical predictions can have inner
   product tending to \(\|f\|_2^2\), while in their two boundary frames both
   readers converge weakly to zero and retain their norms.  Simultaneous
   weak limits therefore erase the coefficient.  Nested diagonal selection
   does not repair the multiplication of two weakly convergent moving
   sequences.

6. **Entropy and conditional mutual information locate pure synergy rather
   than a deletable role.**  In the limiting role process, if \(W_i^L\) is
   the length-\(L\) name of role \(i\) and

   \[
   \Delta_L=rH(W_0^L)-H(W_0^L,\ldots,W_{r-1}^L),
   \]

   then every nontrivial conditional cut satisfies

   \[
   I(W_A^L;W_B^L\mid W_C^L)=\Delta_L                 \tag{0.5}
   \]

   whenever \(A,B,C\) partition the roles and \(A,B\ne\varnothing\).
   Yet \(0\leq\Delta_L\leq H(W_0^L)=o(L)\), and revealing the other roles
   to one target produces zero information until the final role, when the
   whole \(\Delta_L\) appears in one jump.  Pure parity attains all these
   identities.

The strongest surviving order-reduction mechanism is therefore a
**defect-selective compact capture**, not accurate reconstruction of an
individual role.  At some proper consecutive coalition, one would need a
bounded boundary-frame family \(H_m\) which is norm-precompact and which
may fail to approximate the raw coalition in norm, but preserves its
pairing with the complementary bad-row product.  Such a family would
converge to one fixed reader and lower the order.  Zero entropy supplies
accurate raw predictors; (0.4) proves that those raw predictors are exactly
the wrong, diffuse family.

Mixing rank-one zero-entropy names realize (0.2) together with the escape
in (0.4).  Primitive noisy long recurrences realize every finite pure-top
conditional table in one all-orders-mixing process, but pay positive
entropy and change with the long shape.  Hard hidden-parity blocks realize
the zero-entropy information identities, but are periodic or occur only as
finite tower paintings.  These tests isolate the missing assertion without
claiming a counterexample to Rokhlin's problem.

All sigma-algebras are completed.  Every limit below is an ordinary
subsequential limit.  No Cesaro average, density-one replacement, or
tuple-dependent observable is inserted into an invocation of mixing.

---

## 1. Fixed off-diagonal data and arbitrary signed rows

Let \((X,\mathcal B,\mu,T)\) be invertible and twofold mixing.  Suppose that
\(r\geq3\) is least such that order-\(r\) mixing fails.  After choosing
bounded measurable witnesses, centering, and passing to one ordinary
subsequence, there are fixed real functions

\[
f_0,\ldots,f_{r-1}\in L^\infty(\mu),\qquad
\int f_i\,d\mu=0,
\]

integer rows \(n_i(m)\), and \(\rho\ne0\) such that

\[
\min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty,
\qquad
c_m:=\int\prod_{i<r}U^{n_i(m)}f_i\,d\mu
\longrightarrow\rho,                                 \tag{1.1}
\]

where \(Uf=f\circ T\).  For complex readers, pass to a phase subsequence
and take a suitable real polarization; none of the arguments below changes.

There are only \(r!\) temporal order types.  Pass to a further ordinary
subsequence on which one permutation \(\pi\) orders the times, carry the
reader labels with that permutation, and subtract the least time.  Thus,
without assuming anything about the signs of the original entries,

\[
0=t_0(m)<t_1(m)<\cdots<t_{r-1}(m),\qquad
d_i(m)=t_{i+1}(m)-t_i(m)\longrightarrow\infty.         \tag{1.2}
\]

The common subtraction changes neither (1.1) nor any graph law.  An
original row whose labels alternate between large negative and positive
times is therefore covered: the temporal permutation is fixed only after
the subsequence, and the original role labels remain attached to their
readers.

Put

\[
\lambda_m=(T^{t_0(m)},\ldots,T^{t_{r-1}(m)})_*\mu .
                                                               \tag{1.3}
\]

Choose a compact metric model, or diagonalize on a countable generating
algebra, so that \(\lambda_m\to\lambda\).  Least-order minimality gives

\[
(\operatorname{pr}_J)_*\lambda=\mu^J
\quad\text{for every proper }J\subsetneq\{0,\ldots,r-1\},       \tag{1.4}
\]

and (1.1) gives

\[
\int_{X^r}\prod_i f_i(x_i)\,d\lambda=\rho.             \tag{1.5}
\]

The rest of the report never discards the origin statement (1.3).

---

## 2. Exact Pinsker localization of the cluster

Let \(\Pi=\Pi(T)\) be the completed Pinsker algebra, let
\(\pi:X\to Y\) be the corresponding factor, write
\(\nu=\pi_*\mu\), and disintegrate

\[
\mu=\int_Y\mu_y\,d\nu(y).                              \tag{2.1}
\]

The input needed here is the standard relative-K theorem in its exact
fixed-arity form.

### Imported theorem 2.1 (relative Pinsker multiple mixing)

For every fixed \(k\geq2\), bounded \(h_1,\ldots,h_k\), and integer arrays
\((a_1(m),\ldots,a_k(m))\) with pairwise differences tending to infinity,

\[
\left\|
 E\!\left(\prod_{j=1}^kU^{a_j(m)}h_j\mid\Pi\right)
 -\prod_{j=1}^kU^{a_j(m)}E(h_j\mid\Pi)
\right\|_2\longrightarrow0.                           \tag{2.2}
\]

The entries may be signed and may occur in any order.  No finite-entropy
hypothesis is imposed on the ambient system.

This is the standard fixed-arity multiple-mixing theorem for a relative-K
extension, applied to the extension over the completed Pinsker algebra.
Its hypotheses are: an invertible standard probability action, the
completed Pinsker factor, bounded readers, fixed finite arity, and
pairwise escaping time differences.  In particular, it is not being
deduced from finite entropy, from a chosen symbolic partition, or from the
target assertion that every mixing transformation is multiply mixing.
The relative Rokhlin--Sinai theorem identifies the extension over
\(\Pi(T)\) as relative K, and the relative-K theorem gives (2.2).

Imported theorem 2.1 is the only structural theorem used in the
localization.  The next theorem proves the exact joining statement needed
here from (2.2); no stronger characteristic-factor assertion is assumed.

### Theorem 2.2 (relative-independent lift of every separated cluster)

Let

\[
\bar\lambda=(\pi^r)_*\lambda .
\]

Then the exact disintegration identity (0.1) holds.  Equivalently, for all
bounded \(h_0,\ldots,h_{r-1}\),

\[
\int_{X^r}\prod_i h_i(x_i)\,d\lambda
=\int_{Y^r}\prod_i E(h_i\mid\Pi)(y_i)\,
  d\bar\lambda(y_0,\ldots,y_{r-1}).                   \tag{2.4}
\]

#### Proof

At the finite graph stage, the left side of (2.4) is
\(\int\prod_iU^{t_i(m)}h_i\,d\mu\).  Integrate (2.2) with \(k=r\).
The resulting error tends to zero, while the main term is

\[
\int\prod_iU^{t_i(m)}E(h_i\mid\Pi)\,d\mu
=\int_{Y^r}\prod_iE(h_i\mid\Pi)(y_i)\,d\bar\lambda_m.
\]

Pass to the selected cluster limit.  This proves (2.4) on bounded
rectangles, hence on the product sigma-algebra by a monotone-class
argument.  Disintegrating over \(Y^r\), equality on all rectangles says
that the conditional law is
\(\mu_{y_0}\otimes\cdots\otimes\mu_{y_{r-1}}\), which is (0.1).
\(\square\)

### Corollary 2.3 (the defect really lies on the Pinsker factor)

Put \(g_i=E(f_i\mid\Pi)\).  Then

\[
\int_{Y^r}\prod_i g_i(y_i)\,d\bar\lambda=\rho.         \tag{2.5}
\]

Moreover, every proper marginal of \(\bar\lambda\) is \(\nu^J\), and
\(\bar\lambda\ne\nu^r\).  Indeed, if \(\bar\lambda=\nu^r\), (0.1) would
give \(\lambda=\mu^r\), contradicting (1.5).

Thus the Pinsker factor is nontrivial, mixing, zero entropy, mixing through
order \(r-1\), and failing order \(r\) along the same fixed rows.  This is
the exact legitimate reduction.  Merely observing that some joining
factor has zero entropy would not prove (2.4).

Because the reduced factor is nontrivial and mixing, it is ergodic and
aperiodic.  Krieger's finite-generator theorem gives a finite generating
partition \(\mathcal P\).  Approximate the finitely many \(g_i\), once and
for all, by bounded functions measurable in one common cylinder
\(\bigvee_{|j|\leq b}T^{-j}\mathcal P\), center them, and retain a
nonzero coefficient.  Uniformly in every signed row,

\[
\left|\int\prod_iU^{n_i}g_i-\int\prod_iU^{n_i}g_i'\right|
\leq\sum_i\|g_i-g_i'\|_1
       \prod_{j\ne i}\max(\|g_j\|_\infty,\|g_j'\|_\infty).       \tag{2.6}
\]

Joining the cylinder into a new finite partition makes all the retained
readers one-site functions.  Henceforth \((X_n)_{n\in\mathbb Z}\) denotes
this one fixed finite generating name of the mixing zero-entropy factor.

---

## 3. Remote-past, remote-future, and bilateral tails

Let the finite alphabet be \(\mathcal A\), and define

\[
\mathcal F_{a:b}=\sigma(X_j:a\leq j\leq b),\quad
\mathcal F_{\leq a}=\sigma(X_j:j\leq a),\quad
\mathcal F_{\geq a}=\sigma(X_j:j\geq a).               \tag{3.1}
\]

Write \(\mathcal B_X=\sigma(X_j:j\in\mathbb Z)\).

### Theorem 3.1 (exact one-sided determinism at every remote cutoff)

For every integer \(N\),

\[
\mathcal F_{\leq-N}=\mathcal F_{\geq N}=\mathcal B_X. \tag{3.2}
\]

Consequently

\[
\bigcap_{N\geq1}\mathcal F_{\leq-N}
=\bigcap_{N\geq1}\mathcal F_{\geq N}
=\bigcap_{N\geq1}
  \left(\mathcal F_{\leq-N}\vee\mathcal F_{\geq N}\right)
=\mathcal B_X.                                        \tag{3.3}
\]

#### Proof

For a finite stationary generator, the entropy-rate identities in the two
time directions are

\[
h(T,\mathcal P)
=H(X_0\mid\mathcal F_{\leq-1})
=H(X_0\mid\mathcal F_{\geq1}).                        \tag{3.4}
\]

The rate is zero.  Thus \(X_0\) is measurable from its strict past and
from its strict future.  Shifting the first measurability statement shows
that \(X_{a+1}\) is measurable from \(\mathcal F_{\leq a}\).  Finite
forward induction therefore puts every \(X_j\), \(j>a\), in
\(\mathcal F_{\leq a}\).  Since the partition generates,
\(\mathcal F_{\leq a}=\mathcal B_X\).  Reverse time for the future
identity.  Every algebra appearing in each intersection in (3.3) is
already \(\mathcal B_X\), proving the claim. \(\square\)

The phrase “bilateral tail” is sometimes used for the exterior tail in the
third intersection of (3.3).  In the present zero-entropy finite-generator
setting it adds nothing: each one-sided remote half-line is already the
whole factor.

### Proposition 3.2 (finite martingale predictors)

For \(h\in L^2(\mathcal B_X)\), fixed \(N\geq1\), and \(L\geq0\), put

\[
P^-_{N,L}h=E(h\mid\mathcal F_{-N-L:-N}),\qquad
P^+_{N,L}h=E(h\mid\mathcal F_{N:N+L}).                 \tag{3.5}
\]

Then

\[
\|P^\pm_{N,L}h-h\|_2\longrightarrow0
\quad(L\to\infty),                                    \tag{3.6}
\]

and the errors obey the exact projection ledger

\[
\|h-P^\pm_{N,L}h\|_2^2
=\|h\|_2^2-\|P^\pm_{N,L}h\|_2^2.                      \tag{3.7}
\]

If \(Z\) is finite-valued and
\(p_z^{\pm,N,L}=\Pr(Z=z\mid\mathcal F_{\mp N-L:\mp N})\) with the
obvious future interpretation, the MAP error is exactly

\[
e^\pm_{N,L}(Z)
=1-E\max_z p_z^{\pm,N,L}\downarrow0,                  \tag{3.8}
\]

and, using natural logarithms,

\[
e^\pm_{N,L}(Z)
\leq H(Z\mid\mathcal F_{\mp N-L:\mp N}).               \tag{3.9}
\]

#### Proof

For fixed \(N\), the finite algebras in (3.5) increase to the corresponding
remote half-line, which is \(\mathcal B_X\) by Theorem 3.1.  Martingale
convergence and the Pythagorean identity give (3.6)--(3.7).  Conditional
MAP choice gives (3.8).  Pointwise, if \(p_*=\max_zp_z\), then

\[
1-p_*\leq-\log p_*\leq-\sum_zp_z\log p_z.
\]

Average this inequality and use martingale convergence of the posterior
vector to prove (3.9) and the final convergence. \(\square\)

There is no rate in (3.6) or (3.8) which is uniform in the remote cutoff
\(N\).

---

## 4. Entropy increments and an exact causal relay

Let

\[
H_n=H(X_{[1,n]}),\qquad
a_n=H_n-H_{n-1}.                                      \tag{4.1}
\]

Then \(a_n\downarrow h(T,\mathcal P)=0\).

### Lemma 4.1 (finite past decodes a prescribed future block)

For \(R\geq0\) and \(g\geq1\),

\[
H(X_{[1,g]}\mid X_{[-R,0]})
=H_{R+g+1}-H_{R+1}
=\sum_{j=R+2}^{R+g+1}a_j
\leq g\,a_{R+2}.                                      \tag{4.2}
\]

There is a deterministic MAP decoder
\(D_{R,g}:\mathcal A^{R+1}\to\mathcal A^g\) satisfying

\[
\Pr\{D_{R,g}(X_{[-R,0]})\ne X_{[1,g]}\}
\leq H_{R+g+1}-H_{R+1}.                               \tag{4.3}
\]

The time-reversed statement is identical.

#### Proof

The first equality is the chain rule and stationarity; monotonicity of the
entropy increments gives the last inequality.  Apply the pointwise MAP
bound used in (3.9) to the entire word \(X_{[1,g]}\). \(\square\)

For every fixed \(g\) and error tolerance, (4.2) supplies a finite \(R\).
For a moving \(g=g_m\), it requires a comparison between \(g_m\) and the
decay of \(a_R\), which zero entropy alone does not provide.

There is a second, genuinely causal placement which uses one local
one-sided predictor repeatedly.  Let

\[
e_L=\min_{d:\mathcal A^L\to\mathcal A}
     \Pr\{d(X_{[1,L]})\ne X_0\}.                       \tag{4.4}
\]

By Theorem 3.1 and finite martingale convergence, \(e_L\downarrow0\).
Choose a MAP rule \(d_L\).

### Theorem 4.2 (causal relay bound)

For every \(L,s\geq1\), there is a deterministic map
\(\Phi_{L,s}:\mathcal A^L\to\mathcal A\) such that

\[
\Pr\{\Phi_{L,s}(X_{[s,s+L)})\ne X_0\}\leq s e_L.      \tag{4.5}
\]

#### Proof

Starting from the observed word \(X_s,\ldots,X_{s+L-1}\), apply \(d_L\)
to predict \(X_{s-1}\).  Insert the prediction at the left, discard the
last symbol, and apply \(d_L\) again to predict \(X_{s-2}\).  Continue for
\(s\) steps.  If all later predictions are correct, failure at the next
step is exactly the translate of the event
\(\{d_L(X_{[1,L]})\ne X_0\}\).  The event that any of the \(s\) steps
fails is contained in the union of these \(s\) translated failure events.
Stationarity and the union bound give (4.5). \(\square\)

Let an open ordered gap be \(\{1,\ldots,d-1\}\).  Taking
\(s=d-L\), with \(1\leq L<d\), puts the whole relay input

\[
X_{[d-L,d)}
\]

inside the last \(L\) sites of the gap and yields

\[
\Pr\{\Phi_{L,d-L}(X_{[d-L,d)})\ne X_0\}
\leq(d-L)e_L.                                         \tag{4.6}
\]

Thus a sufficient numerical fitted-relay condition is

\[
L_m<d_m,\qquad(d_m-L_m)e_{L_m}\longrightarrow0.       \tag{4.7}
\]

This is stronger and more concrete than saying that an infinite remote
tail determines \(X_0\).  It also displays two independent costs:

* taking \(L_m\) close to \(d_m\) makes the relay error small but lets the
  input occupy almost the entire gap;
* taking a thin boundary layer \(L_m=o(d_m)\) requires
  \(d_m e_{L_m}\to0\), a decay rate not implied by \(e_L\to0\).

Even when (4.7) holds, the map \(\Phi_{L_m,d_m-L_m}\), its domain length,
and the resulting boundary-frame observable all move with \(m\).  Section
6 proves that this is not cosmetic.

For a bounded one-site reader \(f=\psi(X_0)\), composing \(\psi\) with
\(\Phi_{L,s}\) gives

\[
\|\,\psi(\Phi_{L,s}(X_{[s,s+L)}))-f\,\|_2^2
\leq4\|\psi\|_\infty^2\,s e_L.                        \tag{4.8}
\]

After the one-time recoding in Section 2, this covers every retained fixed
reader.

The stepwise union bound is not the only available estimate.  Let

\[
E_{L,s}=\min_{\Psi:\mathcal A^L\to\mathcal A}
 \Pr\{\Psi(X_{[s,s+L)})\ne X_0\}.                     \tag{4.9}
\]

### Proposition 4.3 (optimal block-MAP and entropy bound)

For all \(L,s\geq1\),

\[
E_{L,s}\leq
\min\left\{s e_L,\ H_{L+s}-H_L\right\}
\leq\min\left\{s e_L,\ s a_{L+1}\right\}.             \tag{4.10}
\]

#### Proof

The relay map proves the first entry in the minimum.  For the second,

\[
H(X_{[0,s)}\mid X_{[s,s+L)})
=H_{L+s}-H_L
=\sum_{j=L+1}^{L+s}a_j
\leq s a_{L+1}.                                      \tag{4.11}
\]

The optimal MAP error for \(X_0\) is at most its conditional entropy,
which is at most the conditional entropy of the whole missing block
\(X_{[0,s)}\). \(\square\)

Formula (4.10) is the exact improvement supplied by using one joint
conditional distribution instead of coupling \(s\) local MAP decisions.
It still has a linear distance factor.  There is no universal replacement
of \(s e_L\) by \(o(s e_L)\): in the stationary symmetric two-state Markov
chain

\[
X_{n+1}=X_n\xi_n,\qquad
\Pr(\xi_n=-1)=p\in(0,1/2),                            \tag{4.12}
\]

the future after \(X_1\) gives no additional information about \(X_0\), so
\(e_L=p\) for every \(L\geq1\).  The optimal error from the future
beginning at distance \(s\) is

\[
E_{L,s}=\frac{1-(1-2p)^s}{2}\sim sp
\quad\text{when }sp\to0.                              \tag{4.13}
\]

This primitive Markov chain has positive entropy; its role is to make the
finite probability/coupling inequality sharp.  Conditional mutual
information cannot improve (4.13) without an additional dynamical
hypothesis.

The two parameters in a fitted gap must therefore be kept explicit.  If
\(L_m\leq\theta d_m\) for some fixed \(\theta<1\), then
\(s_m=d_m-L_m\geq(1-\theta)d_m\), and the established estimates require
control of

\[
d_m e_{L_m}\quad\text{or}\quad d_m a_{L_m+1}.          \tag{4.14}
\]

Neither follows from \(e_L\to0\) or \(a_L\to0\).  Even the admissible
numerical profiles \(e_L=L^{-1/2}\) and \(a_L=L^{-1/2}\) defeat that
inference.  Since \(e_L\) is nonincreasing, a prescribed gap sequence can
obey

\[
d_m e_{L}\geq d_m e_{\lfloor\theta d_m\rfloor}
\not\longrightarrow0
\quad\text{for every }L\leq\theta d_m.                \tag{4.15}
\]

By contrast, \(L_m=d_m-1\) makes \(s_m=1\) and gives error
\(e_{d_m-1}\to0\); this legal predictor occupies all but one site of the
gap.  Zero entropy thus gives a fitted **spanning** window, not a fitted
thin boundary layer.

The absence of a universal rate is realized inside a genuine mixing
zero-entropy name, not only by a numerical sequence.

### Proposition 4.4 (arbitrarily slow finite-future prediction of one reader)

Let \(T\) be a nonatomic invertible zero-entropy automorphism and let
\(\mathcal P\) be a finite generator.  Given any rate
\(b_N\downarrow0\), there are a
fixed event \(A\), integers \(N_k\uparrow\infty\), and numbers
\(p_k\downarrow0\) such that

\[
\min_{\psi\ {\cal F}_{1:N_k}\text{-measurable}}
\Pr\{\psi\ne1_A\}\geq p_k/8,\qquad
p_k\geq b_{N_k},\qquad N_kp_k\longrightarrow\infty.   \tag{4.16}
\]

The host \(T\) may in particular be the explicit mixing rank-one
zero-entropy staircase used in the registry.

#### Proof

By Theorem 3.1,
\(\bigvee_N\mathcal F_{1:N}=\mathcal B_X\).  Choose positive \(p_k\)
decreasing so rapidly that
\(\sum_kp_k<1/16\) and
\(\sum_{j>k}p_j<p_k/32\).  Inductively choose \(N_k\) so large that
\(b_{N_k}<p_k/16\), \(N_kp_k>k\), and the union of the previously chosen
events is approximated in measure within \(p_k/100\) by
\(\mathcal F_{1:N_k}\).  Every atom of the finite algebra obtained by
adjoining that previous union is nonatomic.  Split its complement in the
same proportion \(p_k\) on every atom to obtain a new event \(A_k\),
disjoint from the previous ones.  If that joined finite algebra is
\(\mathcal G_k\), the split is chosen exactly so that

\[
E(1_{A_k}\mid\mathcal G_k)
=p_k1_{(\cup_{j<k}A_j)^c}.                            \tag{4.17}
\]

Thus its mass is comparable with \(p_k\), and its conditional choice
remains unresolved before the split.

Put \(A=\bigcup_kA_k\).  On the part where the previous union is absent,
conditioning on \(\mathcal F_{1:N_k}\) leaves the \(A_k\)-choice
unresolved with probability comparable with \(p_k\).  The approximation
error from the previous union is below \(p_k/100\), and the total mass of
all later choices is below \(p_k/32\).  Integrating
\(\min(q,1-q)\) for \(q=\Pr(A\mid\mathcal F_{1:N_k})\) gives the displayed
lower bound \(p_k/8\).  The other two inequalities hold by the choice of
\(N_k\). \(\square\)

The event \(A\) is one fixed binary reader of the complete
\(\mathcal P\)-name.  Proposition 4.4 does not assert that every preferred
one-site generator has slow \(e_L\); it proves the exact point needed for
the martingale route: mixing, rank one, zero entropy, and a fixed finite
generator admit fixed bounded readers whose finite-tail convergence is
slower than any proposed universal modulus.

---

## 5. What can actually be placed inside ordered gaps

Restore the ordered bad row (1.2), now in the one-site coding.  The
following positive lemma is completely uniform in the row after the
decoder has been fixed.

### Lemma 5.1 (fixed endpoint-local insertion)

For every \(\varepsilon>0\) and every role \(i<r-1\), there is a fixed
length \(L_i(\varepsilon)\) and a fixed bounded cylinder function
\(q_i^\varepsilon(X_{[1,L_i]})\) such that

\[
\|f_i-q_i^\varepsilon\|_2<\varepsilon.                \tag{5.1}
\]

For all sufficiently large \(m\), the translated predictor
\(U^{t_i(m)}q_i^\varepsilon\) is supported strictly inside the gap
\((t_i(m),t_{i+1}(m))\).  Replacing any chosen collection of readers by
these predictors changes the full correlation by at most

\[
\sum_i\varepsilon_i
 \prod_{j\ne i}
 \max(\|f_j\|_\infty,\|q_j^{\varepsilon_j}\|_\infty). \tag{5.2}
\]

The analogous past predictor lies in the gap immediately to the left.

#### Proof

Use (3.6) with the strict future beginning at \(1\), approximate the
conditional expectation by a bounded cylinder function, and then take
\(m\) so large that \(L_i<d_i(m)\).  Formula (5.2) is the usual telescoping
bound. \(\square\)

Lemma 5.1 genuinely moves a reader off its marked site.  It does not lower
the order: the predictor remains in a fixed neighborhood of the same
endpoint frame.  The \(r\) separated role clusters have merely been
repainted.

The relay (4.6) moves the information to the opposite end of a gap.  For
adjacent roles \(i,i+1\), let \(d=d_i(m)\).  A relay predictor for the left
reader based on the last \(L_m\) gap symbols can be multiplied by the
right reader and regarded as one observable in the right boundary frame.
This is the only placement in the present branch which could literally
delete a role.  It has two requirements:

\[
\begin{array}{ll}
\text{geometric fit:}& L_m<d_i(m)
  \text{ and, for a right-extending decoder, }L_m<d_{i+1}(m),\\[2mm]
\text{ordinary-limit fit:}&
\text{the merged boundary observables must reduce to fixed readers.}
\end{array}                                           \tag{5.3}
\]

Arbitrary gap ratios provide no implication between the two geometric
inequalities.  More importantly, even perfect geometric fit and vanishing
prediction error do not imply the second line.  That failure is exact.

### Lemma 5.2 (a fixed boundary window cannot predict an escaping role)

Let \(\mathcal Q\) be any fixed finite partition, \(f\in L^2_0(\mu)\), and
\(d_m\to\infty\).  Then

\[
\left\|E(U^{-d_m}f\mid\mathcal Q)\right\|_2\to0.       \tag{5.4}
\]

If \(Z\) is a nonconstant finite-valued observable, the best
\(\mathcal Q\)-measurable classifier of \(Z\circ T^{-d_m}\) has success
probability tending to \(\max_z\Pr(Z=z)\).

#### Proof

The space \(L^2(\mathcal Q)\) is finite dimensional.  Pair
\(U^{-d_m}f\) with a basis and use twofold mixing.  This proves (5.4).
For finite \(Z\), mixing makes the finite joint atom table of
\((\mathcal Q,Z\circ T^{-d_m})\) tend to its product table; optimization
over the finitely many deterministic classifiers gives the second
statement. \(\square\)

Thus every successful boundary decoder must have growing information
complexity.  This is true even if its output alphabet is fixed.

---

## 6. The diffuse merger theorem

The next theorem identifies the obstruction after all prediction-rate
questions have been set aside.

### Theorem 6.1 (adjacent raw mergers are weakly null and noncompact)

Let \(f\in L^\infty_0(\mu)\) and nonzero
\(g\in L^\infty(\mu)\).  If \(|d_m|\to\infty\), then for every
\(1\leq p<\infty\),

\[
G_m=(U^{d_m}f)g\rightharpoonup0\quad\text{in }L^2,
                                                               \tag{6.1}
\]

and

\[
\|G_m\|_p^p\longrightarrow
\left(\int|f|^p\,d\mu\right)
\left(\int|g|^p\,d\mu\right)>0.                       \tag{6.2}
\]

In particular, \((G_m)\) has no norm-precompact subsequence in any finite
\(L^p\).

#### Proof

For bounded \(h\),

\[
\langle G_m,h\rangle
=\int U^{d_m}f\;g\overline h\,d\mu\longrightarrow
\left(\int f\,d\mu\right)\left(\int g\overline h\,d\mu\right)=0
\]

by twofold mixing.  Density and uniform boundedness give weak \(L^2\)
convergence.  Apply twofold mixing to the bounded functions
\(|f|^p\) and \(|g|^p\) to obtain (6.2).

If a uniformly bounded subsequence converged in \(L^p\), it would converge
in measure and, after a further subsequence, almost surely.  Its weak
limit would be zero, so its norm would tend to zero, contradicting (6.2).
For \(p=1\), uniform \(L^\infty\) boundedness upgrades \(L^1\) convergence
to \(L^2\) convergence and gives the same contradiction. \(\square\)

### Corollary 6.2 (accurate individual causal transport inherits escape)

Suppose \(Q_m\) is uniformly bounded and

\[
\|Q_m-U^{d_m}f\|_2\to0.                               \tag{6.3}
\]

Then \(Q_mg\) is weakly null, has the same positive limiting \(L^2\) norm
as \((U^{d_m}f)g\), and is not norm precompact.  This applies to any
martingale or relay decoder whose prediction error tends to zero.

Thus no theorem asserting both accurate reconstruction of a nonconstant
escaping role and strong compactness of the resulting boundary reader can
be true in a mixing system.  The missing compact object, if it exists, must
preserve only the **top defect pairing**, not reconstruct a raw role in
norm.

The same statement holds for every proper consecutive coalition.

### Theorem 6.3 (proper-coalition merger escape)

Let \(I\) contain \(2\leq k\leq r-1\) roles, choose \(b\in I\) as a boundary
frame, and put

\[
G_{I,m}=\prod_{i\in I}U^{t_i(m)-t_b(m)}f_i.           \tag{6.4}
\]

Assume the functions in the coalition are nonzero.  Since \(T\) mixes of
order \(k\),

\[
G_{I,m}\rightharpoonup0,\qquad
\|G_{I,m}\|_p^p\longrightarrow
\prod_{i\in I}\|f_i\|_p^p>0.                          \tag{6.5}
\]

Hence no raw proper-coalition merger is norm precompact.

#### Proof

Pair (6.4) with a fixed bounded \(h\), absorb \(h\) into the boundary
reader, and apply order-\(k\) mixing to the \(k\) separated role times.
At least one nonboundary reader is centered, so the limit is zero.  Apply
the same order-\(k\) statement to \(|f_i|^p\) for the norm formula.
\(\square\)

### Proposition 6.4 (exact role-deletion criterion)

Let \(I\) be a proper coalition with \(|I|\geq2\), and let \(b\in I\).
Suppose there are uniformly bounded \(H_m\), in the \(t_b(m)\)-frame, such
that

\[
\{H_m:m\geq1\}\text{ is relatively compact in }L^1,              \tag{6.6}
\]

and

\[
\int U^{t_b(m)}(G_{I,m}-H_m)
   \prod_{j\notin I}U^{t_j(m)}f_j\,d\mu\longrightarrow0.          \tag{6.7}
\]

Then the bad limit (1.1) is impossible.

#### Proof

Pass to a subsequence with \(H_m\to H\) in \(L^1\).  Uniform boundedness
lets one replace \(H_m\) by \(H\) in (6.7).  The boundary time
\(t_b(m)\) and the remaining \(r-|I|\) role times are pairwise separated.
There are

\[
r-|I|+1\leq r-1
\]

fixed readers, so least-order minimality makes their correlation tend to
the product of their means.  At least one complementary reader is
centered, and the limit is zero.  Equations (6.7) and (1.1) would instead
make it \(\rho\ne0\), a contradiction. \(\square\)

Proposition 6.4 is the strongest surviving causal target.  The condition
is deliberately weaker than \(\|G_{I,m}-H_m\|_1\to0\): Theorem 6.3 proves
that such raw norm approximation can never yield a compact \(H_m\).
Only the one scalar pairing in (6.7) needs to be captured.

---

## 7. Bilateral coupling and the moving two-point bridge

Take three ordered sites

\[
t_-(m)<t_0(m)<t_+(m),\qquad
d_m=t_0(m)-t_-(m),\quad e_m=t_+(m)-t_0(m).
\]

For a fixed centered \(f\ne0\), define the exact boundary-frame readers

\[
A_m=U^{d_m}f,\qquad B_m=U^{-e_m}f.                    \tag{7.1}
\]

After placing \(A_m\) at \(t_-(m)\) and \(B_m\) at \(t_+(m)\), both
physical variables equal \(U^{t_0(m)}f\).  Therefore

\[
\int U^{t_-(m)}A_m\;U^{t_+(m)}B_m\,d\mu=\|f\|_2^2.    \tag{7.2}
\]

Theorem 3.1 and Proposition 3.2 give finite boundary-tail predictors
\(\widetilde A_m,\widetilde B_m\) with any prescribed errors
\(\varepsilon_m\downarrow0\).  Their matched coefficient obeys

\[
\left|
\int U^{t_-}\widetilde A_m\,U^{t_+}\widetilde B_m\,d\mu
-\|f\|_2^2
\right|
\leq
\varepsilon_m(\|A_m\|_2+\|B_m\|_2+\varepsilon_m).     \tag{7.3}
\]

This is a genuine finite moving two-point witness.

On the other hand, mixing gives

\[
A_m\rightharpoonup0,\qquad B_m\rightharpoonup0,\qquad
\|A_m\|_2=\|B_m\|_2=\|f\|_2.                          \tag{7.4}
\]

Accurate finite predictors inherit (7.4).  Any nested diagonal selection
therefore has weak limits \(0,0\), while the synchronized pairing (7.3)
stays positive.  Inner products are not jointly continuous for two weakly
convergent sequences.  The bilateral construction has produced the
standard matched-escape geometry, not a fixed two-point coefficient.

There are only three possible placements:

1. Fixed windows immediately adjacent to \(t_0(m)\) fit inside the two
   gaps and use fixed decoder maps, but their mutual physical separation
   is bounded.  They remain one role cluster.
2. Windows transported to \(t_-(m)\) and \(t_+(m)\) give the escaping
   two-point distance in (7.2), but both boundary readers move as in
   (7.4).
3. A window spanning a positive fraction of a gap may achieve small relay
   error, but it is neither a fixed endpoint reader nor a separated fixed
   role block.

No fourth placement is hidden in bilateral tail measurability.

---

## 8. Entropy equality and conditional mutual information

Let \(\lambda\) be the zero-entropy role-process cluster and let
\(W_i^L=X^{(i)}_{[0,L)}\).  Put

\[
H_L=H(W_i^L),\qquad
K_L=H(W_0^L,\ldots,W_{r-1}^L),\qquad
\Delta_L=rH_L-K_L.                                    \tag{8.1}
\]

Every proper role family is a product as a complete process, so

\[
H(W_J^L)=|J|H_L\quad(J\subsetneq[r]).                 \tag{8.2}
\]

### Proposition 8.1 (the exact pure-synergy table)

For every \(L\),

\[
0\leq\Delta_L\leq H_L=o(L).                           \tag{8.3}
\]

If \(A,B,C\) partition \([r]\) and \(A,B\ne\varnothing\), then

\[
I(W_A^L;W_B^L\mid W_C^L)=\Delta_L.                   \tag{8.4}
\]

In particular, for an ordering of the roles,

\[
I(W_0^L;W_{\{1,\ldots,k\}}^L)=0\quad(k\leq r-2),
\qquad
I(W_0^L;W_{\{1,\ldots,r-1\}}^L)=\Delta_L.             \tag{8.5}
\]

Thus the information-reveal martingale has one final jump, not \(r-1\)
smaller jumps.

#### Proof

Subadditivity gives \(K_L\leq rH_L\), while projection to any \(r-1\)
roles gives \(K_L\geq(r-1)H_L\).  This proves the first two inequalities;
zero entropy gives \(H_L=o(L)\).  For (8.4), use (8.2):

\[
\begin{aligned}
I(W_A;W_B\mid W_C)
&=H(W_{A\cup C})+H(W_{B\cup C})-H(W_C)-H(W_{[r]})\\
&=(r-|B|)H_L+(r-|A|)H_L
  -(r-|A|-|B|)H_L-K_L\\
&=\Delta_L.
\end{aligned}
\]

Equation (8.5) follows directly from proper-family independence and the
complementary-cut case of (8.4). \(\square\)

The retained one-site top coefficient forces a positive, but only
scale-independent, information amount.  Let
\(M=\prod_i\|f_i\|_\infty\).  Pinsker's inequality and the one-site test
\(\prod_i f_i\) give

\[
\Delta_1\geq\frac{|\rho|^2}{2M^2},\qquad
\Delta_L\geq\Delta_1.                                 \tag{8.6}
\]

The same finite secret can therefore be reused at all times while
\(\Delta_L/L\to0\).  Neither chain-rule averaging nor conditional mutual
information creates an unconditional pair coefficient.

For fair signs with

\[
\Pr(Z_0=z_0,\ldots,Z_{r-1}=z_{r-1})
=2^{-r}\left(1+\theta\prod_i z_i\right),              \tag{8.7}
\]

all proper marginals are product and every identity
(8.3)--(8.5) is exact.  At \(\theta=1\), the last sign is the parity of
the others and \(\Delta=\log2\).  This is the hidden-parity obstruction to
every proposal which tries to distribute the final conditional-information
jump among proper coalitions.

---

## 9. Exact theorem-strength gap classification

The preceding results separate four logically different assertions.

### 9.1 Unconditional consequences already proved

From twofold mixing, least-order minimality, graph provenance, and the
Pinsker theorem one obtains:

* the relative-independent cluster identity (0.1);
* one fixed mixing zero-entropy finite name and fixed one-site readers;
* exact remote-past, remote-future, and bilateral measurability;
* finite MAP and \(L^2\) martingale predictors with formulas
  (3.7)--(3.9) and (4.2)--(4.3);
* endpoint-local predictors which fit every sufficiently large ordered gap;
* the causal relay (4.5)--(4.7);
* the moving bilateral two-point coefficient (7.3);
* the pure-synergy CMI identities (8.4)--(8.5).

None changes an ordinary fixed-reader \(r\)-point limit into a lower-order
fixed-reader limit.

### 9.2 Sufficient statements which would lower the order

Each of the following is theorem-strength and sufficient.

1. **Defect-selective compact capture.**  Produce \(H_m\) satisfying
   (6.6)--(6.7) at one proper coalition.
2. **Fixed finite boundary reader.**  Produce one fixed boundary cylinder
   which predicts a nonconstant escaping role with a fixed advantage.
   Lemma 5.2 would already contradict twofold mixing.
3. **Fitted collective predictor plus compactness.**  Capture the top
   pairing in a window strictly inside one actual gap and prove that its
   boundary-frame output lies in a fixed norm-compact family.  Geometric
   fit without compactness is insufficient.
4. **Fixed unconditional common datum.**  Derive fixed nonconstant
   functions of two proper remote coalitions with a nonzero ordinary
   two-point coefficient.  Formula (8.4) gives only conditional
   information after the other roles are revealed.

Proposition 6.4 proves item 1.  Items 2 and 4 contradict ordinary
twofold mixing directly.  Item 3 reduces to item 1 after taking a strong
cluster point.

### 9.3 Statements ruled out by the present audit

The following cannot be the missing general theorem.

* Accurate reconstruction of a raw role together with norm precompactness:
  Corollary 6.2 rules it out.
* Accurate reconstruction of a raw proper coalition together with norm
  precompactness: Theorem 6.3 rules it out.
* A fixed-width remote boundary decoder: Lemma 5.2 rules it out.
* Joint continuity of the two-sided bridge under weak subsequences:
  (7.3)--(7.4) give an exact counteridentity.
* Splitting \(\Delta_L\) among earlier reveal steps:
  (8.5) and hard parity rule it out.
* Treating a fitted growing block as a fixed observable in lower-order
  mixing: its alphabet, map, and support all depend on \(m\).

The remaining target is narrow: a **top-pairing compressor** which is
compact without being a norm approximation to the raw transported
coalition.  This is strictly weaker than a uniform decoder and strictly
stronger than zero-entropy tail determinism.

---

## 10. Adversarial models

### 10.1 A genuine mixing zero-entropy rank-one name

Take any nontrivial mixing rank-one probability automorphism and a finite
Krieger generator.  Rank one gives zero entropy.  Theorem 3.1 makes every
remote past and future equal to the whole coded factor.  For every
nonconstant centered \(f\),

\[
U^{n}f\rightharpoonup0,\qquad\|U^nf\|_2=\|f\|_2.
\]

Thus finite remote decoders exist at every cutoff, but accurate decoders
necessarily escape every norm-compact family.  This is one fixed genuine
mixing zero-entropy system, not a changing finite model.  A mixing rank-one
map may even be chosen from a class known to mix in all finite orders, so
the stress itself has no bad multiple-mixing row.

This model validates (0.2) and refutes any attempt to infer compactness,
tail triviality, or a fixed remote decoder from zero entropy plus mixing.

### 10.2 Primitive noisy long recurrence

Fix one finite ordered shape

\[
0=s_0<s_1<\cdots<s_{r-1}=D
\]

and iid signs \(\varepsilon_n\) with \(E\varepsilon_n=\theta\),
\(|\theta|<1\).  Define

\[
X_{n+D}=\varepsilon_n\prod_{j=0}^{r-2}X_{n+s_j}.      \tag{10.1}
\]

The \(D\)-bit register has the uniform stationary law.  From every state,
the appended bit can be either sign with positive probability, so the
register chain is the primitive binary de Bruijn chain with biased
transition probabilities.  Its two-sided shift mixes in all finite orders.
At every translate of the chosen shape,

\[
\prod_{j=0}^{r-1}X_{n+s_j}=\varepsilon_n,             \tag{10.2}
\]

and the shape law is exactly (8.7).  Hence every proper marginal, every
CMI identity, and every all-cut conditional table in this report occurs in
an actual mixing process.

The entropy rate is \(H(\varepsilon_0)>0\).  At
\(|\theta|=1\) the recurrence becomes deterministic but the finite register
ceases to be mixing.  Letting \(D\to\infty\) changes the process.  This
three-way ledger is exact:

\[
\text{one fixed long pure-top table}
+\text{ all-orders mixing}
+\text{ finite-state stationarity}
\quad\Longrightarrow\quad
\text{positive noise entropy in this model}.          \tag{10.3}
\]

It shows that no finite conditional-probability or CMI inequality can be
the missing one-source escaping-row theorem.

### 10.3 Hard hidden-parity blocks

At \(\theta=1\) in (8.7), choose \(r-1\) fair signs and make the last their
product.  Place these signs at prescribed sites of a finite word, repeat
the word periodically, and randomize the word and cyclic phase.  The
resulting stationary process has entropy zero; its bilateral tails recover
the hidden word and phase; and its selected sites have exact hard parity
with product proper marginals.  It is not mixing because of the finite
phase/word factor.

Equivalently, one can paint the same finite law on the safe levels of a
Rokhlin tower in any aperiodic system.  The error is at most the tower
complement plus the shape diameter divided by the tower height.  The
partition, tower, and scale then move.  This tests every finite-window
lemma but is not an escaping bad row for one fixed generator.

### 10.4 Signed and interlaced input rows

Rows such as

\[
(-m^3,\; 2m,\; -m,\; 5m^2)
\]

have no role-label order compatible with their signs.  Pairwise separation
still leaves a finite temporal permutation after a subsequence.  Common
translation produces (1.2), readers follow their labels, and every causal
formula depends only on the ordered adjacent gaps.  Reversing time swaps
past and future relays.  No argument in this report assumes an arithmetic
progression, comparable gap sizes, positive original times, or a
row-independent temporal role order before subselection.

### 10.5 Stress summary

| Model | mixing | entropy | exact remote tails | pure-top finite table | fixed escaping bad row |
|---|---:|---:|---:|---:|---:|
| mixing rank-one finite name | yes | zero | yes | not required | no |
| primitive noisy recurrence, fixed shape | all orders | positive | not the zero-entropy mechanism | yes | no |
| periodic hidden-parity block | no | zero | yes | yes | no |
| finite Rokhlin painting | finite-stage only | no rate conclusion | approximate | yes | no |
| hypothetical least-order cluster after Pinsker | twofold and lower orders | zero | yes | top defect | this is the target |

The models fail in different columns.  None is presented as a
counterexample to multiple mixing.

---

## 11. Audit checklist and final boundary

1. The Pinsker step is the relative-independent cluster identity (0.1),
   proved from relative-K mixing before choosing a symbolic generator.
2. The ambient transformation need not have finite entropy.  The finite
   generator is chosen only after passing to the nontrivial zero-entropy
   factor.
3. Cylinder approximation is fixed before the row limit and controlled
   uniformly by (2.6).
4. Arbitrary signed rows are handled by a finite order-type subsequence and
   a common translation; all limits remain ordinary.
5. Remote-past and bilateral-tail measurability are exact infinite-algebra
   statements.  Finite predictors retain their cutoff and window
   quantifiers.
6. The causal relay (4.5) places an actual finite decoder at a chosen point
   of a gap and records its accumulated error.
7. Fitting a window and fixing its observable are separate requirements.
   Ordinary lower-order mixing is never applied to a moving decoder.
8. Two-sided predictors give the exact moving bridge (7.3), not a fixed
   two-point witness.
9. Conditional mutual information is computed exactly; conditioning on
   the remaining roles is never discarded.
10. Accurate individual or proper-coalition predictors are proven diffuse,
    not merely declared nonuniform.
11. Every adversarial model is labeled by the hypothesis it omits.

The unconditional one-dimensional mechanism is therefore:

\[
\boxed{\text{exact tail recovery}
\ \Longrightarrow\ \text{finite causal relays}
\ \Longrightarrow\ \text{moving matched witnesses},}
\]

while the theorem-strength missing arrow is

\[
\boxed{\text{moving top pairing}
\ \Longrightarrow\ \text{a compact fixed boundary reader}.}
\]

Theorem 6.1 shows that this missing arrow cannot proceed by accurately
transporting any raw proper role.  A future attack must compress the
full-coalition defect in the weak pairing sense of (6.7), or introduce a
new off-diagonal identity which fixes one boundary reader before taking
the ordinary row limit.
