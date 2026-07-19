# R-652 — Multiscale sparse relays: an exact compiler and the endpoint/arithmetic wall

**Status.** Completed mechanism analysis and self-audit.  There is a useful new
multiscale composition lemma, including a branch-compensated zero-entropy
catalogue, but it does not close the least-order induction.  No unrestricted
multiple-mixing conclusion is claimed.

## 0. Verdict

Let an invertible mixing automorphism first fail mixing at order
\(r\geq3\), and keep one arbitrary signed, pairwise-separated bad row.  The
legitimate relative-Pinsker reduction puts the same row and a nonzero defect
in a mixing zero-entropy factor.  A finite symbolic process sufficient for
the fixed readers can then be chosen **without** assuming that the original
system has a finite generator.

For that finite process, zero entropy does support a real sparse-relay
calculus.  A one-letter decoder with query set \(S_k\), arity \(b_k\), and
error \(e_k\) can be composed with other translated decoders.  For a word
\({\bf k}=(k_1,\ldots,k_m)\), the exact ledger is

\[
 S_{\bf k}=S_{k_1}+\cdots+S_{k_m},\qquad
 |S_{\bf k}|\leq\prod_{j=1}^m b_{k_j},                 \tag{0.1}
\]

and

\[
 E_{\bf k}\leq
 \sum_{j=1}^m e_{k_j}\prod_{h<j}b_{k_h}.              \tag{0.2}
\]

No independence of the decoder failures is used.  If
\(S_k\subset[q_k-w_k,q_k-1]\), then a composition with nominal displacement
\(d=\sum_jq_{k_j}\) queries only

\[
 [d-\textstyle\sum_jw_{k_j},\ d-m].                  \tag{0.3}
\]

Thus (0.1)--(0.3) quantify the decoded block, physical support, span,
branching, and accumulated total-variation/\(L^1\) loss.

The branching factor can genuinely be prepaid.  Given arbitrary remote
cutoffs \(N_k\) and a total error budget \(\eta>0\), zero entropy permits a
fixed countable catalogue, chosen recursively, such that every finite
composition using each catalogue entry at most once, in increasing
catalogue order, has error at most \(\eta\).  At stage \(k\), the required
one-step error is divided by the product of all earlier arities.  This is a
strict improvement over the earlier linear \(s e_L\) relay estimate.

There is also a joint-block version.  It decodes an entire parent query
block at once, so errors add with no branching factor.  Its state block and
decoder map change at every edge, however, and its endpoint is again chosen
only after the parent block and requested accuracy are fixed.

The proposed all-gap compiler fails at the next assertion, before mixing can
be invoked.

1. If positive denominations \(q_k\) may each be used at most \(B\) times,
   they represent every integer exactly only if

   \[
   q_0=1,\qquad q_{k+1}\leq1+B\sum_{j\leq k}q_j.       \tag{0.4}
   \]

   A genuinely superincreasing decoder-endpoint sequence violates (0.4),
   and the explicit integers
   \(B\sum_{j\leq k}q_j+1\) lie in its representation holes.  A
   superlacunary bad row may choose precisely those gaps.
2. Dyadic denominations satisfy (0.4) for \(B=1\), but then scale \(k\)
   must have all of its queries before the prescribed endpoint \(2^k\).
   Zero entropy gives

   \[
   \forall N\ \forall\epsilon>0\ \exists M\geq N
       \ \exists D_{N,M},                              \tag{0.5}
   \]

   not an upper bound \(M<2^k\).  Branch compensation asks for errors much
   smaller than \(1/\prod_{j<k}b_j\), making the missing fitted-radius
   estimate sharper, not weaker.
3. Choosing \(q_k\) after the successful horizon \(M_k\) makes (0.5)
   legal but loses (0.4).  Choosing \(q_k\) first preserves the additive
   basis but asks for an unavailable two-parameter prediction modulus.
   This is an exact endpoint/arithmetic incompatibility, not the old
   \(s e_L\) union bound in different notation.
4. Even on a row for which every support fits and the total error is
   summable, transporting a nonconstant left reader to a right boundary
   produces a normalized reader asymptotic to \(U^{-d_m}f\).  It is weakly
   null, has nonvanishing norm, and is not norm precompact.  Merging it with
   the adjacent fixed reader therefore leaves one **moving** test in an
   \((r-1)\)-point correlation.  Lower-order mixing applies only to fixed
   tests (uniformly to norm-precompact families), so the induction has not
   descended.
5. Fixing the whole countable decoder catalogue before invoking mixing does
   not help.  For any mixing \(U\), fixed \(b\in L^2_0\), and
   \(d_k\to\infty\), the pre-fixed library
   \(v_k=U^{-d_k}b\) satisfies

   \[
   v_k\rightharpoonup0,\qquad
   \langle b,U^{d_k}v_k\rangle=\|b\|_2^2.             \tag{0.6}
   \]

   The index selected by the moving gap is itself moving.

The last obstruction is realizable in a single system already mixing of
all orders: a zero-entropy Gaussian automorphism with singular Rajchman
spectral measure.  Its binary sign factor has, at every prescribed remote
cutoff, finite predictors with any prescribed summable errors.  The gaps
can be chosen recursively so that all predictor blocks fit and are
superlacunary.  After normalization the predictors satisfy (0.6) up to the
summable errors.  Hence neither better error bookkeeping nor fixing every
decoder in advance supplies the missing uniformity.

The strongest surviving result is Theorem 3.2 below, the
branch-compensated sparse catalogue, together with the joint-block chain in
Theorem 3.4 and the exact arithmetic criterion (0.4).  They separate three
costs that must not be conflated: prediction error, query branching, and
endpoint geometry.  The first two can be solved rate-free; the third cannot.

---

## 1. Least failed order and the exact finite symbolic reduction

Use the Koopman convention \(U^nf=f\circ T^n\).  Suppose \(T\) is mixing
and \(r\geq3\) is the least order at which mixing fails.  Standard
centering and a finite phase selection give fixed real bounded centered
readers \(f_0,\ldots,f_{r-1}\), a number \(\rho>0\), and integer rows
\(n_i(m)\) such that

\[
 \min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty,
 \qquad
 \left|\int\prod_{i<r}U^{n_i(m)}f_i\,d\mu\right|\geq\rho.       \tag{1.1}
\]

There are finitely many temporal order types.  After a subsequence, carry
the reader labels with the one fixed ordering permutation and subtract the
least time.  Thus

\[
 0=t_0(m)<t_1(m)<\cdots<t_{r-1}(m),\qquad
 d_i(m):=t_{i+1}(m)-t_i(m)\longrightarrow\infty.       \tag{1.2}
\]

This treats arbitrary negative, positive, and interlaced input rows.  No
role reader has been replaced merely to make the times ordered.

### 1.1 The only Pinsker theorem imported

Let \(\Pi=\Pi(T)\) be the completed Pinsker algebra.  The exact standard
input is the fixed-arity relative Pinsker--K theorem:

\[
 \left\|
 E\!\left(\prod_{i<k}U^{a_i(m)}h_i\mid\Pi\right)
 -\prod_{i<k}U^{a_i(m)}E(h_i\mid\Pi)
 \right\|_2\longrightarrow0                           \tag{1.3}
\]

for every fixed finite \(k\), fixed bounded \(h_i\), and every signed
array whose pairwise differences escape.  Its hypotheses are an invertible
automorphism of a standard probability space and the completed Pinsker
factor.  It does not require finite entropy of the ambient system or a
finite generator for that system.

Put \(g_i=E(f_i\mid\Pi)\).  Integrating (1.3) at arity \(r\) shows that the
same rows retain the full defect with the fixed \(g_i\)'s.  Factors inherit
all already known mixing orders.  If the Pinsker factor were mixing of order
\(r\), (1.3) would make \(T\) mixing of order \(r\).  Consequently the
Pinsker factor is nontrivial, mixing through order \(r-1\), fails order
\(r\) on the same rows, and has entropy zero.

This is the legitimate reduction needed below.  Merely saying that a
cluster joining has zero entropy would not imply the fixed-reader identity
(1.3).

### 1.2 A finite process without a generator assumption

It is unnecessary to invoke any generator theorem.  Normalize
\(\|g_i\|_\infty\leq1\).  Approximate the finitely many \(g_i\)'s in
\(L^1\) by bounded simple functions, join their finite level-set
partitions into one finite partition \(\alpha\), and center the
approximants.  The telescoping estimate

\[
 \left|\int\prod_iU^{a_i}g_i-\int\prod_iU^{a_i}g'_i\right|
 \leq\sum_i\|g_i-g'_i\|_1
      \prod_{j\ne i}\max(\|g_j\|_\infty,\|g'_j\|_\infty)        \tag{1.4}
\]

is uniform in every signed tuple.  Fix the approximation before letting
\(m\to\infty\), small enough to retain (say) a defect \(\rho/2\).

Let

\[
 X_n(x)=\alpha(T^nx),\qquad n\in\mathbb Z.             \tag{1.5}
\]

The orbit factor generated by this finite name has entropy zero because it
is a factor of the Pinsker factor.  All retained readers are one-site
functions of \(X_n\).  The process factor need not be the whole Pinsker
factor; it only needs to carry the fixed defect.

If desired, Krieger's theorem can instead be invoked **after** the Pinsker
reduction: a nontrivial mixing zero-entropy factor is aperiodic and admits a
finite generator.  That optional route says nothing about a finite
generator for the original, possibly infinite-entropy, automorphism.

From now on \(X=(X_n)_{n\in\mathbb Z}\) is a fixed stationary
finite-alphabet zero-entropy process, and \(\mathcal B_X\) is its complete
orbit sigma-algebra.

---

## 2. What zero entropy says about finite remote blocks

Write

\[
 \mathcal F_{a:b}=\sigma(X_j:a\leq j\leq b),\qquad
 \mathcal F_{\geq N}=\sigma(X_j:j\geq N).              \tag{2.1}
\]

### Lemma 2.1 (remote half-line determinism)

For every integer \(N\), modulo null sets (equivalently, after completion),

\[
 \mathcal F_{\geq N}=\mathcal B_X,                    \tag{2.2}
\]

and the analogous remote-past identity holds.

#### Proof

The entropy-rate formula gives

\[
 H(X_0\mid X_1,X_2,\ldots)=h(X)=0.                   \tag{2.3}
\]

Thus \(X_0\) is measurable from its strict future.  Shift (2.3) and
induct downward from \(N-1\) to recover every coordinate before \(N\) from
\(\mathcal F_{\geq N}\).  The reverse-time argument proves the past
identity. \(\square\)

For finite \(F\subset\mathbb Z\), a cutoff \(N>\max F\), and \(M\geq N\),
let

\[
 e(F;N,M)=\min_D
 \Pr\{D(X_{[N,M]})\ne X_F\},                          \tag{2.4}
\]

where the minimum is over deterministic maps from
\(\mathcal A^{[N,M]}\) to \(\mathcal A^F\), and inequality means inequality
of the entire word.

### Lemma 2.2 (fully quantified finite-block prediction)

For every finite \(F\), fixed cutoff \(N>\max F\), and \(\epsilon>0\),
there are a finite \(M\geq N\) and a deterministic block decoder satisfying

\[
 e(F;N,M)<\epsilon.                                   \tag{2.5}
\]

Equivalently,

\[
 \forall F\ \forall N>\max F\ \forall\epsilon>0\
 \ \exists M\geq N\ \exists D.                     \tag{2.6}
\]

#### Proof

The finite algebras \(\mathcal F_{N:M}\) increase to
\(\mathcal F_{\geq N}=\mathcal B_X\).  The conditional law of \(X_F\)
therefore converges almost surely to a point mass.  Its MAP error decreases
to zero.  A deterministic MAP choice gives (2.5). \(\square\)

The order of the quantifiers in (2.6) is essential.  It supplies no
function \(M(N,\epsilon)\) with a prescribed upper bound, no uniformity in
moving \(F\), and no statement about a decoder confined to an annulus such
as \([2^{k-1},2^k)\).

If \(D(X_{[N,M]})\) predicts a finite word with failure probability
\(e\), its law is coupled to the true word with disagreement probability
\(e\).  Hence

\[
 d_{\rm TV}(\mathcal L(D),\mathcal L(X_F))\leq e,      \tag{2.7}
\]

and, for \(|h|\leq C\),

\[
 \|h(D)-h(X_F)\|_1\leq2Ce,\qquad
 \|h(D)-h(X_F)\|_2^2\leq4C^2e.                       \tag{2.8}
\]

These coupling estimates will be used after decoder composition.

---

## 3. Exact multiscale composition

### 3.1 One-letter decoders

A one-letter decoder is a pair \(D=(S,\phi)\), where
\(S\subset\mathbb Z_{>0}\) is finite and nonempty and
\(\phi:\mathcal A^S\to\mathcal A\).  Define

\[
 e(D)=\Pr\{\phi(X_S)\ne X_0\},\quad
 b(D)=|S|,\quad
 \ell(D)=\min S,\quad u(D)=\max S.                   \tag{3.1}
\]

For finite sets, \(A+B=\{a+b:a\in A,b\in B\}\) denotes the Minkowski
sum.

### Theorem 3.1 (symbolwise sparse-relay compiler)

Let \(D_k=(S_k,\phi_k)\), \(1\leq k\leq m\), be one-letter decoders.
There is a deterministic composite decoder \(\Phi_{1:m}\) which predicts
\(X_0\) from the finite set

\[
 S_{1:m}=S_1+\cdots+S_m.                              \tag{3.2}
\]

Its evaluation tree has \(\prod_{k=1}^m b_k\) leaves counted with
multiplicity, and

\[
 |S_{1:m}|\leq\prod_{k=1}^m b_k,                      \tag{3.3}
\]

\[
 \min S_{1:m}=\sum_k\ell(D_k),\qquad
 \max S_{1:m}=\sum_k u(D_k),                         \tag{3.4}
\]

\[
 E_{1:m}:=\Pr\{\Phi_{1:m}(X_{S_{1:m}})\ne X_0\}
 \leq\sum_{j=1}^m e(D_j)\prod_{h<j}b(D_h).           \tag{3.5}
\]

No independence assumption occurs in (3.5).

If \(F\subset\mathbb Z\) is a finite target block, applying the same
composite at each \(f\in F\) predicts \(X_F\) from \(F+S_{1:m}\), with
joint failure probability at most

\[
 |F|E_{1:m}.                                         \tag{3.6}
\]

Consequently (2.7)--(2.8) apply with \(e=|F|E_{1:m}\).

#### Proof

The assertion is recursive.  To evaluate the outer map \(\phi_1\), predict
each required \(X_s\), \(s\in S_1\), by a translate of the composite of
\(D_2,\ldots,D_m\).  Its physical leaves are

\[
 \bigcup_{s\in S_1}(s+S_{2:m})=S_1+S_{2:m}.          \tag{3.7}
\]

This proves (3.2)--(3.4).  Let \(E_{2:m}\) be the inner error.  If the
outer decoder is correct on the true symbols \((X_s)_{s\in S_1}\) and all
\(b_1\) inner predictions are correct, the final output is correct.  By
stationarity every inner prediction has error \(E_{2:m}\), so

\[
 E_{1:m}\leq e(D_1)+b(D_1)E_{2:m}.                   \tag{3.8}
\]

Induction gives (3.5).  Apply the same argument at every target coordinate
and union bound to obtain (3.6). \(\square\)

Repeated physical leaves in the Minkowski sum are queried only once, so
(3.3) can be strict.  Formula (3.5), however, correctly counts the
evaluation-tree occurrences whose prediction failures could affect
different parent inputs.

### 3.2 The branch-compensated catalogue

The product in (3.5) shows that unweighted summability of the one-step
errors is not enough.  Zero entropy can nevertheless compensate for the
branching when every catalogue entry is used at most once.

### Theorem 3.2 (rate-free branch compensation)

Let \(\mathbb N=\{0,1,2,\ldots\}\).  Fix arbitrary positive lower bounds
\(\underline N_0,\underline N_1,\ldots\) and \(\eta>0\).  There are
successive finite intervals \(S_k=[N_k,M_k]\), with
\(N_k\geq\underline N_k\) and \(N_k>M_{k-1}\) for \(k>0\), and fixed
decoders \(D_k\) such that for
**every nonempty** finite subset

\[
 K=\{k_1<\cdots<k_m\}\subset\mathbb N,               \tag{3.9}
\]

write \(S_K=S_{k_1}+\cdots+S_{k_m}\) and let \(\Phi_K\) be the
increasing-order composite from Theorem 3.1.  Then

\[
 \Pr\{\Phi_K(X_{S_K})\ne X_0\}\leq\eta.              \tag{3.10}
\]

More precisely, the construction ensures

\[
 e(D_k)\leq
 \frac{\eta 2^{-k-1}}{B_{k-1}},\qquad
 B_{k-1}:=\prod_{j<k}|S_j|,\quad B_{-1}=1,            \tag{3.11}
\]

and therefore

\[
 E_K\leq\sum_{k\in K}e(D_k)
             \prod_{\substack{j\in K\\j<k}}|S_j|
 \leq\sum_{k\in K}\eta2^{-k-1}<\eta.                \tag{3.12}
\]

All decoder maps and supports are fixed simultaneously after this recursive
construction; none depends on the later subset \(K\).

#### Proof

Suppose \(S_j,D_j\) have been chosen for \(j<k\).  The finite number
\(B_{k-1}\) is now known.  Choose
\(N_k\geq\underline N_k\), also above \(M_{k-1}\) when \(k>0\), and apply
Lemma 2.2 to the one-letter target, this cutoff, and the positive accuracy
on the right side of (3.11).
This produces a finite \(M_k\) and a MAP decoder.  Continue recursively.
For a finite \(K\), Theorem 3.1 and
\(\prod_{j\in K,j<k}|S_j|\leq B_{k-1}\) give (3.12).
\(\square\)

This theorem is genuinely stronger than iterating one decoder and paying
\(s e_L\): the distance and the number of used scales may be arbitrarily
large, while the total certified error stays below one preassigned
\(\eta\).

There are three precise limitations.

1. The decoder endpoint \(M_k\), and hence its natural nominal jump, is an
   output of the accuracy request.  No upper bound has been proved.
2. Catalogue order matters.  If scales are composed in another order, the
   branching weights in (3.5) change.
3. For \(a_k\) repeated uses of the same decoder, in increasing scale order,
   the exact bound becomes

   \[
   \sum_k e_k
      \left(\prod_{j<k}b_j^{a_j}\right)
      (1+b_k+\cdots+b_k^{a_k-1}).                    \tag{3.13}
   \]

   The factor containing \(b_k\) is not known when the accuracy at scale
   \(k\) is first requested.  Bounded multiplicity \(B>1\) therefore
   requires (3.13) as an extra quantitative hypothesis, or a joint-block
   replacement; it is not automatic from (2.6).  The 0--1 case already
   covers dyadic binary representations.

### 3.3 Location and span

For a decoder support \(S_k=[N_k,M_k]\), define

\[
 q_k=M_k+1,\qquad w_k=q_k-N_k.                        \tag{3.14}
\]

Then \(S_k\subset[q_k-w_k,q_k-1]\).  If a subset \(K\) represents a
nominal gap

\[
 d=\sum_{k\in K}q_k,\qquad m=|K|,                    \tag{3.15}
\]

Theorem 3.1 gives

\[
 S_K\subset
 \left[d-\sum_{k\in K}w_k,\ d-m\right].             \tag{3.16}
\]

Thus every query lies strictly before the right endpoint \(d\).  It also
lies strictly after the left endpoint exactly when

\[
 \sum_{k\in K}w_k<d.                                 \tag{3.17}
\]

The boundary-layer span is at most \(\sum_{k\in K}(w_k-1)\), and the
number of distinct physical queries is at most \(\prod_{k\in K}|S_k|\).
Zero entropy proves finiteness of every \(w_k\), but it gives neither a
bound on \(w_k/q_k\) nor a sparsity/density estimate for the Minkowski
sum.

### 3.4 Joint-block composition

Branching is not intrinsic if the entire parent query block is decoded at
once.

### Theorem 3.3 (joint-block chain)

Let \(F_0,F_1,\ldots,F_m\) be finite coordinate sets and let

\[
 \Psi_j:\mathcal A^{F_j}\longrightarrow\mathcal A^{F_{j-1}}
 \quad(1\leq j\leq m)                                \tag{3.18}
\]

satisfy

\[
 \Pr\{\Psi_j(X_{F_j})\ne X_{F_{j-1}}\}\leq\epsilon_j. \tag{3.19}
\]

Then \(\Psi_1\circ\cdots\circ\Psi_m\) decodes \(X_{F_0}\) from
\(X_{F_m}\) with

\[
 \Pr\{(\Psi_1\circ\cdots\circ\Psi_m)(X_{F_m})
              \ne X_{F_0}\}
 \leq\sum_{j=1}^m\epsilon_j.                         \tag{3.20}
\]

#### Proof

If every edge decoder is correct on the corresponding true block, their
composition is correct.  Union bound the edge-failure events. \(\square\)

### Theorem 3.4 (zero-entropy summable block chain)

Given a finite \(F_0\), positive accuracies \(\epsilon_j\) with
\(\sum_j\epsilon_j<\infty\), and an arbitrary requested lower cutoff at
each stage, zero entropy recursively constructs finite sets \(F_j\) beyond
that cutoff and fixed maps \(\Psi_j\) satisfying (3.19).  Every finite
prefix then has the error bound (3.20).

#### Proof

At stage \(j\), the parent \(F_{j-1}\) is already fixed.  Apply Lemma 2.2
to that entire finite target block and the requested cutoff. \(\square\)

Theorem 3.4 removes the product branching cost completely.  What it does
not produce is a reusable scale map: \(F_j\) and \(\Psi_j\) are tailored to
the whole parent block \(F_{j-1}\).  The endpoint of \(F_j\) is still
chosen after the requested error, and different additive-representation
paths require different parent blocks and hence different maps.  A
countable decoder tree can be fixed recursively, but a row selects a moving
branch of that tree.

---

## 4. Exact additive arithmetic and the endpoint conflict

### Theorem 4.1 (bounded-digit completeness criterion)

Let

\[
 1=q_0<q_1<q_2<\cdots                                  \tag{4.1}
\]

be positive integers, and fix an integer \(B\geq1\).  Every nonnegative
integer has a finite representation

\[
 d=\sum_{k\geq0}a_kq_k,\qquad a_k\in\{0,1,\ldots,B\}, \tag{4.2}
\]

if and only if

\[
 q_{k+1}\leq1+B\sum_{j=0}^kq_j
 \quad\text{for every }k.                            \tag{4.3}
\]

Under (4.3), the denominations through \(q_k\) represent every integer in

\[
 [0,B\sum_{j=0}^kq_j].                                \tag{4.4}
\]

#### Proof

Suppose the first \(k\) denominations cover \([0,S]\), where
\(S=B\sum_{j<k}q_j\).  Using the digit \(a\in\{0,\ldots,B\}\) at
\(q_k\) gives the intervals

\[
 [a q_k,a q_k+S].                                    \tag{4.5}
\]

They join without an integer gap exactly when \(q_k\leq S+1\), and their
union is \([0,Bq_k+S]\).  Induction proves sufficiency and (4.4).

For necessity, if \(q_{k+1}>1+B\sum_{j\leq k}q_j\), the integer
\(1+B\sum_{j\leq k}q_j\) is larger than every sum of the first
\(k+1\) denominations and smaller than the next denomination.  It is not
representable. \(\square\)

For \(B=1\), dyadic \(q_k=2^k\) saturates (4.3).  Conversely, (4.3)
forces at most exponential growth: if
\(R_k=1+B\sum_{j\leq k}q_j\), then

\[
 R_{k+1}\leq(B+1)R_k.                                \tag{4.6}
\]

### Corollary 4.2 (superincreasing holes)

If infinitely many \(k\) satisfy

\[
 q_{k+1}>1+B\sum_{j\leq k}q_j,                       \tag{4.7}
\]

then

\[
 d_k=1+B\sum_{j\leq k}q_j                            \tag{4.8}
\]

is an unrepresentable gap at every such \(k\).  If the ratios are made
successively large, the \(d_k\)'s are superlacunary and pairwise escaping.
Thus a bad row can jump over every available lower scale while remaining
below the next one.

This is an arithmetic obstruction, independent of decoder accuracy.

### 4.1 Why the zero-entropy catalogue naturally becomes lacunary

At stage \(k\) of Theorem 3.2, the accuracy request is fixed only after all
earlier arities are known.  Lemma 2.2 then returns an endpoint \(M_k\).
Making the intervals disjoint, or leaving room for earlier supports, asks
for a cutoff above all previous endpoints.  The natural denomination is
\(q_k=M_k+1\).  Nothing bounds it by the right side of (4.3).

One may force the cutoff to satisfy

\[
 N_k>1+B\sum_{j<k}q_j.                               \tag{4.9}
\]

Then the decoder supports are beautifully separated and all the error
estimates remain true, but the resulting denominations necessarily have
the holes (4.8).  This is the superlacunary stress in its exact form.

### 4.2 Why dyadic scales ask for a new theorem

Prescribe \(q_k=2^k\).  A scale-\(k\) decoder that fits before its nominal
endpoint must satisfy

\[
 \max S_k\leq2^k-1.                                  \tag{4.10}
\]

If it is to occupy only the last \(w_k\) sites of that jump, it must also
satisfy

\[
 \min S_k\geq2^k-w_k.                                \tag{4.11}
\]

The branch-compensated compiler needs, in addition,

\[
 e(D_k)\leq
 \frac{\eta2^{-k-1}}{\prod_{j<k}|S_j|}.              \tag{4.12}
\]

Remote-half-line determinism says that after the lower endpoint in (4.11)
is fixed, some finite upper endpoint eventually attains (4.12).  It does
not say that this upper endpoint is below \(2^k\).  Even the unweighted
annular assertion

\[
 \min_{D:\mathcal A^{[2^{k-1},2^k)}\to\mathcal A}
 \Pr\{D(X_{[2^{k-1},2^k)})\ne X_0\}\longrightarrow0 \tag{4.13}
\]

is not supplied by (2.6).  Formula (4.12) is much stronger than (4.13).
Section 6.2 below likewise does not furnish a same-name counterexample to
(4.13); it gives a deliberately weaker filtration-rate warning.

Using the spanning block \([1,2^k)\) does give an error tending to zero,
but its width is essentially the whole gap.  Under composition, its
Minkowski span is likewise of the order of the nominal displacement.  This
is the earlier spanning-window mechanism, not a sparse boundary relay.

### 4.3 The exact horizon/threshold circle

The two possible choice orders are now explicit.

* **Accuracy first.**  Fix the earlier catalogue, demand (4.12), obtain
  \(M_k\), and put \(q_k=M_k+1\).  Decoder construction is legal, but
  additive completeness (4.3) can fail.
* **Arithmetic first.**  Fix \(q_k\) under the cap (4.3), then demand a
  decoder whose successful horizon satisfies \(M_k<q_k\).  This is a new
  fitted-radius assertion not supplied by Lemma 2.2.

If a later lower-order mixing step is also planned, the compiled boundary
function must be fixed before its mixing threshold is chosen.  Requiring
\(q_k\) to exceed that threshold while still satisfying the upper cap
(4.3) adds the same opposing inequalities.  Qualitative mixing says the
threshold is finite, not that it lies below the arithmetic cap.

A numerical adversary makes the logical gap transparent: after previous
denominations are fixed, assign the next required horizon or mixing
threshold to be

\[
 2+B\sum_{j\leq k}q_j.                               \tag{4.14}
\]

It is finite at every stage and therefore compatible with the pointwise
quantifier “eventually,” but no next denomination can be both above (4.14)
and below (4.3).  This numerical schedule is not asserted to be a
counterexample transformation.  Proposition 6.1 realizes the moving-reader
escape.  Section 6.2 realizes arbitrarily slow approximation of a fixed
reader through a pre-existing generator, but not the stronger same-name
one-letter assertion (4.13).

---

## 5. Decoder relocation still leaves a moving reader

Return to the ordered least-order row (1.2).  Consider adjacent roles
\(i,i+1\), with gap \(d_m=t_{i+1}(m)-t_i(m)\).  Suppose a finite relay
inside that gap produces a bounded physical predictor \(Q_m\) for the left
reader:

\[
 \|Q_m-U^{t_i(m)}f_i\|_1\leq\delta_m.                \tag{5.1}
\]

Normalize at the right endpoint and merge with the adjacent reader:

\[
 v_m=U^{-t_{i+1}(m)}Q_m,\qquad
 h_m=v_m f_{i+1}.                                    \tag{5.2}
\]

Let

\[
 R_m=\prod_{j\ne i,i+1}U^{t_j(m)}f_j.               \tag{5.3}
\]

Then the exact folded correlation is

\[
 \begin{aligned}
 &\int\prod_{j<r}U^{t_j(m)}f_j\,d\mu\\
 &\quad=\int U^{t_{i+1}(m)}h_m\,R_m\,d\mu
   +\mathcal E_m,
 \end{aligned}                                      \tag{5.4}
\]

with

\[
 |\mathcal E_m|\leq
 \delta_m\|f_{i+1}\|_\infty
       \prod_{j\ne i,i+1}\|f_j\|_\infty.           \tag{5.5}
\]

If the relay is a symbol decoder of failure probability \(E_m\) and
\(|f_i|\leq C_i\), (2.8) gives

\[
 \delta_m\leq2C_iE_m.                                \tag{5.6}
\]

The displayed times in (5.4) are now only
\(t_{i+1}(m)\) and the other \(r-2\) role times, hence remain pairwise
separated.  But \(h_m\) is not fixed.

### Theorem 5.1 (accurate boundary relocation is noncompact)

Let \(T\) be mixing, \(f\in L^2_0\) nonzero, and \(d_m\to\infty\).  If

\[
 \|v_m-U^{-d_m}f\|_2\longrightarrow0,                \tag{5.7}
\]

then

\[
 v_m\rightharpoonup0,\qquad
 \|v_m\|_2\longrightarrow\|f\|_2,                  \tag{5.8}
\]

and \((v_m)\) has no norm-precompact subsequence.  If \(g\in L^\infty\)
is fixed, then \(gv_m\rightharpoonup0\); when
\(\|gU^{-d_m}f\|_2\) stays bounded away from zero, \((gv_m)\) is also
nonprecompact.

#### Proof

Mixing makes \(U^{-d_m}f\rightharpoonup0\), while unitarity keeps its norm
equal to \(\|f\|_2\).  Equation (5.7) transfers both conclusions to
\(v_m\).  A norm-precompact weakly-null sequence must converge to zero in
norm along every convergent subsequence, contradicting (5.8).
Multiplication by fixed bounded \(g\) preserves weak convergence.  The same
compactness argument applies when the product norms do not vanish.
\(\square\)

For the least-order readers, lower-order mixing gives

\[
 \|f_{i+1}U^{-d_m}f_i\|_2^2
 \longrightarrow\|f_{i+1}\|_2^2\|f_i\|_2^2>0,       \tag{5.9}
\]

after discarding a zero reader.  Hence the merged \(h_m\)'s in (5.2) are
precisely a noncompact moving family when the relay error tends to zero.

Order-\((r-1)\) mixing is uniform over a norm-precompact family of one
reader, by a finite-net argument.  Theorem 5.1 proves that accurate raw
transport cannot supply such a family.  Formula (5.4) is therefore a
moving-test \((r-1)\)-point identity, not an order reduction.

### 5.1 Fixing every decoder before mixing is insufficient

The following typewriter calculation is exact.

### Proposition 5.2 (countable-library diagonal)

Let \(T\) be mixing, let \(0\ne b\in L^2_0\), and let \(d_k\to\infty\).
Define the entire countable library in advance by

\[
 v_k=U^{-d_k}b.                                       \tag{5.10}
\]

Then for every fixed library index \(j\),

\[
 \langle b,U^nv_j\rangle\longrightarrow0
 \quad(n\to\infty),                                  \tag{5.11}
\]

but on the selected diagonal

\[
 \langle b,U^{d_k}v_k\rangle=\|b\|_2^2.             \tag{5.12}
\]

Thus “all maps were fixed before the row was tested” is not the fixed-test
quantifier in mixing.  A finite library would permit a constant-index
subsequence; a countable nonprecompact library does not.

Theorem 3.2 fixes a countable decoder catalogue, and Theorem 3.4 can fix a
countable decoder tree.  An arbitrary growing gap selects an unbounded
scale or a moving tree branch.  Proposition 5.2 applies to exactly that
quantifier pattern.

---

## 6. Realizable and finite stresses

### 6.1 A single zero-entropy, all-orders-mixing realization

### Proposition 6.1 (summable fitted decoders still typewrite)

There are an invertible probability automorphism \(T\) and a fair sign
\(b\) such that

\[
 h_\mu(T)=0,\qquad T\text{ mixes of every finite order},               \tag{6.1}
\]

and the following holds.  For every prescribed sequence of cutoffs
\(N_k\to\infty\) and summable \(\epsilon_k>0\), there are finite
\(M_k\geq N_k\) and deterministic sign decoders

\[
 D_k\in L^\infty\bigl(\sigma(b\circ T^n:N_k\leq n\leq M_k)\bigr),
 \qquad D_k\in\{-1,1\},
                                                                    \tag{6.2}
\]

with

\[
 \|D_k-b\|_2\leq\epsilon_k.                           \tag{6.3}
\]

One may recursively choose superlacunary gaps \(d_k>M_k\).  In the right
boundary frame,

\[
 v_k=U^{-d_k}D_k                                      \tag{6.4}
\]

is supported strictly inside the gap and satisfies

\[
 \|v_k-U^{-d_k}b\|_2\leq\epsilon_k,\qquad
 v_k\rightharpoonup0,\qquad
 \|v_k\|_2\to\|b\|_2,                               \tag{6.5}
\]

while

\[
 \langle b,U^{d_k}v_k\rangle
 =\langle b,D_k\rangle\longrightarrow\|b\|_2^2.     \tag{6.6}
\]

All \(D_k,v_k\) are fixed as one countable family after the recursive
construction.

#### Construction and proof

We record the three standard Gaussian facts being used, with their exact
hypotheses.

1. **Existence of the spectral measure.**  A concrete source is a
   dissociated Riesz product.  Choose integers
   \(m_{j+1}>3\sum_{h\leq j}m_h\), numbers
   \(0<a_j<1\) with \(a_j\to0\) and
   \(\sum_ja_j^2=\infty\), and take a weak limit of

   \[
   \prod_{j\leq J}(1+a_j\cos(m_jt))\,\frac{dt}{2\pi}. \tag{6.7a}
   \]

   For example, with indices starting at \(j=1\), one may take
   \(m_j=4^j\) and \(a_j=(j+1)^{-1/2}\).

   The classical dissociated Riesz-product criterion says that the limit
   \(\sigma\) is singular when \(\sum a_j^2=\infty\).  Dissociation also
   gives the explicit Fourier table: each coefficient is either zero or a
   product of factors \(a_j/2\) along the unique signed-frequency
   representation.  As \(|n|\to\infty\), the largest used index tends to
   infinity, so \(\widehat\sigma(n)\to0\).  Thus \(\sigma\) is Rajchman;
   a Rajchman probability has no atoms (for example by Wiener's atom
   criterion).  Symmetrizing is already built into (6.7a).  Hence
   \(\sigma\) is symmetric, continuous, singular, and Rajchman.
2. **Gaussian mixing criterion.**  For the real stationary Gaussian process
   with covariance \(E(Z_0Z_n)=\widehat\sigma(n)\), Rajchman decay makes
   every cross-covariance between two finitely supported blocks tend to
   zero.  Along a pairwise-separated \(s\)-tuple, the full Gaussian
   covariance matrix therefore tends to a block-diagonal matrix.  Gaussian
   laws are determined continuously by their covariance matrices, so the
   finite blocks converge jointly to the product of their marginals.
   Cylinder approximation proves mixing of every fixed finite order.  This
   is the usual Gaussian mixing (and Gaussian all-orders-mixing) theorem,
   here with its covariance proof.
3. **Gaussian entropy criterion.**  The standard Gaussian entropy theorem
   states that the Gaussian automorphism associated with a singular
   first-chaos spectral measure has Kolmogorov--Sinai entropy zero (the
   positive-entropy part is the absolutely continuous first-chaos part).
   Applying it to the singular \(\sigma\) above gives \(h_\mu(T)=0\).

These named inputs are often called, respectively, the Riesz-product
singularity criterion, the Gaussian mixing theorem, and the Gaussian
entropy theorem.  They concern the canonical Gaussian probability shift,
which is standard and invertible.

Let \(b=\operatorname{sign}(Z_0)\).  Its binary process factor is still
zero entropy and mixing of all orders because both properties pass to
factors.  It is fair because \(Z_0\) is a centered nondegenerate Gaussian.
Applied to this binary process, Lemma 2.1 says explicitly

\[
 b\in\sigma(b\circ T^n:n\geq N)\quad\text{for every }N.              \tag{6.7b}
\]

Conditional expectations onto the increasing finite block algebras
converge to \(b\) in \(L^2\).  Threshold each conditional expectation at
zero (ties may be fixed arbitrarily).  The resulting \(\{-1,1\}\)-valued
MAP rules are deterministic functions of a finite name block, their error
probabilities tend to zero, and

\[
 \|D_k-b\|_2^2=4\Pr\{D_k\ne b\}.                     \tag{6.7c}
\]

Choose the block far enough to obtain (6.3).  Thus \(D_k\) is a genuine
finite-valued decoder, not the generally real-valued conditional
expectation itself.  Choose \(d_k\) after \(M_k\), as large relative to all
earlier data as desired.  Equations (6.4)--(6.6) follow from unitarity,
mixing, and (6.3). \(\square\)

This is not a counterexample to multiple mixing; it is already mixing of
all orders.  It is a realizable counterexample to each of the proposed
inferences

\[
 \begin{split}
 &\text{summable finite remote decoding}
   \Longrightarrow\text{precompact boundary readers},\\
 &\text{countably many maps fixed in advance}
   \Longrightarrow\text{uniform use of mixing}.
 \end{split}                                           \tag{6.7}
\]

It also permits all decoder supports to fit inside superlacunary gaps; the
failure is not caused by a boundary collision.

### 6.2 Slow approximation through a fixed mixing rank/tower name

The following construction realizes arbitrarily slow approximation of one
fixed event through the increasing future algebras of a pre-existing finite
generator.  It is a warning that martingale convergence supplies no rate.
It does **not** construct a finite name whose own present symbol has slow
prediction from annuli in that same name, and hence is not a counterexample
to (4.13).  Let \(T\) be any nonatomic zero-entropy automorphism with a
**finite generating** partition \(\mathcal P\); a mixing zero-entropy
rank-one host may be used (or obtain a finite generator from Krieger after
choosing such a host).  Put

\[
 \mathcal G_N=\bigvee_{n=1}^NT^{-n}\mathcal P.        \tag{6.8}
\]

These are finite algebras and, writing \(\mathcal B\) for the completed
system sigma-algebra,

\[
 \bigvee_{N\geq1}\mathcal G_N
 =\bigvee_{n\geq1}T^{-n}\mathcal P=\mathcal B.        \tag{6.8a}
\]

The last equality uses both hypotheses: zero entropy makes the present
generator symbol measurable from its strict future, and generation then
recovers the full factor.  No such equality is claimed for a
non-generating name.

Given any rate \(c_N\downarrow0\), one can choose a fixed event \(A\), a
subsequence \(N_j\to\infty\), and \(p_j\downarrow0\) such that

\[
 \inf_{B\in\mathcal G_{N_j}}\mu(A\triangle B)
 \geq p_j/8,\qquad p_j\geq c_{N_j},\qquad N_jp_j\to\infty.              \tag{6.9}
\]

Here is a fully measurable construction.  Choose positive \(p_j\downarrow0\)
with

\[
 \sum_jp_j<1/16,\qquad \sum_{h>j}p_h<p_j/32.          \tag{6.9a}
\]

Recursively take \(N_j>N_{j-1}\) so large that
\(c_{N_j}<p_j\) and \(N_jp_j>j\).  Suppose disjoint
\(A_0,\ldots,A_{j-1}\) have been chosen and put
\(C_{j-1}=\bigcup_{h<j}A_h\).  The algebra

\[
 \mathcal H_j=\mathcal G_{N_j}\vee\sigma(C_{j-1})    \tag{6.9b}
\]

is finite.  Every nonnull atom of its restriction to
\(C_{j-1}^c\) is a nonatomic measurable set.  Split each such atom in the
same exact proportion \(p_j\), and let \(A_j\) be the union of the selected
pieces.  Then \(A_j\subset C_{j-1}^c\) is measurable and

\[
 E(1_{A_j}\mid\mathcal H_j)
   =p_j1_{C_{j-1}^c},\qquad
 \mu(A_j)=p_j\mu(C_{j-1}^c)\leq p_j.                 \tag{6.9c}
\]

Put \(A=\bigcup_{j\geq0}A_j\) and
\(A^{(j)}=C_{j-1}\cup A_j\).  Given \(\mathcal H_j\), membership in
\(A^{(j)}\) is certain on \(C_{j-1}\), while on its complement it is a
Bernoulli choice of parameter \(p_j<1/2\).  Therefore its exact Bayes error
with the finer information \(\mathcal H_j\) is

\[
 \inf_{B\in\mathcal H_j}\mu(A^{(j)}\triangle B)
 =p_j\mu(C_{j-1}^c)
 \geq p_j(1-\textstyle\sum_hp_h)>15p_j/16.           \tag{6.9d}
\]

Less information cannot improve Bayes error, so the same lower bound holds
with \(B\in\mathcal G_{N_j}\).  Finally,

\[
 \mu(A\triangle A^{(j)})
 \leq\sum_{h>j}\mu(A_h)<p_j/32.                      \tag{6.9e}
\]

The infimum distance to a fixed sigma-algebra is 1-Lipschitz under
symmetric difference of the target events.  Equations (6.9d)--(6.9e) give
the first inequality in (6.9), with much room to spare; the other two were
built into the choice of \(N_j\).

Every decoder of \(1_A\) confined to a \(\mathcal P\)-name subblock or
annulus ending at \(N_j\) is \(\mathcal G_{N_j}\)-measurable and obeys the
same lower bound.  Choosing \(c_N\) to dominate a proposed accuracy schedule
forces the successful \(\mathcal P\)-name horizons for this reader to escape
that schedule.  Rank-one tower names give the geometric picture: the next
tower cut or spacer carrying the unresolved split may be placed beyond every
previously protected horizon.

The target \(1_A\) is one fixed bounded reader of the generated factor, not
one coordinate of \(\mathcal P\).  Adjoining it to the name enlarges all
future decoder algebras and may accelerate prediction.  Consequently this
construction cannot be promoted to a same-name one-letter obstruction
without an additional coding argument; no such argument is claimed here.
No rank-one multiple-mixing theorem is being imported.

### 6.3 Deterministic finite recurrences

An exact fixed finite recurrence is the favorable model for relay
composition, but it is incompatible with nontrivial mixing.

### Lemma 6.2 (finite exact reverse recurrence is periodic)

Suppose a stationary finite-alphabet process obeys, for one fixed \(L\),

\[
 X_n=D(X_{n+1},\ldots,X_{n+L})\quad\text{a.s. for every }n.              \tag{6.10}
\]

Then each ergodic component is periodic.  If the process is mixing, it is
constant.

#### Proof

Let \(Y_n=(X_{n+1},\ldots,X_{n+L})\).  Formula (6.10) determines
\(Y_{n-1}\) as a fixed map of \(Y_n\).  This is a deterministic map on a
finite state space.  Every invariant probability for a finite deterministic
map is supported on its cycles.  Ergodicity selects one cycle, and mixing
forces that cycle to have length one. \(\square\)

Periodic recurrences, LFSR words, and finite quasigroup recurrences can have
arity-one or bounded-arity exact relays with zero error.  Lemma 6.2 explains
why that success cannot be transferred to a nontrivial mixing zero-entropy
name.  Such a name can be deterministic only through growing, infinite-state
prediction radii.

### 6.4 Parity and quasigroup pure-top secrets

Let \(G\) be a finite abelian group, fix \(c\in G\), take
\(Z_0,\ldots,Z_{r-2}\) independently uniform, and set

\[
 Z_{r-1}=c-Z_0-\cdots-Z_{r-2}.                        \tag{6.11}
\]

Every \(r-1\) coordinates are exactly independent and uniform, while the
full tuple obeys one deterministic constraint.  Indeed, after any one
coordinate is omitted, completing it from the other coordinates is a
bijection.  Binary parity is the case \(G=\mathbb Z/2\mathbb Z\).

Consequently every statistic of a proper coalition is independent of the
omitted share, although the full coalition reconstructs it exactly.  A
sparse relay may copy an individual share perfectly or distribute its
queries over many scales; this operation does not create a fixed
proper-coalition statistic carrying the top secret.  Softening (6.11) by an
independent quasigroup noise retains a pure top Hoeffding coefficient and
the same zero proper-face conditional expectations.

This finite model is not claimed to be an off-diagonal cluster of a mixing
system.  It tests the part of a relay argument that has discarded graph
origin and retained only zero entropy, determinism, and proper-product
marginals.

### 6.5 Superlacunary rows

There are two different superlacunary tests, and they should not be
conflated.

1. Given a proposed superincreasing denomination catalogue, choose the bad
   gaps to be (4.8).  No bounded-use additive representation exists.
2. Given arbitrary finite predictors, choose successive physical gaps only
   after their endpoints, as in Proposition 6.1.  Every predictor then fits
   with room to spare, yet the normalized readers still typewrite and no
   fixed lower-order test emerges.

The first defeats arithmetic coverage; the second shows that perfect
geometric fitting would still not close the induction.

---

## 7. Why there is no all-\(r\) induction theorem here

Suppose Theorem 3.2 or 3.4 happens to represent and fit every adjacent gap
of the selected bad row, with errors small enough that (5.5) is below
\(\rho/4\).  Formula (5.4) then yields a persistent correlation among
\(r-1\) displayed temporal clusters, but one reader is \(h_m\).  It varies
with the gap representation, the highest used scale, and the decoder-tree
branch.

The lower-order hypothesis is

\[
 \forall\text{ fixed }h,f_j\quad
 \int U^{a_0(m)}h\prod_jU^{a_j(m)}f_j\,d\mu
 \longrightarrow\int h\,d\mu\prod_j\int f_j\,d\mu.  \tag{7.1}
\]

What the relay would need is (7.1) for the moving \(h_m\).  Proposition
5.2 falsifies that inference abstractly, and Proposition 6.1 falsifies it
inside a zero-entropy system mixing of all orders, even with summable finite
decoders fitted inside the gaps.  Theorem 5.1 also rules out the natural
repair by norm compactness whenever the relay accurately reconstructs the
raw escaping role.

Therefore no closing theorem survives from the stated hypotheses, and a
full all-\(r\) signed induction would be invalid.  The first failed
assertion is already one of the following, depending on the proposed choice
order:

\[
 \begin{array}{ll}
 \text{decoder-first:}&
   \text{the returned endpoints form a bounded-use additive basis};\\
 \text{dyadic-first:}&
   \text{the requested accuracy is achieved before the fixed endpoint};\\
 \text{post-fitting:}&
   \text{the selected countable boundary reader may be treated as fixed}.
 \end{array}                                           \tag{7.2}
\]

All three are stronger than zero entropy plus lower-order mixing.  The
third remains false even when the first two are granted on the row.

A possible future route would have to compress only the single top-defect
pairing in (5.4), rather than accurately reconstruct the raw left reader.
Such a defect-selective compact compressor is not produced by remote-past
determinism, the multiscale compiler, or additive arithmetic.

---

## 8. Quantifier and circularity audit

1. **Signed rows.**  The temporal permutation is fixed on a subsequence and
   reader labels move with it.  Common translation gives (1.2); no
   positivity assumption on the original row is made.
2. **Least-order use.**  Only proper fixed-reader correlations use the
   already known orders.  No moving decoder is inserted into that use.
3. **Pinsker use.**  The relative-K identity (1.3) is the sole structural
   import.  It is applied before symbolic approximation.
4. **No finite-generator leak.**  The finite partition \(\alpha\) is built
   only for the finitely many reduced readers.  Its orbit process has zero
   entropy whether or not it generates the original system.
5. **Approximation order.**  The simple readers and their \(L^1\) errors
   are fixed before the bad-row limit; (1.4) is uniform in all tuples.
6. **Remote determinism.**  Lemma 2.2 has fixed \(F,N,\epsilon\) before
   \(M,D\).  No uniform endpoint is inferred.
7. **Composition.**  Formula (3.5) pays for every branch occurrence and
   assumes no independence.  Plain \(\sum e_k\) is used only for the joint
   block chain.
8. **Scale multiplicity.**  Theorem 3.2 is a 0--1 catalogue.  Repeated use
   requires the explicit extra factor (3.13).
9. **Support.**  The physical query set is the Minkowski sum, not merely the
   list of nominal endpoints.  Equations (3.16)--(3.17) test actual gap fit.
10. **Arithmetic.**  The bounded-digit criterion concerns exact positive
    representations.  Signed digits, overshoot, or backward relays would
    require their own support and error ledgers; they are not silently
    substituted.
11. **Fixing functions.**  A countable catalogue can be fixed in advance,
    but the chosen index moves.  Mixing is uniform only on finite or
    norm-precompact libraries.
12. **Gaussian stress.**  It is not a multiple-mixing counterexample.  It
    tests a proposed proof step in a system where the desired conclusion is
    already true.
13. **Parity stress.**  It is a static/invariant finite-law test only; no
    off-diagonal realization is asserted.
14. **No Cesaro replacement.**  Every bad row, decoder error, and matched
    pairing is treated pointwise along an ordinary subsequence.
15. **Slow-filtration stress.**  Section 6.2 bounds prediction of a fixed
    event through a pre-existing generating name.  It does not make that event
    a coordinate of the name or claim a same-name counterexample to (4.13).

---

## 9. Executable sanity checks

The companion script `verify_r652_multiscale_relay.py` checks:

1. exhaustive bounded-digit coverage under (4.3) and the first explicit
   superincreasing hole;
2. Minkowski support, leaf branching, and (3.5) on an exactly enumerated
   stationary binary cyclic Markov law;
3. the coupling total-variation bound (2.7);
4. the repeated-scale coefficient in (3.13) and the prepaid 0--1 subset
   ledger in (3.12);
5. exact proper-product marginals of finite parity/quasigroup laws; and
6. the finite-index typewriter diagonal and the opposing numerical
   horizon/completeness inequalities.

The checks are finite illustrations of the proved identities, not evidence
for an unproved dynamical uniformity statement.
