# R-131 — Translation-constraint entropy, fractional covers, and the scale barrier

## 0. Question and verdict of this branch

Suppose that a separated (r)-row

\[
S_m=\{s_1^{(m)},\ldots ,s_r^{(m)}\}\subset \mathbb Z
\]

has a non-product finite-alphabet law.  Stationarity gives the same law on
every translate (S_m+t).  The proposed mechanism was to add the entropy
deficits of all these translated constraints and force either positive entropy
or a lower-order correlation.

There are three exact conclusions.

1. A single translated family does give a sharp fractional-cover inequality.
   Its entropy saving is linear in the number of translates.
2. For several shapes, the savings do **not** add without a new conditional
   independence input.  The exact Shearer ledger gives only a convexly
   weighted average once the common vertices have total cover weight one.
3. At a least failed order, consecutive translates produce an invariant
   properly-independent row joining whose block total correlations are
   positive, monotone, and unbounded.  After the standard deterministic-tail
   reduction, however, they are necessarily (o(N)).  Ordinary mixing gives
   no scale on which this sublinear redundancy can be converted into a
   bounded circuit.

The last point is not merely a defect of a particular inequality.  A family of
noisy cyclic punctured Reed--Muller tensor codes below has all proper row
marginals independent, a fixed nonzero one-site (r)-way deficit, full
support, and no marginal dependence on any bounded set of time coordinates,
while the total deficit on the whole cycle is (o(N)).  Consequently, any
successful use of translated constraints must retain a property of the
one-generator off-diagonal graphs that is absent from arbitrary stationary
row joinings and finite tensor codes.

All logarithms in this note are base two.

## 1. Exact finite-symbolic form of a least failure

Assume that (r\geq 3) is the least order at which mixing fails.  Thus (T)
is mixing of every order (2,\ldots ,r-1).  After taking a subsequence and one
of the finitely many possible orderings of the times, we may relabel the
observables so that

\[
s_1^{(m)}<\cdots<s_r^{(m)},\qquad
\min_{i<r}(s_{i+1}^{(m)}-s_i^{(m)})\longrightarrow\infty .       \tag{1.1}
\]

This operation permits negative and interlaced original times; it is only a
finite permutation and a common translation.

Let ​\(A_1,\ldots ,A_r\) witness failure and let

\[
\mathcal P=\bigvee_{i=1}^r\{A_i,A_i^c\}                         \tag{1.2}
\]

be their common finite refinement.  Write (a_t(x)=\mathcal P(T^t x)), with
alphabet (K), and let (p_N) be the law of (a_{[0,N)}).

### Lemma 1.1 (stationary properly-independent row limit)

After a further subsequence, the row processes

\[
Y_i^{(m)}(t)=a_{s_i^{(m)}+t},\qquad 1\leq i\leq r, t\in\mathbb Z,       \tag{1.3}
\]

converge on every finite cylinder to an invariant joining

\[
\Lambda\quad\hbox{of (r) copies of the (\mathcal P)-process}.       \tag{1.4}
\]

Every proper row marginal of ​\(\Lambda\) is the corresponding product
measure, while ​\(\Lambda\) is not the full product.

#### Proof

There are countably many finite cylinders, so compactness of their finite
probability simplices and a diagonal subsequence give a consistent limit.
Every finite-stage law is invariant under common translation of all rows;
hence so is the limit.

Fix a proper set (J\subsetneq\{1,\ldots ,r\}) and a cylinder (C_i) in row
(i\in J).  The event (C_i) is a fixed measurable set in (X), obtained by
joining finitely many fixed translates of atoms of (\mathcal P).  Its copy
in (1.3) is (T^{-s_i^{(m)}}C_i), up to the harmless sign convention in the
coding.  Mixing of order ​\(|J|<r\), together with (1.1), gives

\[
\mu\!\left(\bigcap_{i\in J}T^{-s_i^{(m)}}C_i\right)
   \longrightarrow \prod_{i\in J}\mu(C_i).                    \tag{1.5}
\]

Thus every proper row marginal is product.  The original indicator
correlation is a one-time cylinder and remains non-product in the selected
limit.  ​\(\square\)

For (N\geq1), put

\[
H_N=H_\mu(\mathcal P_{[0,N)}),\qquad
H_N^\Lambda=H_\Lambda\!\left(\bigvee_{i=1}^r
               \mathcal P^{(i)}_{[0,N)}\right),                \tag{1.6}
\]

and define the row total correlation

\[
D_N=rH_N-H_N^\Lambda
   =D_{\rm KL}\!\left(\Lambda_{[0,N)},\middle\|,p_N^{\otimes r}\right).
                                                                    \tag{1.7}
\]

The equality with relative entropy follows because every one-row marginal is
(p_N).

### Lemma 1.2 (the complete block ledger)

For the joining in Lemma 1.1:

\[
0<D_1\leq D_N\leq H_N,                                         \tag{1.8}
\]

​\(D_N\) is nondecreasing and

\[
D_N\longrightarrow\infty.                                    \tag{1.9}
\]

Moreover,

\[
\lim_{N\to\infty}\frac{D_N}{N}
   =r,h_\mu(T,\mathcal P)-h_\Lambda(\sigma).                  \tag{1.10}
\]

In particular, if (h_\mu(T,\mathcal P)=0), then

\[
D_N=o(N),                                                       \tag{1.11}
\]

even though ​\(D_N\uparrow\infty\).

#### Proof

Strict positivity of (D_1) is strictness of relative entropy at the
non-product one-time law.  Data processing under deletion of time coordinates
gives monotonicity.  Proper row independence gives

\[
H_N^\Lambda\geq
H_\Lambda(Y_1^{[0,N)},\ldots ,Y_{r-1}^{[0,N)})=(r-1)H_N,
\]

which proves the upper bound in (1.8).

Let ​\(\Pi\) be the product of the (r) row-process laws.  It is mixing, and
hence ergodic, under the diagonal shift because it is a finite product of a
factor of the mixing transformation (T).  If the relative entropies on the
increasing symmetric cylinder sigma-algebras were bounded, the variational
characterization of relative entropy would give
​\(\Lambda\ll\Pi\) with finite full relative entropy.  Invariance of both
measures makes (d\Lambda/d\Pi) shift-invariant.  Ergodicity of ​\(\Pi\)
then makes this derivative constant, so ​\(\Lambda=\Pi\), a contradiction.
Symmetric windows have the same law as intervals of the same length, proving
(1.9).

Divide (1.7) by (N) and use existence of the entropy rates of finite-alphabet
stationary processes to get (1.10).  If the row entropy rate is zero, the
joint row entropy rate is also zero by subadditivity, and (1.11) follows.
​\(\square\)

Thus translations do provide arbitrarily much total correlation.  What they
do not provide is a positive amount per unit time in the zero-entropy case.

## 2. One translated shape: the exact fractional-cover inequality

The next statement does not assume a least failed order.  Let
​\(S=\{s_1,\ldots ,s_r\}\subset\mathbb Z\) be any set of distinct integers,
let (I\subset\mathbb Z) be finite, and put

\[
V=S+I,\qquad
d(v)=|\{(s,t)\in S\times I:s+t=v\}|.                            \tag{2.1}
\]

For the common finite partition ​\(\mathcal P\), set

\[
\delta_S=rH(\mathcal P)-H(\mathcal P_S)\geq0.                  \tag{2.2}
\]

This is the total correlation on one copy of the shape.

### Lemma 2.1 (sharp one-family Shearer ledger)

For every (S,I) as above,

\[
H(\mathcal P_V)
 \leq |V|H(\mathcal P)-\frac{|I|}{r}\,\delta_S.                \tag{2.3}
\]

#### Proof

Give every translated edge (S+t), (t\in I), weight (1/r).  Since a
vertex belongs to at most one translate for each (s_i), (d(v)\leq r).
Add the singleton ​\(\{v\}\) with weight

\[
\beta_v=1-\frac{d(v)}r\geq0.                                  \tag{2.4}
\]

Every vertex now has total cover weight exactly one.  Weighted Shearer's
inequality gives

\[
H(\mathcal P_V)
 \leq \frac1r\sum_{t\in I}H(\mathcal P_{S+t})
      +\sum_{v\in V}\beta_vH(\mathcal P_v).                   \tag{2.5}
\]

Stationarity makes the edge entropies equal to
​\(rH(\mathcal P)-\delta_S\) and the singleton entropies equal to
​\(H(\mathcal P)\).  Finally,

\[
\sum_{v\in V}\beta_v
  =|V|-\frac1r\sum_vd(v)=|V|-|I|,                              \tag{2.6}
\]

which is (2.3).  ​\(\square\)

No arithmetic property of (S) was used.  In particular (2.3) is unchanged
for signed, interlaced, repeated-difference, or Sidon shapes.

For (I=[0,N)), the set (V) contains a translate of ([0,N)) and

\[
|V|\leq N+\operatorname{diam}S.                                \tag{2.7}
\]

Consequently

\[
H_N\leq (N+\operatorname{diam}S)H(\mathcal P)-\frac N r\delta_S.
                                                                    \tag{2.8}
\]

Taking (N\to\infty) **with (S) fixed** yields the exact per-unit-time
consequence

\[
\boxed{\quad
\delta_S\leq r\bigl(H(\mathcal P)-h_\mu(T,\mathcal P)\bigr).
\quad}                                                         \tag{2.9}
\]

If (S=S_m) is a bad separated sequence and
​\(\delta_{S_m}\to\delta>0\), the same bound passes to the limit.  It does
not contradict zero entropy; there the right side is (rH(\mathcal P)).

## 3. Many shapes: why the deficits become a convex average

Let (S_a\subset\mathbb Z) have cardinality (r_a), let (I_a) be finite,
and let ​\(\delta_a=r_aH(\mathcal P)-H(\mathcal P_{S_a})\).  Choose
​\(\alpha_a\geq0\) with

\[
\sum_a\alpha_a\leq1.                                         \tag{3.1}
\]

Put (V=\bigcup_a(S_a+I_a)).

### Lemma 3.1 (multi-shape fractional ledger)

\[
H(\mathcal P_V)
 \leq |V|H(\mathcal P)
      -\sum_a\frac{\alpha_a|I_a|}{r_a}\,\delta_a.              \tag{3.2}
\]

#### Proof

Give every edge (S_a+t) weight ​\(\alpha_a/r_a\).  At a vertex, the
coverage contributed by family (a) is at most ​\(\alpha_a\), hence total
coverage is at most one by (3.1).  Complete it to one with a singleton.  The
same calculation as (2.5)--(2.6) gives (3.2).  ​\(\square\)

If all (r_a=r), all (I_a=[0,N)), and the union of the finitely many shapes
has fixed diameter, then division by (N) gives

\[
h_\mu(T,\mathcal P)
 \leq H(\mathcal P)-\frac1r\sum_a\alpha_a\delta_a.             \tag{3.3}
\]

The coefficients in (3.3) form a sub-probability vector.  Optimizing them
selects the largest deficit; it does not add all deficits.  Giving every
family full weight (1/r) makes the vertices (q)-fold covered when there are
(q) families.  Shearer's resulting baseline is then (qNH(\mathcal P)), so
the apparent sum of the deficits is paid for by the same (q)-fold baseline.

If different translated families are placed on disjoint vertex sets, their
deficits really do add, but ​\(|V|\) adds in the same proportion.  The
per-vertex statement is again only a density-weighted average.

### Conditional version and its missing hypothesis

For one fixed conditioning sigma-algebra ​\(\mathcal C\), conditional entropy
is submodular.  Hence Lemmas 2.1 and 3.1 remain true with every entropy
replaced by (H(\,cdot\mid\mathcal C)).  If ​\(\mathcal C\) is invariant,
stationarity also remains available.  However, for a shape (S),

\[
\delta_S-\delta_S(\mathcal C)
 =\sum_{i=1}^r I(\mathcal C;X_{s_i})
   -I(\mathcal C;X_S),                                        \tag{3.4}
\]

and the right side has no fixed sign.  Thus an unconditional deficit for a
new shape need not survive after conditioning on the constraints already
used.  Any sequential summation argument needs a new lower bound on these
conditional deficits; Shearer submodularity itself supplies none.

## 4. Exact redundancy identities

The obstruction can be displayed without an inequality.  Let
​\((Y_1(t),\ldots ,Y_r(t))\), (0\leq t<N), be arbitrary finite-valued row
variables.  Define temporal redundancies

\[
R_i(N)=NH(Y_i(0))-H(Y_i^{[0,N)}),                               \tag{4.1}
\]

and

\[
R_{\rm all}(N)=NH(Y_1(0),\ldots ,Y_r(0))
                -H(Y_1^{[0,N)},\ldots ,Y_r^{[0,N)}).            \tag{4.2}
\]

Let

\[
\delta=\sum_iH(Y_i(0))-H(Y_1(0),\ldots ,Y_r(0)),               \tag{4.3}
\]

and let (D_N) be the total correlation between the (r) length-(N) rows.

### Lemma 4.1 (time-versus-role identity)

\[
\boxed{\qquad
N\delta=D_N+\sum_{i=1}^rR_i(N)-R_{\rm all}(N).
\qquad}                                                       \tag{4.4}
\]

#### Proof

Insert (NH(Y_i(0))=H(Y_i^{[0,N)})+R_i(N)) and the analogous identity for the
full time process into (4.3).  ​\(\square\)

Thus the (N) one-time deficits may be absorbed by temporal redundancy in
the marginal rows.  In a zero-entropy finite factor,

\[
R_i(N)=NH(Y_i(0))-o(N),                                        \tag{4.5}
\]

so the available reservoir is linear.

A related exact identity quantifies a purported common secret.  For finite
variables (A,B_1,\ldots ,B_M), write ​\(\operatorname{TC}\) for total
correlation.

### Lemma 4.2 (petal-capacity identity)

\[
\operatorname{TC}(B_1,\ldots ,B_M)
-\operatorname{TC}(B_1,\ldots ,B_M\mid A)
 =\sum_{j=1}^M I(A;B_j)-I(A;B_1,\ldots ,B_M).                  \tag{4.6}
\]

In particular, if (I(A;B_j)\geq\tau) for every (j), then

\[
\operatorname{TC}(B_1,\ldots ,B_M)\geq M\tau-H(A).             \tag{4.7}
\]

#### Proof

Expand both conditional and unconditional total correlations into entropies.
For (4.7), use nonnegativity of conditional total correlation and
​\(I(A;B_1,\ldots ,B_M)\leq H(A)\).  ​\(\square\)

Repeated constraints therefore cannot disappear: if they all carry the same
secret, their petals become highly redundant.  But (4.5) shows why that
redundancy is not a contradiction in a zero-entropy factor.

## 5. Deterministic-tail/Pinsker localization

The entropy ledger has one useful structural consequence: every least-order
failure can be localized in a zero-entropy factor.  The following direct
form is included to record all quantifiers.

Let (U f=f\circ T), let ​\(\mathcal P\) be finite, and set

\[
\mathcal F_k=\sigma(U^j\mathcal P:j\leq k),\qquad
\mathcal D_{\mathcal P}=\bigcap_{k\in\mathbb Z}\mathcal F_k.  \tag{5.1}
\]

The sigma-algebra ​\(\mathcal D_{\mathcal P}\) is invariant.  The standard
deterministic-tail lemma says that it is contained in the Pinsker
sigma-algebra; equivalently, the factor it defines has Kolmogorov--Sinai
entropy zero.  Its hypotheses here are exactly: an invertible
probability-preserving transformation and a finite-entropy partition
​\(\mathcal P\).

### Lemma 5.1 (all separated single-site correlations live in the tail)

Let (f_1,\ldots ,f_r\) be bounded and ​\(\sigma(\mathcal P)\)-measurable, and
put

\[
g_i=\mathbb E(f_i\mid\mathcal D_{\mathcal P}).                  \tag{5.2}
\]

For every sequence

\[
n_1^{(m)}<\cdots<n_r^{(m)},\qquad
\min_i(n_{i+1}^{(m)}-n_i^{(m)})\to\infty,                      \tag{5.3}
\]

one has

\[
\mathbb E\prod_{i=1}^rU^{n_i^{(m)}}f_i
-\mathbb E\prod_{i=1}^rU^{n_i^{(m)}}g_i\longrightarrow0.       \tag{5.4}
\]

No mixing assumption is used in this lemma.

#### Proof

Put (h_i=f_i-g_i) and telescope the difference in (5.4) as

\[
\sum_{j=1}^r
 \mathbb E\left[
  \left(\prod_{i<j}U^{n_i^{(m)}}f_i\right)
  U^{n_j^{(m)}}h_j
  \left(\prod_{i>j}U^{n_i^{(m)}}g_i\right)
 \right].                                                     \tag{5.5}
\]

For (j>1), every factor other than the displayed (h_j) is measurable with
respect to ​\(\mathcal F_{n_{j-1}^{(m)}}\): the earlier (f_i)'s lie there,
and every later (g_i) lies in the invariant tail, which is contained in
every ​\(\mathcal F_k\).  Moreover,

\[
\mathbb E\!\left(U^{n_j^{(m)}}h_j\mid
                 \mathcal F_{n_{j-1}^{(m)}}\right)
=U^{n_j^{(m)}}
 \mathbb E\!\left(h_j\mid
   \mathcal F_{n_{j-1}^{(m)}-n_j^{(m)}}\right).                \tag{5.6}
\]

Reverse martingale convergence and (5.2) make the (L^1)-norm of (5.6) tend
to zero.  For (j=1), the coefficient in (5.5) is tail-measurable; condition
instead on ​\(\mathcal F_{n_1^{(m)}-d_m}\), where
​\(d_m=\min_i(n_{i+1}^{(m)}-n_i^{(m)})\).  The same argument applies.
​\(\square\)

### Corollary 5.2 (exact zero-entropy reduction)

If a mixing transformation has a least failed order (r), then a mixing
zero-entropy factor fails at the same order and along the same separated time
sequence.

Indeed, apply Lemma 5.1 to the common partition (1.2).  The means of (f_i)
and (g_i) agree, so a nonzero correlation defect remains among the (g_i).
Approximate the finitely many bounded tail-measurable (g_i)'s in (L^1) by
simple functions from one finite partition inside
​\(\mathcal D_{\mathcal P}\).  The product error is bounded uniformly in all
times by the sum of the (L^1) errors.  This gives a finite zero-entropy
factor partition with the same nonzero defect.  A factor of a mixing
transformation is mixing.

This corollary proves multiple mixing for a trivial deterministic tail (the
usual (K)-case), but it leaves arbitrary mixing zero-entropy factors.

## 6. Stress model I: exact common-secret saturation in one stationary joining

Fix (r\geq3), and choose a prime (p>r).  On
​\(X=\mathbb F_p\) with uniform measure let (T x=x+1).  Choose

\[
c_1=\cdots=c_{r-1}=1,\qquad c_r=-(r-1),                        \tag{6.1}
\]

so all (c_i\neq0) and ​\(\sum_i c_i=0\).  Let (x_1,\ldots ,x_{r-1}) be
independent uniform points and define (x_r) by

\[
\sum_{i=1}^r c_ix_i=0.                                        \tag{6.2}
\]

This is an invariant self-joining for the diagonal action of (T), because
adding one to every coordinate preserves (6.2).  Every proper coordinate
marginal is product: any (r-1) coordinates freely and uniquely determine the
last one.  At every time the total correlation is ​\(\log_2p\).

For every nonempty time set (I), however, a whole row track
​\((x_i+t)_{t\in I}\) contains only the one symbol (x_i).  Hence

\[
H(\text{one row on }I)=\log_2p,qquad
H(\text{all rows on }I)=(r-1)\log_2p,                          \tag{6.3}
\]

and the row total correlation is exactly ​\(\log_2p\), independent of
​\(|I|\).  All translated one-time deficits are the same constraint and
saturate completely.

This transformation is periodic and not mixing.  The example is not a
counterexample to the conjecture; it proves that stationarity, identical row
marginals, and all proper row marginals being product do not by themselves
make translated deficits additive.

## 7. Stress model II: noisy cyclic Reed--Muller tensor codes

The preceding example has an obvious one-step recurrence.  The next family
removes every bounded marginal circuit while retaining sublinear global
deficit.

Fix the number (r\geq3) of roles.  For integers (m\) and
​\(0\leq\rho<m\), let

\[
N=2^m-1                                                        \tag{7.1}
\]

and let (C_{m,\rho}\subset\mathbb F_2^N) be the punctured binary
Reed--Muller code: evaluate every multilinear polynomial of degree at most
​\(\rho\) on ​\(\mathbb F_2^m\setminus\{0\}\).  Order the nonzero points as

\[
1,\alpha,\alpha^2,\ldots ,\alpha^{N-1}\quad
\text{in }\mathbb F_{2^m}^{\,*}.                              \tag{7.2}
\]

Multiplication by ​\(\alpha\) is an invertible linear map of
​\(\mathbb F_2^m\), so composition preserves polynomial degree.  Therefore
​\(C_{m,\rho}\) is invariant under the cyclic time shift.

Its dimension is

\[
k_{m,\rho}=\sum_{j=0}^{\rho}{m\choose j}.                      \tag{7.3}
\]

The dual distance satisfies

\[
d^\perp(C_{m,\rho})\geq2^{\rho+1}.                             \tag{7.4}
\]

For completeness, unpunctured
​\(RM(\rho,m)^\perp=RM(m-\rho-1,m)\), whose minimum distance is
​\(2^{\rho+1}\).  The dual of a punctured code is the corresponding
shortened dual, so shortening cannot decrease this distance.  Puncturing is
injective for ​\(\rho<m\), because a function supported only at the deleted
zero point has algebraic degree (m).  This also proves (7.3).

Sample (Z_1,\ldots ,Z_{r-1}) independently and uniformly from
​\(C_{m,\rho}\), and put

\[
Z_r=Z_1+\cdots+Z_{r-1}.                                       \tag{7.5}
\]

Every proper collection of the (r) codeword rows is independent and
uniform: any (r-1) selected rows are an invertible linear reparametrization
of (Z_1,\ldots ,Z_{r-1}).

Now pass every bit of every row independently through a binary symmetric
channel with crossover ​\(0<\varepsilon<1/2\), obtaining rows (Y_i).  This
gives a full-support, cyclically stationary finite-volume law, and all proper
row collections remain independent with identical marginals.

At one time, the latent (r) bits are uniform subject to even parity.  The
output parity has Fourier bias

\[
\theta=(1-2\varepsilon)^r.                                    \tag{7.6}
\]

All proper output marginals are uniform, and the one-time total correlation is

\[
\delta_{r,\varepsilon}
 =1-h_2\!\left(\frac{1+\theta}{2}\right)>0.                    \tag{7.7}
\]

On the other hand, relative entropy decreases under the product of the (r)
rowwise noise channels.  The latent whole-cycle row total correlation is

\[
rk_{m,\rho}-(r-1)k_{m,\rho}=k_{m,\rho},                        \tag{7.8}
\]

so

\[
\operatorname{TC}(Y_1^{\mathbb Z/N},\ldots ,Y_r^{\mathbb Z/N})
\leq k_{m,\rho}.                                               \tag{7.9}
\]

There is also no hidden bounded marginal circuit.  If
​\(J\subset\mathbb Z/N\) has ​\(|J|<d^\perp\), projection of
​\(C_{m,\rho}\) onto (J) is all of ​\(\mathbb F_2^J\); otherwise a
nonzero functional annihilating the projection would give a dual codeword
supported on (J).  Thus every row is exactly iid uniform on (J), and the
full (r\)-row restriction to (J) is the product over (t\in J) of the
one-time noisy parity law.  In particular,

\[
\operatorname{TC}(Y_1^J,\ldots ,Y_r^J)
   =|J|\delta_{r,\varepsilon}qquad(|J|<d^\perp).               \tag{7.10}
\]

Choose, for example, ​\(\rho=\lfloor\sqrt m\rfloor\).  Then

\[
k_{m,\rho}\leq (em/\rho)^\rho=2^{o(m)}=o(N),qquad
d^\perp\geq2^{\rho+1}\longrightarrow\infty.                  \tag{7.11}
\]

Equations (7.7), (7.9), and (7.11) say that (N) fixed one-site deficits are
absorbed into (o(N)) global total correlation, even though every bounded set
of time coordinates is exactly iid inside each marginal row and sees the
deficits add exactly as in (7.10).  The crossover noise gives full support, so
the law is also a finite-volume Gibbs law for the Hamiltonian
​\(-\log P\); no bounded-range assertion is intended.

This is a finite tensor-code stress test, not an off-diagonal limit of one
mixing automorphism.  Its force is precise: no entropy inequality using only
finite stationarity, proper row independence, full support, and bounded local
tests can yield a uniform bounded circuit.  It must use the one-generator
graph origin.

## 8. Mixing zero entropy has enough redundancy capacity

Strong mixing itself does not diminish the reservoir in (4.5).  As a concrete
standard class, a finite-measure rank-one staircase transformation is built
by cutting a tower of height (h_j) into (r_j) columns and placing
​\(0,1,\ldots ,r_j-1\) spacers above them.  The restricted-growth staircase
theorem has the exact hypotheses

\[
r_j\to\infty,qquad \frac{r_j^2}{h_j}\to0,                     \tag{8.1}
\]

and concludes that the resulting invertible probability-preserving
transformation is mixing.  Rank one gives Kolmogorov--Sinai entropy zero.
Choosing the cuts recursively sufficiently slowly gives parameters satisfying
(8.1).

For every nontrivial finite partition ​\(\mathcal Q\) in such a system,

\[
H(\mathcal Q_{[0,N)})=o(N),\qquad
NH(\mathcal Q)-H(\mathcal Q_{[0,N)})=NH(\mathcal Q)-o(N).       \tag{8.2}
\]

This example is used only to test entropy capacity.  It is not claimed to
carry a failed multiple correlation.  It shows that even genuine strong
mixing is compatible with the maximal linear temporal redundancy that can
absorb the translated-shape saving in (2.3) and (4.4).

## 9. The origin tag and the first exact unresolved compatibility

For the actual off-diagonal construction, the finite-stage row law is much
narrower than an arbitrary joining.  On the complete ​\(\mathcal P\)-path,

\[
\Lambda_m
 =\bigl(y\mapsto
   (\sigma^{s_1^{(m)}}y,\ldots ,\sigma^{s_r^{(m)}}y)\bigr)_*p. \tag{9.1}
\]

Thus all rows are powers of one shift applied to one path.  The finite-volume
code models in Section 7 do not have this tag.

There are, however, two incompatible scale regimes.

* For every **fixed** row-window length (N), lower-order mixing and
  ​\(m\to\infty\) give the properly-independent limit in Lemma 1.1.
* To see the complete graph relation in (9.1) inside finite windows, one needs
  windows comparable to the span
  ​\(s_r^{(m)}-s_1^{(m)}\), which tends to infinity.  Ordinary mixing supplies
  no estimate for those moving block events.

Equivalently, the available quantifiers are

\[
\forall N\ \exists M(N)\ \forall m\geq M(N):
       \Lambda_m|_{[-N,N]}\approx\Lambda|_{[-N,N]},            \tag{9.2}
\]

whereas any bounded-circuit extraction from the graph relation can demand a
scale (K(m)) with no bound relative to (M(N)) or to the gaps of (S_m).
Neither finite-block entropy continuity nor ordinary twofold mixing permits
an exchange of these scales.

The strongest surviving translation consequence is therefore

\[
0<D_1\leq D_N\uparrow\infty,qquad D_N=o(N)                    \tag{9.3}
\]

inside a mixing zero-entropy factor.  To descend from order (r) to a lower
order, one would need an additional theorem peculiar to (9.1), for example
one of the following fully quantitative forms:

1. a bounded number (L=L(r,\delta)) of translated constraints whose
   redundancy forces a non-product proper row marginal; or
2. a conditional deficit ​\(\kappa(r,\delta)>0\) that survives after the
   previously used translates have been exposed; or
3. a graph-origin decoder/circuit on a scale controlled solely by a fixed
   finite approximation error, not by (m) or by the moving span.

Sections 3, 6, and 7 disprove all three statements if “graph-origin” is
deleted.  Proving any of them from (9.1) for arbitrary mixing zero-entropy
systems would already supply the missing minimal-order descent and is
theorem-strength relative to the original conjecture.  The entropy identities
above do not prove such a statement.

## 10. Quantifier and adversarial audit

* **Signed times:** sorting and a common shift were used only after passing to
  one of finitely many ordering subsequences.  Adjacent gaps then tend to
  infinity.  No time is assumed positive.
* **Arbitrary configurations:** the incidence proof of Lemmas 2.1 and 3.1
  uses neither arithmetic progressions nor Sidon uniqueness.  All collisions
  are counted by (d(v)).
* **Role partitions:** all witness sets were put in the common refinement
  (1.2).  Data processing transfers non-productness to this partition.
* **No Cesaro replacement:** every limit in Lemmas 1.1 and 5.1 is ordinary
  convergence along the selected failed sequence.  Time averages are not
  invoked.
* **No entropy-rate continuity:** only fixed-block entropy is passed through
  weak convergence.  Formula (1.10) is evaluated after the limiting joining
  is constructed.
* **No false addition:** several shape deficits are combined only with the
  explicit fractional coefficients in (3.2).  Conditional deficits are not
  silently identified with unconditional ones.
* **No abstract-joining conclusion:** proper independence starts the
  analysis.  The affine and code joinings are stress tests, not purported
  off-diagonal limits of a mixing automorphism.
* **Zero-entropy example:** the staircase system is used only to verify that
  mixing permits (8.2), not as a candidate failure of multiple mixing.
* **Scale order:** (N\to\infty) with one fixed shape in (2.9) is not exchanged
  with (m\to\infty) in Lemma 1.1.  This nonexchange is exactly the remaining
  compatibility problem.

## 11. Registry summary

**Mechanism.** Translate one bad separated row at every base time, add the
resulting finite-partition information deficits by fractional entropy covers,
localize the surviving dependence to the deterministic/Pinsker tail, and try
to extract a bounded redundancy circuit specific to one-dimensional
translates.

**Strongest proved lemmas.** The exact one- and many-shape ledgers
(2.3)/(3.2); the time-versus-role identity (4.4); deterministic-tail
localization (5.4); and, for a least failed order, an off-diagonal row joining
with ​\(D_N\uparrow\infty\) but ​\(D_N=o(N)\) after zero-entropy reduction.

**First unresolved step.** Derive from the one-generator graph origin (9.1),
without a mixing rate, a bounded conditional deficit, circuit, or proper-row
correlation.  The finite-scale convergence (9.2) gives no control at the
graph-overlap scale.

**Strength of the gap.** The needed origin-sensitive descent would settle the
least failed order and hence is theorem-strength relative to the conjecture.
The present entropy route does not establish it.

**Stress tests.** Exact affine common-secret saturation on a finite rotation;
full-support noisy cyclic punctured Reed--Muller tensor codes with growing
dual distance and sublinear global deficit; and genuine mixing zero-entropy
staircases showing maximal temporal redundancy capacity.

**Unanswered adversarial objection.** Why must the sublinear, unbounded
dependency in (9.3) ever produce a bounded relation before the moving graph
scale outruns the fixed-cylinder mixing threshold?  No rate-free answer was
obtained.
