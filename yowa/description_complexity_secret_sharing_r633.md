# R-633 — Description complexity, sparse secret sharing, and the density wall

**Status.**  Independent reserved investigation.  The finite-block
information, coding, list, VC, and physical-packing audit is complete.  The
finite checker is `verify_r633_description_complexity.py`.  This report is
**not registered** pending root audit and authorization.

## 0. Verdict

Start only with the least-order binary filtration secret supplied by R-627
and R-630.  Thus one fixed binary variable \(R\), one fixed bounded full-role
test \(p\), and one ordinary bad-row subsequence satisfy

\[
 c_m:=\left|E[(R-u)p(B_m)]\right|\longrightarrow |\eta|>0,
 \qquad u=P(R=1)\in(0,1),                              \tag{0.1}
\]

where \(B_m\) is the tuple of \(s=r-1\) remote roles, while every proper
coalition is asymptotically invisible to \(R\).  Put

\[
 M=\|p\|_\infty,
 \qquad
 \delta_m={2c_m^2\over (\ln2)M^2},
 \qquad
 \delta_0={\eta^2\over2(\ln2)M^2}.                    \tag{0.2}
\]

The first unconditional conclusion is already quantitative:

\[
 I_2(R;B_m)\geq\delta_m,
 \qquad
 \liminf_m I_2(R;B_m)\geq\delta_0>0.                  \tag{0.3}
\]

Here and below information is measured in bits.  Equation (0.3) is a soft
posterior or Brier-score gain; it is not a hard decoder.

There is nevertheless an exact finite direct-product statement.  Fix one
large row \(m\).  Given any summable information budget

\[
 \gamma_j>0,
 \qquad \Gamma:=\sum_{j\geq2}\gamma_j<\infty,          \tag{0.4}
\]

twofold mixing lets one choose literal translations \(a_1<a_2<\cdots\),
recursively and with arbitrarily prescribed lower gaps, so that for every
prefix of length \(k\),

\[
 \operatorname {TC}(V_{a_1},\ldots,V_{a_k})
 =D_2\!\left(P_{V_{a_1},\ldots,V_{a_k}}\middle\|P_V^{\otimes k}\right)
 \leq\Gamma,                                           \tag{0.5}
\]

where \(V_a=(R_a,B_{m,a})\).  If \(S_j=R_{a_j}\), \(Y_{j,i}\) is role \(i\)
at the translated shape, and \(Y_I^k=(Y_{j,i}:j\leq k,i\in I)\), then

\[
 \begin{aligned}
 I_2(S^k;Y_{[s]}^k)&\geq k\delta_m-\Gamma,\\
 I_2(S^k;Y_I^k)&\leq k\varepsilon_m+\Gamma
       &&(I\subsetneq[s]),\\
 H(Y_i^k)&\geq k(\delta_m-\varepsilon_m)-\Gamma
       &&(i\in[s]),                                   \tag{0.6}
 \end{aligned}
\]

where \(\varepsilon_m\to0\) is the largest proper-coalition mutual
information at row \(m\).  Thus every role has positive Shannon code length
per **selected share site**.  Bounded total correlation also yields
exponentially smaller posterior lists than the full secret space and, along
the infinite selected sequence, positive Brudno/Kolmogorov complexity per
selected share.

The obstruction is physical density.  Let

\[
 L_k=a_k-a_1+1,
 \qquad H_R(L)=H(R_0,\ldots,R_{L-1}).                   \tag{0.7}
\]

The \(R\)-process has entropy rate zero.  Since (0.5) also gives

\[
 H(S^k)\geq k h_2(u)-\Gamma,
\]

one has the exact packing bound

\[
 {k\over L_k}
 \leq {H_R(L_k)+\Gamma\over h_2(u)L_k}
 \longrightarrow0.                                    \tag{0.8}
\]

The same conclusion follows separately from every physical role name:

\[
 {k\over L_k}
 \leq {H_Z(L_k)+\Gamma
       \over(\delta_m-\varepsilon_m)L_k}
 \longrightarrow0.                                    \tag{0.9}
\]

Consequently all the linear information and description complexity in
(0.6) lives on a necessarily zero-density sequence.  It is linear per
selected site and zero per ambient convex-hull site.  If translated
diameter-\(D_m\) intervals are additionally required to be disjoint, there
is the separate explicit geometric loss

\[
 {k\over L_k+D_m}\leq {1\over D_m+1}.                  \tag{0.10}
\]

Point-set disjointness of sparse shapes alone does not imply (0.10);
interval disjointness does.  Without disjointness the \(1/D_m\) estimate
can disappear, but the entropy-density wall (0.8)--(0.9) remains.

The classification is therefore sharp:

\[
 \boxed{
 \begin{array}{c}
 \text{least-order full response and proper-coalition invisibility}\\
 \Downarrow\\
 \text{linear soft information, list saving, and description complexity}\\
 \text{on suitably selected literal translations}\\
 \Downarrow\\
 \text{the selected translations have zero physical density.}
 \end{array}}                                          \tag{0.11}
\]

Shannon coding, Brudno complexity, VC dimension, list decoding, standard
secret-sharing lower bounds, and direct-product inequalities all reach the
same wall.  None supplies a local-to-global positive ambient information
rate from the stated hypotheses.  Superlacunary shapes and finite decoder
windows only make the loss larger.  A positive-density conclusion would
require a new quantitative mixing, bounded-span, uniform-decoder, or
smooth-min-entropy hypothesis.

---

## 1. Exact imported input and conventions

### 1.1 One fixed finite name

Let \(Z=(Z_j)_{j\in\mathbb Z}\) be the fixed finite-alphabet name in the
mixing zero-entropy localized factor used by R-627/R-630.  No generator
property is needed below.  Its block entropy is

\[
 H_Z(n):=H(Z_0,\ldots,Z_{n-1}),
 \qquad {H_Z(n)\over n}\longrightarrow0.               \tag{1.1}
\]

After the ordinary order-type and finite-simplex subsequences already made
in R-630, write

\[
 0<t_1(m)<\cdots<t_s(m),
 \qquad s=r-1,
 \qquad D_m=t_s(m),                                    \tag{1.2}
\]

and

\[
 B_{m,i}=\phi_i(Z_{t_i(m)}),
 \qquad
 B_m=(B_{m,1},\ldots,B_{m,s}).                          \tag{1.3}
\]

Every \(\phi_i\) and every alphabet is fixed before \(m\) varies.  This
fixed finite typing is important in Sections 1.3 and 7.4.

R-630 supplies a fixed binary future-tail variable

\[
 R\in\bigcap_{N\geq1}\sigma(Z_j:j\geq N),
 \qquad u=ER\in(0,1),                                  \tag{1.4}
\]

and a fixed bounded function \(p\) of all \(s\) roles such that, on one
ordinary subsequence,

\[
 E[(R-u)p(B_m)]\longrightarrow\eta\ne0.                \tag{1.5}
\]

For every proper \(I\subsetneq[s]\) and every fixed bounded function \(H\)
of the roles in \(I\),

\[
 E[(R-u)H(B_{m,I})]\longrightarrow0.                   \tag{1.6}
\]

Only (1.1)--(1.6), stationarity, and twofold mixing are used.  In
particular, no mixing rate, comparable-gap condition, shape-density
condition, finite tail-decoder window, hard constraint, or computability
hypothesis is imported.

### 1.2 Information conventions

All logarithms in entropy, mutual information, total correlation, and
relative entropy are base two.  The binary entropy is \(h_2\).  Total
variation is

\[
 \|P-Q\|_{\rm TV}={1\over2}\sum_x|P(x)-Q(x)|.           \tag{1.7}
\]

For a finite tuple \(X^k=(X_1,\ldots,X_k)\), define

\[
 \operatorname {TC}(X^k)
 :=\sum_{j=1}^k H(X_j)-H(X^k)
 =D_2\!\left(P_{X^k}\middle\|\bigotimes_jP_{X_j}\right).
                                                               \tag{1.8}
\]

If the marginals are not identical, the right side of (1.8) still defines
the same quantity.  Coordinatewise deterministic maps contract total
correlation by data processing.

### 1.3 Proper response is finite-alphabet privacy

For \(I\subsetneq[s]\) and an atom \(b\) of \(B_{m,I}\), put

\[
 d_{m,I}(b)
 :=E[(R-u){\bf1}_{\{B_{m,I}=b\}}].                     \tag{1.9}
\]

The signed difference between the joint law of \((R,B_{m,I})\) and the
product of its marginals equals \(d_{m,I}(b)\) on \((1,b)\) and
\(-d_{m,I}(b)\) on \((0,b)\).  Hence exactly

\[
 \theta_{m,I}
 :=\left\|P_{R,B_{m,I}}-P_R\otimes P_{B_{m,I}}\right\|_{\rm TV}
 =\sum_b|d_{m,I}(b)|\longrightarrow0.                  \tag{1.10}
\]

The convergence follows from (1.6), one fixed atom indicator at a time;
there are only finitely many atoms.  If \(Q_I\) is the fixed size of the
coalition alphabet and \(N_I=2Q_I\), the Fannes--Audenaert inequality gives,
for all sufficiently large \(m\),

\[
 I_2(R;B_{m,I})
 \leq h_2(\theta_{m,I})
       +\theta_{m,I}\log_2(N_I-1).                     \tag{1.11}
\]

Indeed, mutual information is the entropy of the product law minus the
entropy of the joint law, and those two laws have total variation
\(\theta_{m,I}\).  There are finitely many coalitions, so

\[
 \varepsilon_m
 :=\max_{I\subsetneq[s]}I_2(R;B_{m,I})\longrightarrow0. \tag{1.12}
\]

This is average information privacy.  It is not pointwise posterior
privacy and it is not a min-entropy assertion.

---

## 2. One translated shape: the quantitative soft secret

### Proposition 2.1 (posterior variance and information)

Let

\[
 c_m=|E[(R-u)p(B_m)]|,
 \qquad M=\|p\|_\infty,
 \qquad q_m=E[R-u\mid B_m].                            \tag{2.1}
\]

Then

\[
 E q_m^2
 \geq{c_m^2\over E[p(B_m)^2]}
 \geq{c_m^2\over M^2}.                                \tag{2.2}
\]

Consequently

\[
 \begin{aligned}
 &E(R-u)^2-E\bigl(R-E[R\mid B_m]\bigr)^2
      =E q_m^2\geq{c_m^2\over M^2},\\[2mm]
 &I_2(R;B_m)\geq{2c_m^2\over(\ln2)M^2}.               \tag{2.3}
 \end{aligned}
\]

In particular, after fixing a sufficiently large threshold \(m_0\),

\[
 m\geq m_0
 \quad\Longrightarrow\quad
 c_m\geq{|\eta|\over2},
 \qquad I_2(R;B_m)\geq
 \delta_0:={\eta^2\over2(\ln2)M^2}>0.                 \tag{2.4}
\]

#### Proof

Since \(q_m\) is the orthogonal projection of \(R-u\) onto the full role
algebra,

\[
 E[q_m p(B_m)]=E[(R-u)p(B_m)].                          \tag{2.5}
\]

Cauchy--Schwarz proves (2.2).  The first identity in (2.3) is the
orthogonal Brier-risk decomposition.  Conditional on \(B_m\), the law of
\(R\) is \({\rm Bernoulli}(u+q_m)\).  Binary Pinsker in bits gives

\[
 D_2({\rm Bernoulli}(u+q_m)\|{\rm Bernoulli}(u))
 \geq {2\over\ln2}q_m^2.                               \tag{2.6}
\]

Averaging (2.6) and applying (2.2) proves the mutual-information bound.
\(\square\)

The ratio \(c_m^2/M^2\) is invariant under rescaling \(p\).  No lower bound
on (u(1-u)) is being hidden.

### 2.2 Decoder softness

The canonical decoder supplied by Proposition 2.1 is the posterior

\[
 \widehat r_m(B_m)=P(R=1\mid B_m)=u+q_m.                \tag{2.7}
\]

It improves squared prediction risk by at least \(c_m^2/M^2\).  This does
not say that \(R\) is a deterministic function of \(B_m\), that the Bayes
bit error tends to zero, or that a finite algorithm can evaluate the
posterior.  A positive fixed mutual information can coexist with a large
hard-decision error.  The list result in Section 4 is therefore phrased in
terms of an exponential list-rate saving rather than unique decoding.

### 2.3 One-copy share-size inequality

Let \(Y_i=B_{m,i}\), \(Y_{[s]}=B_m\), and \(Y_{-i}\) be all roles except
\(i\).  Chain rule gives

\[
 \begin{aligned}
 H(Y_i)
 &\geq I_2(R;Y_i\mid Y_{-i})\\
 &=I_2(R;Y_{[s]})-I_2(R;Y_{-i})\\
 &\geq\delta_m-\varepsilon_m,                          \tag{2.8}
 \end{aligned}
\]

where \(\delta_m=2c_m^2/((\ln2)M^2)\).  Thus each role is nondegenerate once
\(m\) is large.  Equation (2.8) is the soft analogue of the elementary
secret-sharing fact that every indispensable share must carry as much
entropy as the information gained by adding it.

---

## 3. Literal translations and the exact direct sum

Fix one row index \(m\) for this section.  At a literal translate \(a\), set

\[
 S_a=R\circ T^a,
 \qquad
 Y_{a,i}=\phi_i(Z_{a+t_i(m)}),
 \qquad
 V_a=(S_a,Y_{a,1},\ldots,Y_{a,s}).                     \tag{3.1}
\]

The observable \(V_0\) is finite-valued even though \(R\) need not be a
finite-window function of \(Z\).

### Theorem 3.1 (finite-replica extraction with an information budget)

Fix any positive summable sequence \((\gamma_j)_{j\geq2}\).  Fix also any
sequence of desired lower gaps \(g_j<\infty\).  There are integers

\[
 a_1<a_2<\cdots,
 \qquad a_j-a_{j-1}\geq g_j,                           \tag{3.2}
\]

such that

\[
 I_2(V_{a_j};V_{a_1},\ldots,V_{a_{j-1}})\leq\gamma_j   \tag{3.3}
\]

for every \(j\geq2\).  Hence, with
\(\Gamma=\sum_{j\geq2}\gamma_j\),

\[
 \operatorname {TC}(V_{a_1},\ldots,V_{a_k})
 =\sum_{j=2}^k I_2(V_{a_j};V_{a_1},\ldots,V_{a_{j-1}})
 \leq\Gamma                                            \tag{3.4}
\]

for every \(k\).

#### Proof

Suppose \(a_1,\ldots,a_{j-1}\) are fixed.  Their joint tuple is one fixed
finite observable.  By twofold mixing, as \(a\to+\infty\), the joint law of

\[
 (V_a,V_{a_1},\ldots,V_{a_{j-1}})
\]

converges on its fixed finite alphabet to the product of the two
marginals.  Mutual information is continuous on that finite simplex, so it
tends to zero.  Choose \(a_j\) beyond both the desired gap and the threshold
for (3.3).  The chain rule for total correlation is (3.4).  \(\square\)

There is no bound on the chosen \(a_j\).  The theorem permits enormous or
superexponential gaps; it does not produce a positive-density set.

### 3.2 Quantifier order

The valid order of choices is:

1. fix the original finite name, ordinary bad subsequence, binary secret
   \(R\), response \(p\), and fixed role alphabets;
2. choose one row \(m\) large enough for the desired lower bound on
   \(c_m\) and upper bound on \(\varepsilon_m\);
3. choose the total-correlation budget \((\gamma_j)\), and any desired
   finite lower gaps;
4. choose the anchors recursively, waiting as long as mixing requires at
   each finite stage;
5. take an arbitrary finite prefix \(k\), or retain the whole infinite
   sequence.

There is no legitimate reversal that first fixes a dense infinite anchor
set and then invokes qualitative mixing uniformly in \(k\).  There is also
no legitimate uniform choice over moving finite decoder windows or moving
alphabets without an additional rate.

### Lemma 3.2 (total-correlation identity)

For arbitrary finite pairs \(V_j=(S_j,Y_j)\),

\[
 \boxed{
 I_2(S^k;Y^k)
 =\sum_{j=1}^k I_2(S_j;Y_j)
  -\operatorname {TC}(S^k)-\operatorname {TC}(Y^k)
  +\operatorname {TC}(V^k).}                          \tag{3.5}
\]

This is the entropy identity obtained by expanding all three total
correlations.  Two useful consequences are

\[
 \begin{aligned}
 I_2(S^k;Y^k)&\geq\sum_j I_2(S_j;Y_j)
                    -\operatorname {TC}(S^k),\\
 I_2(S^k;Y^k)&\leq\sum_j I_2(S_j;Y_j)
                    +\operatorname {TC}(V^k).          \tag{3.6}
 \end{aligned}
\]

The first line also follows from
\(H(S^k\mid Y^k)\leq\sum_jH(S_j\mid Y_j)\).  Since both \(S^k\) and \(Y^k\)
are coordinatewise images of \(V^k\),

\[
 \operatorname {TC}(S^k),\operatorname {TC}(Y^k)
 \leq\operatorname {TC}(V^k).                         \tag{3.7}
\]

### Theorem 3.3 (soft secret-sharing direct sum)

Apply Theorem 3.1 and write \(S_j=S_{a_j}\).  For every \(k\),

\[
 I_2(S^k;Y_{[s]}^k)\geq k\delta_m-\Gamma.              \tag{3.8}
\]

For every proper role set \(I\subsetneq[s]\), the coordinate tuple
\((S_j,Y_{j,I})\) is a coordinatewise image of \(V_j\).  Equations
(1.12), (3.5), and (3.7) give

\[
 I_2(S^k;Y_I^k)\leq k\varepsilon_m+\Gamma.             \tag{3.9}
\]

For each role \(i\), coalition indispensability gives

\[
 \begin{aligned}
 I_2(S^k;Y_i^k\mid Y_{-i}^k)
 &=I_2(S^k;Y_{[s]}^k)-I_2(S^k;Y_{-i}^k)\\
 &\geq k(\delta_m-\varepsilon_m)-2\Gamma.             \tag{3.10}
 \end{aligned}
\]

There is a sharper marginal share-entropy bound.  By (2.8) and contraction
of total correlation,

\[
\begin{aligned}
 H(Y_i^k)
 &=kH(Y_i)-\operatorname {TC}(Y_i^k)\\
 &\geq k(\delta_m-\varepsilon_m)-\Gamma.              \tag{3.10a}
\end{aligned}
\]

Also

\[
 H(S^k)=k h_2(u)-\operatorname {TC}(S^k)
 \geq k h_2(u)-\Gamma.                                \tag{3.11}
\]

These estimates are uniform over all finite prefixes of the one extracted
infinite sequence.

### 3.4 Shannon and communication lengths

If a role losslessly prefix-encodes its word \(Y_i^k\), every such code has
expected length

\[
 E\ell_i\geq H(Y_i^k)
 \geq k(\delta_m-\varepsilon_m)-\Gamma.                \tag{3.12}
\]

This includes arbitrary variable-length codes satisfying Kraft's
inequality.  It is an expected-length statement, not a lower bound for
every word.

There is a corresponding communication statement.  Let \(M_i\) be any
deterministic message computed from role \(i\)'s word.  Suppose a decoder,
given all messages, outputs a list of at most \(L_0\) candidate secret
words, with miss probability \(e\).  Generalized Fano and data processing
give, for each indispensable role \(i\),

\[
 \begin{aligned}
 H(M_i)
 &\geq I_2(S^k;M_i\mid M_{-i})\\
 &\geq k h_2(u)-k\varepsilon_m-e k
       -h_2(e)-(1-e)\log_2L_0-2\Gamma.                 \tag{3.13}
 \end{aligned}
\]

For an exact unique decoder, \(e=0,L_0=1\), this becomes

\[
 H(M_i)\geq k(h_2(u)-\varepsilon_m)-2\Gamma.            \tag{3.14}
\]

The imported response does not supply such a unique decoder.  Formula
(3.13) classifies what would follow if a hard or list reconstruction
protocol were added.

### 3.5 Heterogeneous rows

One may predetermine a sequence of row indices \(m_j\), define
\(V_j=(R_{a_j},B_{m_j,a_j})\), and make the same recursive choices.  Then

\[
 D_2\!\left(P_{V_1,\ldots,V_k}\middle\|
                  \bigotimes_{j=1}^kP_{V_j}\right)\leq\Gamma.         \tag{3.15}
\]

The direct-sum bounds become

\[
 \begin{aligned}
 I_2(S^k;Y_{[s]}^k)&\geq\sum_{j\leq k}\delta_{m_j}-\Gamma,\\
 I_2(S^k;Y_I^k)&\leq\sum_{j\leq k}\varepsilon_{m_j}+\Gamma,\\
 H(Y_i^k)&\geq\sum_{j\leq k}
       (\delta_{m_j}-\varepsilon_{m_j})-\Gamma.         \tag{3.16}
 \end{aligned}
\]

Thus choosing all \(m_j\) beyond one threshold retains a uniform linear
bound.  Moving, possibly superlacunary, shape diameters only enlarge the
physical span.  The fixed-row case is cleaner because every role is a
literal translate of one fixed finite observable and the product reference
is iid.

---

## 4. List decoding and a genuine sparse direct product

### Lemma 4.1 (generalized list Fano)

Let \(S\) take values in a set of size at most \(2^k\).  If
\(\mathcal L(Y)\) is a list of size at most \(L_0\), and

\[
 e=P(S\notin\mathcal L(Y)),                             \tag{4.1}
\]

then

\[
 H(S\mid Y)
 \leq h_2(e)+(1-e)\log_2L_0+e k.                       \tag{4.2}
\]

Indeed, reveal the miss indicator.  On success there are at most \(L_0\)
possibilities; on failure there are at most \(2^k\).  Equivalently,

\[
 I_2(S;Y)
 \geq H(S)-h_2(e)-(1-e)\log_2L_0-e k.                  \tag{4.3}
\]

This direction is necessary for a good list.  Mutual information by itself
does not reverse (4.3) into a small-error unique decoder.

### Theorem 4.2 (posterior lists on the selected translations)

Fix \(m\), and let \(P_m\) be the one-copy law of
\((S,Y)=(R,B_m)\).  Put

\[
 \ell_m=H_{P_m}(S\mid Y),
 \qquad
 \Lambda_m=max_{P_m(s,y)>0}\bigl[-\log_2P_m(s\mid y)\bigr]<\infty.
                                                               \tag{4.4}
\]

If \(\Lambda_m=0\), the one-copy decoder is already perfect.  Otherwise,
for any \(a>0\), define the product-posterior list

\[
 \mathcal L_{m,k}(y^k)
 =\left\{s^k:
 P_m^{\otimes k}(s^k\mid y^k)
 \geq2^{-k(\ell_m+a)}\right\}.                         \tag{4.5}
\]

This definition is used on product-positive \(y^k\); on a null \(y^k\) set
the list arbitrarily, say to the empty list.  Finite relative entropy makes
the same set null under the actual translated law.

Then

\[
 |\mathcal L_{m,k}(y^k)|\leq2^{k(\ell_m+a)}             \tag{4.6}
\]

for every \(y^k\).  Under the product reference law, Hoeffding gives

\[
 p_k:=P_m^{\otimes k}
       (S^k\notin\mathcal L_{m,k}(Y^k))
 \leq\exp\!\left(-{2ka^2\over\Lambda_m^2}\right).     \tag{4.7}
\]

Let \(Q_k\) be the actual law on the translations from Theorem 3.1.  Since
\(D_2(Q_k\|P_m^{\otimes k})\leq\Gamma\), data processing to the error event
gives

\[
 \Gamma
 \geq d_2(e_k\|p_k)
 \geq e_k\log_2(1/p_k)-1.                              \tag{4.8}
\]

Therefore

\[
 e_k:=Q_k(S^k\notin\mathcal L_{m,k}(Y^k))
 \leq { (\Gamma+1)\Lambda_m^2\ln2\over2ka^2}
 \longrightarrow0.                                    \tag{4.9}
\]

Finally, Proposition 2.1 gives

\[
 \ell_m=h_2(u)-I_2(R;B_m)
 \leq h_2(u)-\delta_m.                                 \tag{4.10}
\]

Thus the selected literal translations admit asymptotically reliable lists
whose exponent is at most

\[
 h_2(u)-\delta_m+a,                                    \tag{4.11}
\]

a fixed saving over the full typical secret exponent.  The list is defined
from the mathematical one-copy law.  It is not asserted computable.

More precisely, one may take any \(a_k\downarrow0\) with
\(k a_k^2\to\infty\).  Then (4.6) has exponent
\(\ell_m+a_k\leq h_2(u)-\delta_m+o(1)\), while the right side of (4.9)
still tends to zero.  This is the \(\delta_m-o(1)\) list-rate saving used
in Theorem 10.1.

The constant \(\Lambda_m\) can deteriorate without bound as \(m\) changes.
There is no row-uniform hardening or list-error rate in the imported data.

### 4.3 Infinite product domination in relative entropy

Let \(Q_\infty\) be the law of the entire selected sequence
\((V_{a_j})_{j\geq1}\), and \(P_\infty=P_m^{\otimes\mathbb N}\).  From
(3.4),

\[
 D_2(Q_\infty\|P_\infty)
 =\sup_kD_2(Q_k\|P_m^{\otimes k})\leq\Gamma.            \tag{4.12}
\]

In particular,

\[
 Q_\infty\ll P_\infty.                                \tag{4.13}
\]

Every almost-sure iid property of the one-copy product law therefore holds
on the selected translated sequence.  This is stronger than pairwise
near-independence.  It still says nothing about the density of the selected
times.

---

## 5. Physical share sites and the convex-hull accounting

### 5.1 Exact fixed-shape geometry

For the first \(k\) anchors put

\[
 A_k=\{a_1,\ldots,a_k\},
 \qquad L_k=\max A_k-\min A_k+1.                        \tag{5.1}
\]

For a fixed row \(m\), role \(i\) occupies

\[
 U_{k,i}=A_k+t_i(m).                                    \tag{5.2}
\]

It has exactly \(k\) distinct physical sites and convex-hull length exactly
\(L_k\).  The full remote share union is

\[
 U_k=A_k+F_m,
 \qquad F_m=\{t_1(m),\ldots,t_s(m)\}.                   \tag{5.3}
\]

Its cardinality and hull satisfy

\[
 k\leq|U_k|\leq sk,
 \qquad
 |\operatorname{hull}(U_k)|=L_k+t_s(m)-t_1(m).          \tag{5.4}
\]

If the secret sites are included, the augmented shape is
\(\{0\}\cup F_m\), and its union has hull length

\[
 L_k+D_m.                                               \tag{5.5}
\]

No disjointness is assumed in (5.2)--(5.5).  Shares of different roles may
occupy the same physical site; the full observed tuple is then a fixed
vector of functions of that site symbol.

### Proposition 5.1 (secret-density wall)

Let

\[
 H_R(L)=H(R_0,\ldots,R_{L-1}).                          \tag{5.6}
\]

The binary \(R\)-process is a zero-entropy factor, so \(H_R(L)=o(L)\).  The
selected secret word is a coordinate projection of the contiguous
\(R\)-block on its anchor hull.  By (3.11),

\[
 k h_2(u)-\Gamma
 \leq H(S^k)
 \leq H_R(L_k).                                        \tag{5.7}
\]

Thus

\[
 {k\over L_k}
 \leq {H_R(L_k)+\Gamma\over h_2(u)L_k}
 \longrightarrow0.                                    \tag{5.8}
\]

This proof does not mention the shape diameter, decoder, or share overlap.
Any sequence on which the shifted secrets have asymptotically positive
entropy per selected time is necessarily zero density in physical time.

### Proposition 5.2 (role-by-role physical entropy wall)

The role word \(Y_i^k\) is a function of the \(Z\)-symbols in an interval of
length \(L_k\).  Hence (3.10a) and stationarity give

\[
 k(\delta_m-\varepsilon_m)-\Gamma
 \leq H(Y_i^k)
 \leq H_Z(L_k).                                        \tag{5.9}
\]

For a sufficiently large fixed \(m\), the coefficient
\(\delta_m-\varepsilon_m\) is positive.  Consequently

\[
 {k\over L_k}
 \leq {H_Z(L_k)+\Gamma
        \over(\delta_m-\varepsilon_m)L_k}
 \longrightarrow0.                                    \tag{5.10}
\]

The full coalition similarly satisfies

\[
 k\delta_m-\Gamma
 \leq H(Y_{[s]}^k)
 \leq H_Z(L_k+D_m),                                    \tag{5.11}
\]

and therefore

\[
 {k\over L_k+D_m}
 \leq {H_Z(L_k+D_m)+\Gamma
        \over\delta_m(L_k+D_m)}
 \longrightarrow0.                                    \tag{5.12}
\]

For fixed \(m\), \(D_m\) is a constant as \(k\to\infty\).  For moving
superlacunary shapes it is an additional span cost.

### 5.3 Selected-site rate versus ambient-site rate

Equations (3.8) and (3.10a) yield

\[
 {H(Y_i^k)\over|U_{k,i}|}
 \geq\delta_m-\varepsilon_m-{\Gamma\over k},            \tag{5.13}
\]

and, because \(|U_k|\leq sk\),

\[
 {H(Y_{[s]}^k)\over|U_k|}
 \geq{\delta_m\over s}-{\Gamma\over sk}.              \tag{5.14}
\]

Thus there really is positive information per selected role site and per
selected physical share site.  But (5.8) implies

\[
 {|U_k|\over L_k+D_m}\leq{s k\over L_k+D_m}\longrightarrow0.         \tag{5.15}
\]

The selected share set itself has zero ambient density.  Positive
selected-site complexity and zero convex-hull complexity are therefore
compatible, not contradictory.

### 5.4 The separate diameter loss

Suppose the augmented convex-hull intervals

\[
 [a_j,a_j+D_m]
\]

are pairwise disjoint and ordered.  Then

\[
 a_{j+1}-a_j\geq D_m+1,
 \qquad
 L_k\geq(k-1)(D_m+1)+1.                                \tag{5.16}
\]

It follows exactly that

\[
 L_k+D_m\geq k(D_m+1),
 \qquad
 {k\over L_k+D_m}\leq{1\over D_m+1}.                  \tag{5.17}
\]

This is the explicit shape-diameter factor.  It tends to zero on an
escaping row because \(D_m\to\infty\).

Literal point sets \(a_j+(\{0\}\cup F_m)\) can be disjoint while their
convex-hull intervals interlace, so point-set disjointness alone does not
imply (5.16).  Allowing such overlap can remove the elementary
\(1/(D_m+1)\) estimate.  It cannot remove (5.8)--(5.10).

### 5.5 Heterogeneous superlacunary shapes

For instances \((m_j,a_j)\), let

\[
 \mathcal U_k=\bigcup_{j\leq k}
   \bigl(a_j+(\{0\}\cup F_{m_j})\bigr),                \tag{5.18}
\]

and let \(W_k\) be the length of its convex hull.  The secret anchors alone
still obey (5.7)--(5.8).  Hence \(k/W_k\leq k/L_k\to0\).  If the intervals
are disjoint, then

\[
 W_k\geq\sum_{j\leq k}(D_{m_j}+1),
 \qquad
 {k\over W_k}\leq
 {k\over\sum_{j\leq k}(D_{m_j}+1)}.                   \tag{5.19}
\]

For superlacunary \(D_{m_j}\), this average-diameter loss is much worse
than a fixed \(1/D_m\) factor.  No candidate complexity argument recovers
the discarded span.

---

## 6. Shannon, Kolmogorov, and Brudno complexity

### 6.1 Prefix descriptions

For a finite random variable \(X\), every prefix code satisfies

\[
 E\ell(X)\geq H(X).                                    \tag{6.1}
\]

Conversely, if the law is available to the encoder, a Shannon code has

\[
 E\ell(X)<H(X)+1.                                      \tag{6.2}
\]

Thus (5.9) is a genuine linear expected description lower bound on the
selected role word, while (1.1) supplies an \(o(L_k)\) optimal expected
description of the containing physical block.

### 6.2 Prefix-free Kolmogorov complexity

Fix a universal prefix machine, possibly relative to an explicitly named
oracle \(\mathcal O\), and write \(K^{\mathcal O}\).  Kraft's inequality
implies, for every finite distribution \(P\),

\[
 E_P K^{\mathcal O}(X)\geq H(P).                       \tag{6.3}
\]

No computability of \(P\) is required for this lower bound.  An upper
coding theorem of the form

\[
 E_PK^{\mathcal O}(X)
 \leq H(P)+K^{\mathcal O}(P)+O(1)                      \tag{6.4}
\]

does require a computable description of \(P\), or an oracle relative to
which \(P\) is computable.  The oracle may encode the system, finite name,
row, and anchor schedule; it must not encode the sampled orbit word itself.
An oracle containing the sample would make every complexity conclusion
vacuous.

Similarly,

\[
 K^{\mathcal O}(S^k)
 \leq K^{\mathcal O}(Y^k)+O(1)                         \tag{6.5}
\]

requires a uniform computable hard decoder.  The measurable soft posterior
in (2.7) does not provide one.  A computable list decoder only gives a bound
with an additional list-index cost of approximately \(\log_2L_0\).

Qualitative mixing supplies no effective procedure for finding the
anchors in Theorem 3.1.  Effective or Martin-Löf-random formulations must
therefore assume a computable mixing modulus/anchor schedule or place that
nonsample information in the oracle.

### Theorem 6.1 (Brudno complexity on the sparse selected sequence)

For fixed \(m\), retain the infinite anchors from Theorem 3.1.  By (4.13),
their law is absolutely continuous with respect to the iid one-copy product
law.  Classical Brudno's theorem for the iid role-\(i\) process therefore
transfers to the actual selected sequence:

\[
 \lim_{k\to\infty}{K(Y_{a_1,i}\cdots Y_{a_k,i})\over k}
 =H(Y_i)
 \quad\text{for }Q_\infty\text{-a.e. selected word}.   \tag{6.6}
\]

Plain and prefix-free complexity have the same normalized limit.  The
classical almost-sure statement (6.6) does **not** require the one-copy law
to be computable.  Effective randomness versions do.

By (2.8),

\[
 H(Y_i)\geq\delta_m-\varepsilon_m>0                    \tag{6.7}
\]

for a sufficiently large row.  Hence (6.6) is a positive algorithmic
description rate per selected role site.

On the other hand, every selected word has the literal upper bound

\[
 K(Y_{a_1,i}\cdots Y_{a_k,i})
 \leq k\log_2|\mathcal A_i|+O(\log k).                 \tag{6.8}
\]

Combining (6.8) with \(k/L_k\to0\) gives

\[
 {K(Y_{a_1,i}\cdots Y_{a_k,i})\over L_k}\longrightarrow0.           \tag{6.9}
\]

This is the algorithmic version of the selected-site/ambient-site split.

### 6.3 Ordinary contiguous Brudno blocks

The \(Z\)-process and \(R\)-process are ergodic zero-entropy finite-alphabet
processes.  Classical Brudno gives

\[
 {K(Z_0\cdots Z_{n-1})\over n}\longrightarrow0,
 \qquad
 {K(R_0\cdots R_{n-1})\over n}\longrightarrow0
 \quad\text{a.e.}                                      \tag{6.10}
\]

Sparse sampling is not an ordinary contiguous Brudno block and need not
have zero complexity per selected coordinate.  Theorem 6.1 proves exactly
that it can have positive complexity.  Equation (6.9) shows why this does
not yield a positive physical rate.

---

## 7. VC dimension, shattering, and moving dimensions

### Proposition 7.1 (exact Sauer consequence)

Let

\[
 \mathcal C_k=\operatorname {supp}(S^k)\subseteq\{0,1\}^k.            \tag{7.1}
\]

By (3.11),

\[
 |\mathcal C_k|\geq2^{H(S^k)}
 \geq2^{k h_2(u)-\Gamma}.                              \tag{7.2}
\]

If \(d_k=\operatorname {VC}(\mathcal C_k)\), Sauer--Shelah gives the exact
finite inequality

\[
 2^{k h_2(u)-\Gamma}
 \leq|\mathcal C_k|
 \leq\sum_{j=0}^{d_k}{k\choose j}.                     \tag{7.3}
\]

For \(d_k\leq k/2\),

\[
 \sum_{j=0}^{d_k}{k\choose j}
 \leq2^{k h_2(d_k/k)}.                                 \tag{7.4}
\]

Consequently, for every \(\alpha\in[0,1/2]\) with

\[
 h_2(\alpha)<h_2(u)-{\Gamma\over k},                   \tag{7.5}
\]

one must have \(d_k>\alpha k\).  In particular,

\[
 \liminf_{k\to\infty}{d_k\over k}
 \geq h_2^{-1}(h_2(u))=\min(u,1-u),                    \tag{7.6}
\]

where the inverse is taken on ([0,1/2]).

This is genuine linear shattering on the selected secret coordinates.  It
does not help with ambient density.  The shattered coordinates are a
subset of an already zero-density anchor set.

### 7.2 Why support shattering is weaker than information

A support can contain every binary pattern while assigning almost all its
mass to one word.  Thus VC dimension alone gives neither a Shannon lower
bound nor a high-probability decoder/list assertion.  Conversely, Shannon
entropy forces a large support and hence (7.3), but it does not make the
shattered patterns equiprobable.  Smooth or min-entropy control would be an
additional hypothesis.

The bounded-total-correlation extraction does give product-typical
behavior on the sparse selected sequence, through (4.12)--(4.13).  It
still cannot move those shattered coordinates into a positive-density
physical set because (5.8) forbids that move.

### 7.3 A Fannes dimension ledger

The sequential mutual-information construction avoids a dangerous
one-shot entropy-continuity loss.  Suppose instead that \(Q_k\) has the
same one-copy marginal \(P\) in every coordinate, as literal translates
do, and one proves only

\[
 \left\|Q_k-P^{\otimes k}\right\|_{\rm TV}\leq\tau
\]

on an alphabet of one-copy size \(Q\).  For sufficiently small \(\tau\),
Fannes--Audenaert gives

\[
 \operatorname {TC}_{Q_k}(V^k)
 =H(P^{\otimes k})-H(Q_k)
 \leq h_2(\tau)+\tau\log_2(Q^k-1).                    \tag{7.7}
\]

The loss is asymptotically

\[
 h_2(\tau)+\tau k\log_2Q.                              \tag{7.8}
\]

For an absolute finite-\(k\) error one must fix \(k\) before choosing
\(\tau\), or make \(\tau k\log Q\) small.  For a per-copy error one still
needs \(\tau\log Q=o(1)\).

The actual R-630 typing has fixed \(Q\).  If one first replaces the tail
secret or posterior by a window of length \(w_m\), however, the effective
alphabet can be

\[
 Q_m=|\mathcal Z|^{w_m}.                               \tag{7.9}
\]

Then the Fannes loss contains

\[
 \tau k w_m\log_2|\mathcal Z|.                         \tag{7.10}
\]

Neither qualitative mixing nor tail measurability supplies a rate relating
\(\tau\) and \(w_m\).  A moving-alphabet Fannes proof therefore loses exactly
the decoder-window factor it was meant to control.

---

## 8. Adversarial finite models and dynamical stress tests

### 8.1 Repeated secret: the exact redundancy penalty

Let \(H\) be one fair bit and, for \(j=1,\ldots,k\), put

\[
 S_j=H,
 \qquad Y_j=H.                                         \tag{8.1}
\]

Every one-copy mutual information equals one bit, but

\[
 \sum_jI(S_j;Y_j)=k,
 \qquad I(S^k;Y^k)=1,
 \qquad\operatorname {TC}(S^k)=k-1.                   \tag{8.2}
\]

The first inequality in (3.6) is an equality.  This finite information
model is not offered as a mixing process; it is the exact adversary to any
argument that simply adds one-copy responses.  Dense anchors in a
zero-entropy secret process behave in this direction: total correlation
absorbs almost all nominal copies.

### 8.2 Perfect XOR secret sharing: sharp selected-site bounds

For \(s\geq2\), take a fair secret \(S\), independent fair masks
\(X_1,\ldots,X_{s-1}\), and shares

\[
 Y_i=X_i\quad(i<s),
 \qquad
 Y_s=S\oplus X_1\oplus\cdots\oplus X_{s-1}.            \tag{8.3}
\]

The full coalition determines \(S\), while every proper coalition is
independent of \(S\).  For \(k\) iid copies,

\[
 I(S^k;Y_{[s]}^k)=k,
 \qquad I(S^k;Y_I^k)=0 (I\subsetneq[s]),
 \qquad H(Y_i^k)=k.                                   \tag{8.4}
\]

Thus the role share-size inequality is sharp.  If the copies are placed in
interval-disjoint shapes of diameter \(D\), their physical density is only
(1/(D+1)), exactly as in (5.17).  The finite secret-sharing table contains
no mechanism for realizing an escaping catalogue inside one fixed
zero-entropy mixing orbit source.

### 8.3 Primitive noisy parity/quasigroup recurrence

Let \(G\) be a finite abelian group, let

\[
 0=s_0<s_1<\cdots<s_{r-1}=D,
\]

and define

\[
 X_{t+D}=\xi_t-\sum_{j=0}^{r-2}X_{t+s_j},              \tag{8.5}
\]

where \((\xi_t)\) are iid with a full-support law \(\vartheta\).  As audited
in R-627, the \(D\)-register chain is primitive, the output is mixing at all
finite orders, every proper marginal of the one-shape law is uniform
product, and

\[
 h(X)=H(\vartheta)>0.                                   \tag{8.6}
\]

This model explains what a dense supply of genuinely new translated
constraints costs: innovations pay a positive entropy rate.  At the hard
endpoint \(\vartheta=\delta_0\), the recurrence is deterministic finite
state and nonmixing.  Letting \(D\to\infty\) changes the source.  Hence the
model supports the finite code inequalities but supplies neither one fixed
zero-entropy mixing source nor an escaping infinite catalogue.

### 8.4 Zero-entropy mixing delayed codes

Mixing zero-entropy rank-one names are compatible with arbitrarily poor
quantitative prediction and mixing scales.  They are a stress test, not an
asserted least-order counterexample.  Tail measurability of \(R\) says that
for each error tolerance one can approximate it by some finite remote
window; it gives no usable bound on the required window length

\[
 w=w(N,\alpha).                                        \tag{8.7}
\]

If a finite-window estimate \(\widehat R\) has bit error at most \(\alpha\),
binary Fano gives only

\[
 I_2(R;\widehat R)\geq h_2(u)-h_2(\alpha).              \tag{8.8}
\]

Making \(k\) localized decoder windows interval-disjoint incurs density at
most (1/w).  Demanding a small whole-vector error by a union bound requires
a one-copy error of order (1/k), so the uncontrolled window becomes
(w(N,1/k)).  If the windows are allowed to overlap, their outputs can be
highly redundant and the total-correlation term reappears.  Qualitative
mixing gives no third option.

### 8.5 Sparse high sequence entropy

Theorem 3.1 itself constructs the relevant stress phenomenon.  Any
nonconstant finite observable in a twofold-mixing system can be sampled at
a sufficiently sparse deterministic sequence so that its prefix laws have
uniformly bounded total correlation relative to iid.  Thus a zero-entropy
mixing process can have

\[
 H(V_{a_1},\ldots,V_{a_k})\geq kH(V)-\Gamma,            \tag{8.9}
\]

and positive Brudno complexity per selected coordinate.  Equations
(5.7)--(5.8) prove simultaneously that such a sequence must have zero
ordinary density.  Sparse high sequence entropy is therefore not a route
around the wall; it is the canonical example of the wall.

### 8.6 Superlacunary shapes

Thinning the original bad row may make \(D_{m+1}\) dominate any prescribed
function of \(D_m\).  For each fixed \(m\), all finite information bounds in
Sections 2--4 remain valid.  No constant there contains \(D_m\).  Physical
realization has one of two ledgers:

* interval-separated replicas pay the explicit \(1/(D_m+1)\) factor;
* overlapping replicas avoid that elementary factor but must pay the
  secret/name total-correlation density loss (5.8)--(5.10).

For varying shapes the hull pays the average diameter in (5.19), and any
finite-window/Fannes method also pays the moving-alphabet factor (7.10).
Superlacunarity helps finite isolation but never supplies density.

---

## 9. Route-by-route loss classification

| route | rigorous finite gain | unavoidable loss under the imported hypotheses |
|---|---|---|
| posterior/Brier | \(E q_m^2\geq c_m^2/M^2\) | soft prediction, no hard decoder |
| Shannon mutual information | \(I(R;B_m)\geq\delta_m\) | one-copy information need not add |
| total-correlation direct sum | full \(\geq k\delta_m-\Gamma\), proper \(\leq k\varepsilon_m+\Gamma\) | anchors are chosen after unquantified mixing waits |
| secret-share length | \(H(Y_i^k)\geq k(\delta_m-\varepsilon_m)-\Gamma\) | positive only per selected site |
| product list | exponent \(\leq h_2(u)-\delta_m+a\), miss \(O(1/k)\) | exponential list remains; constants may move with \(m\) |
| communication/Fano | (3.13) for any added list protocol | imported response does not supply unique decoding |
| Brudno/Kolmogorov | positive complexity per selected role coordinate | selected sequence has zero physical density |
| VC/Sauer | linear shattering dimension on selected secrets | support control is not mass control; anchors remain sparse |
| disjoint block packing | exact bookkeeping | \(1/(D_m+1)\) diameter loss |
| overlapping packing | removes elementary \(1/D_m\) loss | zero-entropy/total-correlation loss remains |
| one-shot Fannes | continuity on a fixed finite alphabet | \(\tau k\log Q\), or \(\tau k w_m\log|Z|\) for moving windows |
| heterogeneous shapes | sum of one-copy gains | average-diameter and unquantified-gap losses |

Every method yields either a soft/hard-decoder loss, a total-correlation
loss, a shape/window loss, or a physical-density loss.  The
total-correlation extraction removes the first redundancy loss only by
choosing a sparse sequence; zero entropy then proves that sparsity is
necessary.

---

## 10. Exact local-to-global theorem and stopping point

### Theorem 10.1 (best description-complexity consequence)

Assume (1.1)--(1.6).  Then for every sufficiently large fixed row \(m\) and
every \(\Gamma>0\), there is an infinite sequence of literal translations
\((a_j)\) such that:

1. its instance law has total correlation at most \(\Gamma\) for every
   finite prefix;
2. the full coalition contains at least \(k\delta_m-\Gamma\) bits about the
   \(k\) secrets;
3. every proper coalition contains at most
   \(k\varepsilon_m+\Gamma\) bits;
4. every role has Shannon/prefix-code entropy at least
   \(k(\delta_m-\varepsilon_m)-\Gamma\);
5. product-posterior lists save \(\delta_m-o(1)\) bits per secret in their
   exponent and have miss probability tending to zero;
6. every role has almost-sure positive Brudno complexity per selected
   coordinate; and
7. the anchor set, every role set, and the union of physical share sites
   all have zero density in their convex hull.

Items 1--6 are the strongest finite/direct-product description consequence
found.  Item 7 prevents a positive ambient information or complexity rate.

### Corollary 10.2 (what a density mechanism would have to add)

Any proof that upgrades the least-order secret to positive ambient
description rate must add at least one ingredient not present in
(1.1)--(1.6), for example:

* a quantitative mixing modulus producing bounded or positive-density
  replica gaps;
* a bounded-diameter or positive-density family of shapes;
* a uniformly bounded finite decoder window with controlled error;
* a hard reconstruction rule compatible across overlapping translates;
* a smooth/min-entropy statement on a positive-density block; or
* a new overlap theorem that controls total correlation without sparse
  extraction.

Indeed, positive-density anchors together with
\(\operatorname {TC}(S^k)=o(k)\) would contradict (5.7) and the zero entropy
of the \(R\)-factor immediately.  Thus such a theorem cannot be obtained by
improving constants in Pinsker, Fano, Sauer, or Shannon coding.  It must
alter the structural hypotheses.

The route therefore stops at a sharp local-to-global no-go rather than an
order-descent theorem.

---

## 11. Finite checker and audit boundary

Run

```text
./verify_r633_description_complexity.py
```

The checker verifies:

1. a soft binary channel with exact response \(1/4\), exact Brier gain
   \(1/16\), and the Pinsker information inequality;
2. perfect three-role XOR secret sharing, proper-coalition privacy, and its
   iid direct sum;
3. the total-correlation identity on the repeated-secret adversary, where
   \(k\) nominal bits collapse to one;
4. equality in the zero-error list-Fano ledger;
5. the extremal Sauer class of all binary words of weight at most \(d\); and
6. the exact \(1/(D+1)\) convex-hull density for interval-disjoint shapes.

It deliberately does not verify qualitative mixing, least-order
extraction, tail measurability, zero entropy, infinite-product absolute
continuity, Brudno's theorem, or the absence of a mixing rate.  Those are
mathematical inputs and proofs, not finite arithmetic identities.

No registry or reservation state has been changed by this report.
