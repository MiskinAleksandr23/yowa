# R-678 — Ordered-gap mass transport, crossing flux, and scalar root rigidity

## 0. Verdict and exact frontier

This branch does **not** prove that twofold mixing implies mixing of every
finite order.  It proves a new exact classification of one natural
one-dimensional closing operation and records the precise point at which
ordered interval geometry stops.

The strongest new statement is the following finite scalar-root theorem.
Let

\[
 P(z)=\sum_s\alpha_s z^s,\qquad Q(z)=\sum_t\beta_tz^t
 \quad\text{in }\mathbb C[z,z^{-1}].
\]

If, for some \(c\ne0\),

\[
 \langle P(U)A,Q(U)B\rangle=c\langle A,B\rangle       \tag{0.1}
\]

for every invertible probability-preserving system and every pair of bounded
centered observables, then

\[
 P(z)=az^h,\qquad Q(z)=bz^h,\qquad a\overline b=c.     \tag{0.2}
\]

Conversely (0.2) plainly implies (0.1).  It is enough to assume (0.1) only
for the fair Bernoulli shift.  Thus two separately filtered finite
translation-covariant scalar readers can erase their root marks and retain
an arbitrary same-root bilinear coefficient only by choosing one
deterministic common root.  A diffuse finite **separate** scalar rooting
cannot do it.  This is a Laurent-**unit** theorem, not the \(\mathbb F _2\)
no-finite-cycle statement registered in R-667.

There are two exact companion statements.

1. A translation-covariant interval transport on \(\mathbb Z\) has a
   discrete divergence identity.  Its expected current is mean mass times
   mean displacement, and its expected unsigned crossing load is mean mass
   times mean absolute displacement.  Counting every edge of a diameter
   \(D\) bad interval therefore costs exactly \(D\) units of local load;
   rooting it at one edge preserves intensity one but supplies no
   amplification.
2. If the left and right products at an ordered cut are separately rooted at
   one of their physical roles, every cross-root bilinear coefficient has an
   ordinary lower-order limit after the standard bounded-difference
   thinning.  The two chosen roles collide.  Hence role anchoring controls
   the collision boundary, but it deletes the same-root top coefficient it
   was meant to retain.

The first unresolved assertion is origin-specific.  For the special moving
profiles produced by one fixed automorphism and one infinite bad row, one
would need a nonuniversal relation which turns the same-root value into a
fixed proper-role coefficient.  The theorem above rules out a universal
finite scalar filter identity; it does not rule out an identity peculiar to
genuine off-diagonal limits.  Producing such an identity with fixed readers
would give the missing order descent and is therefore theorem-strength.

All statements below keep fixed observables, arbitrary signed
pairwise-separated tuples, and ordinary (not Cesaro or density-one) limits.

## 1. Quantifiers and legitimate ordering

Write \(U^nf=f\circ T^n\).  Mixing of order \(r\) means that for every fixed
bounded \(f_1,\ldots,f_r\),

\[
 \int\prod_{i=1}^rU^{n_i(m)}f_i\,d\mu
 \longrightarrow\prod_{i=1}^r\int f_i\,d\mu          \tag{1.1}
\]

whenever

\[
 \min_{i\ne j}|n_i(m)-n_j(m)|\longrightarrow\infty. \tag{1.2}
\]

The integers in (1.2) may be negative and may be interlaced in their role
labels.  There are only \(r!\) temporal orders.  On a subsequence one fixed
permutation \(\pi\) satisfies

\[
 n_{\pi(1)}(m)<\cdots<n_{\pi(r)}(m).                  \tag{1.3}
\]

Relabel the functions by the same \(\pi\), and subtract the common time
\(n_{\pi(1)}(m)\).  This is the only sorting used below.  The adjacent gaps
in (1.3) all tend to infinity.  No role is silently kept attached to its old
chronological position.

If order \(r\) fails and all smaller orders hold, centering and expanding the
product gives fixed real centered contractions \(f_i\), an ordered row
\(t_1(m)<\cdots<t_r(m)\), and, after an ordinary subsequence,

\[
 c_m:=\int\prod_iU^{t_i(m)}f_i\,d\mu\longrightarrow\rho\ne0. \tag{1.4}
\]

All proper fixed-role moments along this row tend to zero.  Passing to the
subsequence in (1.4) is legitimate when witnessing failure; no conclusion is
asserted only on an averaged set of indices.

## 2. The endpoint prediction corridor

This section fixes the finite-name scope carefully.  It is an exact ordered
gap lemma, but its tail conclusion belongs to the already registered
R-015/R-577/R-624 Pinsker-localization family and is not the new part of
R-678.

Let \(\mathcal P\) be one fixed finite partition and suppose
\(f_1,\ldots,f_r\) are \(\mathcal P\)-measurable.  Put

\[
 \mathcal F_q^-=
 \sigma\{U^kh:h\in L^\infty(\mathcal P),\ k\le q\},
 \qquad
 \mathcal D_{\mathcal P}^-=\bigcap_{d\ge1}\mathcal F_{-d}^- . \tag{2.1}
\]

The algebra \(\mathcal D_{\mathcal P}^-\) is the deterministic remote-past
tail of this **particular name**.  It is invariant and lies in the Pinsker
algebra, but it need not equal the whole-system Pinsker algebra when
\(\mathcal P\) is not a generator.

### Theorem 2.1 (every-root prediction corridor)

Let \(t_1<\cdots<t_r\), let \(f_r\) be centered, and set
\(G=t_r-t_{r-1}\).  For every integer \(1\le d\le G\),

\[
 \left|\int\prod_{i=1}^rU^{t_i}f_i\,d\mu\right|
 \le
 \left(\prod_{i<r}\|f_i\|_\infty\right)
 \left\|E(U^df_r\mid\mathcal F_0^-)\right\|_2 .      \tag{2.2}
\]

Consequently, if (1.4) holds and the last gaps tend to infinity, then

\[
 |\rho|\le
 \left(\prod_{i<r}\|f_i\|_\infty\right)
 \|E(f_r\mid\mathcal D_{\mathcal P}^-)\|_2.          \tag{2.3}
\]

There is a reversed statement for the first role and the remote-future tail.

#### Proof

For \(d\le G\), root the interval at \(q=t_r-d\) and translate by \(-q\).
Then

\[
 L_{q}:=\prod_{i<r}U^{t_i-q}f_i\in L^2(\mathcal F_0^-),
 \qquad U^{t_r-q}f_r=U^df_r.                          \tag{2.4}
\]

Since \(f_r\) is centered,

\[
 \int\prod_iU^{t_i}f_i
 =\int L_qE(U^df_r\mid\mathcal F_0^-)\,d\mu .        \tag{2.5}
\]

Cauchy--Schwarz and
\(\|L_q\|_2\le\prod_{i<r}\|f_i\|_\infty\) prove (2.2).
Conditional expectation is equivariant:

\[
 U^{-d}E(U^df_r\mid\mathcal F_0^-)
   =E(f_r\mid\mathcal F_{-d}^-).                     \tag{2.6}
\]

For each fixed \(d\), apply (2.2) to all sufficiently large rows in (1.4).
Then let \(d\to\infty\).  Reverse-martingale convergence in (2.6) gives
(2.3).  Reversing time proves the future version.  \(\square\)

For contractions, (2.2) gives prediction norm at least \(|c_m|\) at every
integer root \(q\in[t_{r-1}(m),t_r(m)-1]\).  Hence, for every
\(\varepsilon>0\), the norm is at least \(|\rho|-\varepsilon\) throughout
that last gap for all sufficiently large \(m\); no selected midpoint is
needed.  This does not produce a fixed lower-order reader.  In a zero-entropy
name, \(\mathcal D_{\mathcal P}^-\) may be the whole coded factor.  For
arbitrary bounded readers one first makes one fixed finite simple
approximation; for indicator witnesses the finite partition generated by the
finitely many sets contains them exactly.

## 3. Rooted mass transport and one-dimensional crossing flux

Let \((W_x)_{x\in\mathbb Z}\) be a stationary nonnegative integrable field.
Let \(p\) be a finitely supported probability on \(\mathbb Z\).  Site \(x\)
sends mass

\[
 M(x,x+u)=p(u)W_x.                                    \tag{3.1}
\]

The incoming mass at \(y\) is

\[
 I_y=\sum_up(u)W_{y-u}.                               \tag{3.2}
\]

Define the net rightward flux and unsigned load across the cut
\(e+\tfrac12\) by

\[
 \begin{aligned}
 J_e={}&\sum_{x\le e<y}M(x,y)-\sum_{y\le e<x}M(x,y),\\
 K_e={}&\sum_{x\le e<y}M(x,y)+\sum_{y\le e<x}M(x,y).
 \end{aligned}                                       \tag{3.3}
\]

All sums are finite because \(p\) has finite support.

### Theorem 3.1 (divergence, current, and crossing load)

Pathwise,

\[
 W_e-I_e=J_e-J_{e-1}.                                 \tag{3.4}
\]

Moreover,

\[
 EI_0=EW_0,\qquad
 EJ_0=EW_0\sum_u u p(u),\qquad
 EK_0=EW_0\sum_u|u|p(u).                             \tag{3.5}
\]

#### Proof

For (3.4), every transported mass contributes \(+M(x,y)\) to the divergence
at its source, \(-M(x,y)\) at its destination, and the difference of its
two adjacent cut indicators gives exactly those endpoint signs.  Summing
over transports proves the identity.  The first formula in (3.5) is
stationarity and \(\sum p=1\).  A jump by \(u>0\) crosses exactly \(u\)
rightward cuts, while a jump by \(u<0\) crosses exactly \(|u|\) leftward
cuts.  Translation invariance gives the other two formulas.  \(\square\)

Thus stationarity does not force the current to be zero.  On the line,
divergence-free expected flux is a constant, and that constant is precisely
mean displacement times intensity.  This is the exact one-dimensional
content of unimodular mass transport here; it does not select a vertex.

There is a particularly sharp interval count.  The hull \([x,x+D]\)
crosses the edge \(e+\tfrac12\) exactly for

\[
 x=e-D+1,\ldots,e,                                    \tag{3.6}
\]

so exactly \(D\) common translates cross every edge.  If every translate
places a nonnegative charge \(a\) on every edge of its hull, the local load
is exactly \(Da\).  For scales \(D_m\ge1\), charges \(a_m\ge a_*>0\), and a
nonnegative superposition in which scale \(m\) has mean occurrence intensity
\(w_m\), finite expected local load requires

\[
 \sum_mw_mD_ma_m<\infty.                              \tag{3.7}
\]

In particular \(w_ma_m\to0\).  Counting all cuts amplifies by \(D_m\) and
pays the same factor in local load; choosing one probability root has
intensity one and gives no amplification.  This is a conservation barrier,
not an order descent.

## 4. What role anchoring really lowers

Let \(L\sqcup R=[r]\) be a nontrivial chronological cut.  Put

\[
 A_m=\prod_{i\in L}U^{t_i(m)}f_i,\qquad
 B_m=\prod_{j\in R}U^{t_j(m)}f_j.                    \tag{4.1}
\]

Choose \(p\in L\) and \(q\in R\), and root the two products at their chosen
roles:

\[
 K_{p,q}(m)=
 \int U^{-t_p(m)}A_m\;U^{-t_q(m)}B_m\,d\mu.          \tag{4.2}
\]

### Theorem 4.1 (collision-anchor descent)

Assume mixing of every order at most \(r-1\).  From any pairwise-separated
row one may pass to an ordinary subsequence such that every quantity in
(4.2) has a limit which is a product of means of at most \(r-1\) fixed block
observables.

More explicitly, give role \(i\) the rooted address

\[
 b_i(m)=
 \begin{cases}
 t_i(m)-t_p(m),&i\in L,\\
 t_i(m)-t_q(m),&i\in R.
 \end{cases}                                         \tag{4.3}
\]

After thinning, partition the roles into classes \(C\) so that within each
class all differences \(b_i(m)-b_j(m)\) are fixed integers and between
classes their absolute values tend to infinity.  Since
\(b_p(m)=b_q(m)=0\), there are at most \(r-1\) classes.  If \(i_C\in C\),
put

\[
 F_C=\prod_{i\in C}U^{b_i(m)-b_{i_C}(m)}f_i;         \tag{4.4}
\]

the displayed offsets are fixed on the subsequence.  Then

\[
 K_{p,q}(m)\longrightarrow\prod_C\int F_C\,d\mu.  \tag{4.5}
\]

#### Proof

There are finitely many integer difference sequences.  Thin successively so
that each is either fixed or escapes in absolute value.  Bounded-difference
is an equivalence relation, and another finite thinning makes every internal
offset constant.  Formula (4.2) is exactly
\(\int\prod_CU^{b_{i_C}(m)}F_C\).  The class base addresses are
pairwise separated, and their number is at most \(r-1\), so the ordinary
lower-order mixing hypothesis gives (4.5).  \(\square\)

Equivalently, if

\[
 C_m(k)=\int U^kA_m\,B_m\,d\mu,                      \tag{4.6}
\]

then every collision value \(k=t_q(m)-t_p(m)\), with \(p\in L,q\in R\),
has the lower-order cluster limit (4.5).  The desired top coefficient is
\(C_m(0)\).  Opposite-role anchoring reaches controlled collision values but
does not retain \(C_m(0)\).

## 5. Finite scalar root filters: exact classification

Use the complex Hilbert convention
\(\langle f,g\rangle=\int f\overline g\,d\mu\), linear in the first
variable.  For finite filters \(\alpha,\beta\), set

\[
 P(z)=\sum_s\alpha_sz^s,\qquad Q(z)=\sum_t\beta_tz^t,
 \qquad C_{A,B}(k)=\langle U^kA,B\rangle.             \tag{5.1}
\]

The exact rooted expansion is

\[
 \langle P(U)A,Q(U)B\rangle
   =\sum_kq_kC_{A,B}(k),
 \qquad
 q_k=\sum_{s-t=k}\alpha_s\overline{\beta_t}.         \tag{5.2}
\]

In Laurent notation,

\[
 \sum_kq_kz^k=P(z)Q^\sharp(z),\qquad
 Q^\sharp(z)=\sum_t\overline{\beta_t}z^{-t}.         \tag{5.3}
\]

### Theorem 5.1 (universal same-root extractor)

For \(c\ne0\), the following are equivalent.

1. For every invertible probability-preserving \(T\) and all bounded
   centered \(A,B\), equation (0.1) holds.
2. Equation (0.1) holds for the fair Bernoulli shift and all bounded centered
   \(A,B\).
3. \(q_k=c1_{\{k=0\}}\).
4. There are \(a,b\ne0\) and \(h\in\mathbb Z\) with
   \(P(z)=az^h,Q(z)=bz^h,a\overline b=c\).

The analogous extractor of lag \(\ell\) has
\(P(z)=az^s,Q(z)=bz^t\) with \(s-t=\ell\).  If \(c=0\), the universal
annihilation identity forces \(P=0\) or \(Q=0\); this zero-polynomial case
retains no coefficient.

#### Proof

Only \(2\Rightarrow3\Rightarrow4\) needs proof.  In a fair Bernoulli sign
shift let \(\xi_j\) be the coordinate signs.  Taking
\(A=\xi_0,B=\xi_j\) gives

\[
 C_{A,B}(k)=1_{\{k=j\}}.                              \tag{5.4}
\]

Thus (0.1) for all \(j\) says exactly
\(q_j=c1_{\{j=0\}}\), proving 3.  Hence

\[
 P(z)Q^\sharp(z)=c.                                  \tag{5.5}
\]

For a nonzero finite Laurent polynomial \(R\), let its width be the largest
exponent minus the smallest exponent in its support.  Extreme coefficients
in a product have unique extreme factorizations, so

\[
 \operatorname{width}(RS)=
 \operatorname{width}(R)+\operatorname{width}(S).    \tag{5.6}
\]

The right side of (5.5) has width zero.  Both factors therefore have width
zero, hence are monomials.  The exponent in (5.5) forces the two original
root exponents to agree, and the coefficient identity is
\(a\overline b=c\).  The Laurent ring is an integral domain, which also
handles the stated zero case.  \(\square\)

The real bilinear correlation \(\int P(U)A\,Q(U)B\) has the identical proof
without coefficient conjugation.

### Corollary 5.2 (positive diffuse rooting attenuates the diagonal)

Let \(\alpha,\beta\) be probability weights, finite or countable.  If the two
scalar rooted readers are averaged separately, their same-root coefficient
is

\[
 q_0=\sum_s\alpha_s\beta_s
 \le\min(\|\alpha\|_\infty,\|\beta\|_\infty).        \tag{5.7}
\]

Uniform rooting on \(L\) sites gives \(q_0=1/L\).  Thus diffuse positive
rooting loses the diagonal.  Signed finite filters can cancel, but Theorem
5.1 says exact universal cancellation of every off-diagonal lag again forces
a monomial.

There is one important mechanism outside this scope.  A **shared random
root** \(R\) obeys

\[
 E_R\langle U^RA,U^RB\rangle=\langle A,B\rangle.     \tag{5.8}
\]

This is not the inner product of the two separately averaged scalar readers:
its root kernel is diagonal rather than the rank-one outer-product kernel in
(5.2).  Equivalently, it has a vector-valued fibre representation carrying a
common root index, even though the final bilinear form is scalar after the
root is averaged.  Priority Palm transport in R-650 has exactly this
covariance-preserving form.  Replacing the joint diagonal kernel by two
separate scalar averages returns (5.7), while the shared-root construction
does not by itself produce fixed proper-role observables on the original
system.  Auxiliary orthogonal root labels have the same issue.  Theorem 5.1
is deliberately a classification of finite **separately filtered scalar**
rootings, equivalently rank-one root kernels, and nothing broader.

## 6. Combining collision geometry with filter rigidity

For the moving real cut products (4.1), finite real scalar root filters give

\[
 \int P_m(U)A_m\;Q_m(U)B_m\,d\mu
   =\sum_kq_m(k)C_m(k),                               \tag{6.1}
\]

where now \(q_m(k)=\sum_{s-t=k}\alpha_{m,s}\beta_{m,t}\).  The ordered
geometry supplies lower-order limits at the collision lags
\(t_q(m)-t_p(m)\) by Theorem 4.1.  It supplies no identity expressing
\(C_m(0)\) through those values.

The audit isolates three exact mechanism choices; it does not claim that
these exhaust all row-dependent or jointly coupled filters.

* Root each side at opposite physical roles.  Then every displayed term is
  a collision term and descends, but the top same-root term is absent.
* Spread positive scalar roots and include the same-root term.  Its
  coefficient is attenuated by (5.7), while the total interval load obeys
  Section 3.
* Use signed finite scalar filters to demand exact off-lag cancellation.
  If the demand is universal, Theorem 5.1 collapses the filters to one common
  monomial, which is merely the original moving top correlation in a new
  frame.

A genuine bad off-diagonal row could have special relations among its
\(C_m(k)\).  The theorem does not assume those relations are absent.  The
missing assertion would have to derive them from the same fixed source and
the same infinite row, then pass them to fixed proper-role readers in an
ordinary limit.  That is precisely the origin-sensitive gap.

## 7. Exact parity and literal all-orders-mixing stresses

### 7.1 Abstract pure parity

For \(|\rho|\le1\), let

\[
 \nu_\rho(x_1,\ldots,x_r)
 =2^{-r}\left(1+\rho\prod_{i=1}^rx_i\right),
 \qquad x_i\in\{-1,1\}.                              \tag{7.1}
\]

Every proper marginal is fair product.  At an ordered cut \(j\), put
\(L_j=\prod_{i\le j}x_i\) and \(R_j=\prod_{i>j}x_i\).  Direct Walsh
summation gives

\[
 E(R_j\mid x_1,\ldots,x_j)=\rho L_j,\qquad
 \|E(R_j\mid x_1,\ldots,x_j)\|_2^2=\rho^2.           \tag{7.2}
\]

If the roles occupy a physical shape
\(0=a_1<\cdots<a_r=D\), every one of the \(D\) integer cuts carries this
same selected-role energy.  Their sum is

\[
 D\rho^2.                                             \tag{7.3}
\]

The energy is reused, not spent in orthogonal increments.  Thus a linear
crossing sum by itself gives no contradiction.

### 7.2 Primitive stationary compiler for one arbitrary shape

The preceding stress is not merely an abstract joining table at one finite
stage.  Fix

\[
 A=\{0=a_1<\cdots<a_r=D\},\qquad |\rho|<1.            \tag{7.4}
\]

Let \(E_n\) be iid signs with \(EE_n=\rho\), start with a uniform
\(D\)-block, and recursively append the unique sign satisfying

\[
 \prod_{a\in A}X_{n+a}=E_n.                           \tag{7.5}
\]

Equivalently, from a state \(x_0,\ldots,x_{D-1}\),

\[
 \Pr(X_D=x_D\mid x_0,\ldots,x_{D-1})
 =\frac12\left(1+\rho\prod_{a\in A}x_a\right).       \tag{7.6}
\]

The prefix and suffix \(D\)-block marginals are both uniform because the
Walsh term in (7.6) contains both endpoints \(0,D\).  Every legal de Bruijn
edge has positive probability.  Any state reaches any target state in
exactly \(D\) appends, and the all-plus state has a self-loop.  Hence the
finite state chain is primitive, so its shift is mixing of every finite
order.

Its \((D+1)\)-block law is

\[
 2^{-(D+1)}\left(1+\rho\prod_{a\in A}x_a\right),      \tag{7.7}
\]

and marginalizing unused sites gives exactly (7.1) on \(A\).  Conditional
expectation onto the **full** physical past can only increase the projection
norm in (7.2).  Thus this literal stationary all-orders-mixing compiler has
at least \(D\rho^2\) total prediction energy across the chosen finite
interval.

Hard parity \(|\rho|=1\) is used only as an abstract sharpness test; the
primitive compiler uses \(|\rho|<1\).  The compiler depends on the chosen
finite shape and its memory \(D\).  It is not one fixed process carrying a
persistent nonzero coefficient on an infinite separated row, and hence is
not a counterexample to Rokhlin's problem.  Sorting an arbitrary signed or
interlaced tuple and applying a common translation gives (7.4), so the stress
is not restricted to originally positive role times.

## 8. General joining failure versus off-diagonal failure

The distinctions are exact.

1. The hard or soft law (7.1) disproves any lemma about arbitrary
   proper-product joinings which claims that ordered cuts force the top
   coefficient to vanish.  It says nothing about infinite off-diagonal
   provenance.
2. The process (7.5) shows that stationarity, literal powers of one
   all-orders-mixing shift, every common translate of one finite shape, and
   an arbitrarily long finite prediction corridor still do not force a
   lower-order coefficient.  The process is allowed to change with the
   shape.
3. R-667's Bernoulli construction realizes every fixed finite catalogue with
   fixed role readers, and R-419's regenerative construction realizes one
   infinite catalogue in one all-orders-mixing process with coefficients
   tending to zero.  Neither realizes the forbidden persistent infinite row.
4. Therefore failure of a general joining lemma or a finite compiler lemma
   is not failure of a possible theorem for genuine off-diagonal limits.  A
   successful theorem must use cross-stage consistency of one fixed source;
   no such descent is asserted here.

## 9. Exact gap strength and the all-order audit

A mechanism-specific closing lemma would have to start with the data in
(1.4), choose a chronological cut, and produce fixed bounded observables
\(h_1,\ldots,h_s\) with \(2\le s<r\) and an ordinary signed
pairwise-separated row \(u_1(k),\ldots,u_s(k)\) such that

\[
 \limsup_k\left|
 \int\prod_{j=1}^sU^{u_j(k)}h_j\,d\mu
 -\prod_{j=1}^s\int h_j\,d\mu
 \right|>0.                                          \tag{9.1}
\]

For the root-filter route, (9.1) would have to arise from a row-specific
control of the off-lag profile in (6.1), plus a fixed-reader compactness or
role-deletion statement.  Theorem 5.1 shows that a universal exact finite
filter identity cannot supply it.  R-650 shows that retaining a shared root
tag leaves a full-context bouquet.  The positive load ledger shows that
counting all interval cuts does not create free amplification.

If an independently proved lemma yielded (9.1), the standard all-order
induction would be:

1. take the least failed finite order \(r\ge3\);
2. center the fixed witnesses, using all smaller ordinary mixing orders to
   remove every proper term;
3. sort one arbitrary signed bad row by a fixed permutation subsequence;
4. apply the closing lemma to obtain (9.1);
5. contradict mixing of order \(s<r\);
6. conclude the centered order-\(r\) limit, expand indicators into means plus
   centered parts, and obtain the order-\(r\) set identity;
7. repeat for each finite \(r\).

Step 4 is not proved.  Consequently no set-extension or all-\(r\) conclusion
is claimed.  Every actual convergence in this report is an ordinary
subsequence limit; the expectations in mass transport are exact stationary
identities, not substitutes for ordinary mixing limits.

## 10. Overlap ledger

| Earlier entry | Exact overlap | What is distinct in R-678 |
|---|---|---|
| R-015 | Endpoint/future-tail information and zero-entropy localization | No novelty claimed for Section 2; R-678 instead classifies scalar root erasure and interval edge load. |
| R-024 | Finite-process realizations and the infinite coherence wall | The primitive compiler is a stress only; no nested construction is claimed. |
| R-025 | Cross-alignment cluster counts and the failure of Gram descent | Theorem 4.1 is a specialized fully rooted collision limit; it is not counted as the main new result. |
| R-419 | Ordered cumulants, largest-gap nonuniformity, parity, and regenerative stresses | R-678 does not claim an interval-cumulant inequality; it treats translation-root convolution and edge flux. |
| R-577 | Exact information at every ordered cut, alpha obstruction, deterministic-tail replacement, and the arbitrary-shape primitive recurrence | Sections 2 and 7 deliberately re-audit those boundaries in L2/current language.  The Laurent-unit scalar-filter classification is not in R-577. |
| R-624 | Finite-name tails, causal relays, and diffuse moving mergers | The corridor tail conclusion is weaker than R-624's full localization/relay package and is not claimed new. |
| R-650 | Priority/Palm mass conservation with a shared root tag and full-context difference bouquet | R-678 gives the line-edge divergence/current/load formula and classifies what happens after separate finite scalar tag erasure. |
| R-667 | Extreme private vertices and the \(\mathbb F _2\) Laurent-domain no-finite-XOR-cycle theorem | R-678 uses units of \(\mathbb C[z,z^{-1}]\) to classify universal bilinear diagonal extractors; it neither multiplies parity constraints nor claims a finite translate cycle. |
| R-640 | Independent role tags, bounded-difference cluster factorization, and Laurent charge filters | Theorem 4.1 is the forced-anchor corollary of R-640's general cluster lemma (with at most \(r-1\) classes), not a new factorization theorem.  Theorem 5.1 instead classifies rank-one separately filtered complex scalar readers. |
| R-674 | Matrix clocks and typed collision encodings | Matrix/vector rootings lie outside Theorem 5.1 and retain the registered provenance problem. |

Accordingly, the exact new contribution is narrow: the finite scalar
root-filter classification together with its one-dimensional crossing-load
ledger.  It rules out a mechanism family, not the conjecture.

## 11. Executable audit

`verify_r678_ordered_gap_transport.py` checks with exact rational arithmetic:

* every proper marginal and every ordered-cut current of pure parity;
* the \(D\rho^2\) physical crossing-energy identity;
* stationarity, positivity, primitivity, and selected marginal of the binary
  arbitrary-shape compiler;
* finite mass conservation, discrete divergence, mean current, and unsigned
  crossing load;
* exhaustive small-filter Laurent-unit rigidity, positive-root attenuation,
  and Bernoulli delta-profile separation;
* a nontrivial collision-anchor cluster example; and
* signed/interlaced sorting with diverging adjacent gaps.

The checker passes both direct execution and `python3 -m py_compile`.
Its SHA-256 is

```text
bfd22ba92dd16f8a0a8c131ef40b4fb41aad302e4185ca79b0b87a27c4f24e3b
```

The report's own hash is supplied after file freeze in the handoff, since a
file cannot contain its own SHA-256 without changing it.
