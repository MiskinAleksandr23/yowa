# R-660: synchronizing predictive automata and regenerative bridge rank

## Exact verdict

**The unrestricted Rokhlin multiple-mixing assertion is not proved here.**
The selected underexplored mechanism is coupling from the past for a fixed
finite predictive automaton (equivalently, Nummelin regeneration at a fixed
physical cut).  It gives a completely quantified least-order descent for
every system whose relevant finite name has one fixed finite Markov
presentation.  The proof is rate-free, works for arbitrary signed rows, and
works for every fixed finite arity.

The attempted extension from qualitative twofold mixing to a moving
row-dependent automaton is false.  There are three exact finite obstructions.

1. Two-state primitive chains can have their reset mass tend to zero while a
   correlation at a simultaneously growing lag tends to one.
2. For every finite signed shape and every soft or hard parity parameter,
   there is an explicit stationary sparse-parity recurrence having all proper
   shape marginals product and the prescribed top moment.  At the soft
   endpoint it is a primitive finite-memory Markov shift, but its exact
   `D`-step regeneration aperture is
   \((1-|\rho|)^D\), where `D` is the shape diameter.
3. Inside one fixed Bernoulli shift, a moving two-atom partition and its
   translate at the row's gap have the exact nonzero residual `1/16`.

The material pivot is a **localized finite regenerative bridge certificate**.
It asks only that the one top pairing, rather than either coalition in norm,
factor through a bounded finite sum of pair matrices of one fixed partition
of the original system.  Such a certificate contradicts twofold mixing and
is produced exactly by every fixed finite Markov presentation.  No argument
below produces it for an arbitrary mixing automorphism.  Producing it for
every least bad row is the unresolved one-`T` step.

An entropy audit is decisive: a nontrivial finite name with a genuine global
reset/absolute-regularity tail has positive entropy (indeed the usual
weak-Bernoulli conclusion), whereas the least-row detector after Pinsker
localization has entropy zero.  The fixed-Markov and CFTP theorems therefore
close only the positive-entropy branch.  The pairing-only bridge pivot is the
only part of this family that does not itself force positive entropy.

Representative finite instances of the algebraic identities in Sections
4--8 are checked by `verify_r660_independent_mechanism.py` using exact rational
arithmetic.  The checker does not claim to machine-prove the measure-theoretic
coupling, Pinsker, or all-`r` quantifiers; those proofs are given in the text.

## 1. Choice of family and scope

The operation investigated here is not another joining classification,
spectral square, entropy budget, or coproduct identity.  It is the following
probabilistic/automata operation:

> insert a genuine state-independent reset between two chronologically
> separated readers, then use the reset to cut the joint law into a product.

The registry already contains canonical finite-memory completions and their
moving spectral/metastable modes.  Those completions are used below only as
adversarial tests.  The proposed invariant is different: the maximal common
row mass of a predictive transition (a coupling-from-the-past reset), and its
pairing-only finite bridge expansion.  No eigenmode, entropy rate, or static
Markov approximation is used in the positive descent.

For a fixed finite automaton, qualitative twofold mixing makes such a reset
available with some positive, possibly immeasurably small, probability.  No
mixing rate is needed, because every gap in the row tends to infinity.  The
central provenance question is whether the state, transition rule, and reset
law are fixed objects inside the one original `T`, or are rebuilt after the
row index is known.  Only the former is licensed.

The mechanism naturally has three levels.

* A global absolute-regularity or regeneration hypothesis immediately gives
  all finite mixing orders.
* A fixed finite Markov presentation gives that hypothesis and, more
  sharply, gives an explicit finite-state pair coefficient witnessing any
  alleged least-order defect.
* Global regeneration is impossible on the zero-entropy stress.  The viable
  remnant is therefore a localized, pairing-only finite bridge certificate.

The last item is strictly weaker than approximating a moving proper coalition
in `L2`: only its scalar pairing with the complementary coalition is retained.

## 2. Least failed order and signed-row normalization

Write `Mix(r)` for the assertion that for every bounded
\(f_0,\ldots,f_{r-1}\) and every integer array
\((n_{m,0},\ldots,n_{m,r-1})\) satisfying

\[
 d_m:=\min_{i\ne j}|n_{m,i}-n_{m,j}|\longrightarrow\infty,
\]

one has

\[
 \int\prod_{i<r}T^{n_{m,i}}f_i\,d\mu
 \longrightarrow \prod_{i<r}\int f_i\,d\mu.                 \tag{2.1}
\]

Here and below `T^n f=f\circ T^n`; changing this convention only reverses all
times.

Assume that `r>=3` is the least failed order.  From a failure for events
\(A_i\), put \(f_i=1_{A_i}-\mu(A_i)\).  Expanding the uncentered moment gives

\[
 \int\prod_i(\mu(A_i)+T^{n_{m,i}}f_i)\,d\mu-
 \prod_i\mu(A_i)
 =\sum_{\varnothing\ne S\subseteq[r]}
  \left(\prod_{i\notin S}\mu(A_i)\right)
  \int\prod_{i\in S}T^{n_{m,i}}f_i\,d\mu.                  \tag{2.2}
\]

Every proper term tends to zero by minimality and separation.  After a
subsequence there are fixed centered real readers with
\(\|f_i\|_\infty\le1\), a number \(\rho>0\), and a row such that

\[
 \left|\int\prod_{i<r}T^{n_{m,i}}f_i\,d\mu\right|\ge\rho
 \quad\hbox{for every }m.                                  \tag{2.3}
\]

There are only `r!` chronological orders.  Pass to a subsequence on which the
order is fixed, permute the fixed readers once, and translate the whole tuple
by its minimum.  Invariance of `mu` turns the row into

\[
 0=t_{m,0}<t_{m,1}<\cdots<t_{m,r-1},\qquad
 g_{m,j}:=t_{m,j}-t_{m,j-1}\longrightarrow\infty.           \tag{2.4}
\]

This loses nothing about negative original times.  Conversely, every result
proved for (2.4) applies to arbitrary signed rows by this finite-subsequence
argument.  Notice also that the finite partition generated by the sets
\(A_i\) makes every \(f_i\) a fixed one-site reader.  A global finite
generator is not being assumed.

## 3. Absolute regularity gives a rate-free all-`r` theorem

For two countably generated sigma-fields \(\mathcal A,\mathcal B\), use the
standard absolute-regularity coefficient

\[
 \beta(\mathcal A,\mathcal B)
 :=\frac12\sup_{(A_i),(B_j)}
   \sum_{i,j}|\mu(A_i\cap B_j)-\mu(A_i)\mu(B_j)|,            \tag{3.1}
\]

where the supremum is over finite measurable partitions in the two
sigma-fields.  For a stationary name \(Y=(Y_n)_{n\in\mathbb Z}\), set

\[
 \beta_Y(q)=\beta\bigl(\sigma(Y_n:n\le0),
                         \sigma(Y_n:n\ge q)\bigr).          \tag{3.2}
\]

This must not be confused with the ergodic-theory hypothesis called
twofold mixing here.  Twofold mixing fixes two events first and then sends
their scalar gap to infinity.  The beta coefficient takes, at each gap, a
supremum over whole half-line partitions which may change with that gap.
Thus \(\beta_Y(q)\to0\) is a genuinely uniform strengthening, not a
rephrasing of the target hypothesis.

### Lemma 3.1 (multi-block decoupling)

Let finite intervals \(I_0<\cdots<I_{r-1}\) have consecutive separations
\(q_j=\min I_j-\max I_{j-1}\).  If \(F_i\) is measurable with respect to the
name on \(I_i\), then

\[
 \left|E\prod_{i<r}F_i-\prod_{i<r}EF_i\right|
 \le 2\left(\prod_{i<r}\|F_i\|_\infty\right)
       \sum_{j=1}^{r-1}\beta_Y(q_j).                        \tag{3.3}
\]

**Proof.**  Decouple the last block from the union of the preceding blocks.
The dual characterization of total variation gives an error at most
\(2\beta_Y(q_{r-1})\prod_i\|F_i\|_\infty\).  Repeat on the first
`r-1` blocks.  There are exactly `r-1` cuts.  No supremum over `r` and no
mixing rate is used.  \(\square\)

### Corollary 3.2

If \(\beta_Y(q)\to0\), then the shift on the factor generated by `Y` is
mixing of every fixed finite order along every arbitrary signed,
pairwise-separated row.

For readers supported on a fixed window of radius `L`, replace `q_j` in
(3.3) by `q_j-2L`.  This still tends to infinity.  Thus finite-window
recodings, inverse-time readers, and negative original times cause no
additional issue.

The quantifiers are important: for every fixed `r`, the sum has `r-1` terms.
Nothing here asserts a bound uniform when `r=r_m` grows.

## 4. Fixed finite Markov presentations give exact order descent

Let \(S_n=C\circ T^n\) be a fixed finite-state stationary Markov name inside
the original system, with state set \(E=\{1,\ldots,N\}\), stationary law
\(\pi\), and transition matrix `Q`.  Zero-mass states are removed.  Suppose
the relevant readers are state functions \(h_i(S_n)\).  A fixed finite-order
Markov presentation is included by replacing the state with one fixed block.
Likewise, one-site hidden emissions can be integrated into the functions
\(h_i\).

Removing zero stationary atoms is harmless and necessary for the quantitative
descent.  If \(\pi_b=0\), stationarity gives
\(0=\sum_a\pi_aQ(a,b)\), so no positive-mass state enters `b`; the positive
support is closed.  No positivity of the one-step transitions on that support
is assumed.  Forbidden transitions may persist for small powers.

Put \(D_h=\operatorname{diag}(h(1),\ldots,h(N))\) and
\(\Pi={\bf1}\pi\).  For ordered times with gaps `g_j`, the one-`T` Markov
identity is

\[
 E\prod_{i<r}h_i(S_{t_i})
 =\pi D_{h_0}Q^{g_1}D_{h_1}\cdots
       Q^{g_{r-1}}D_{h_{r-1}}{\bf1}.                        \tag{4.1}
\]

Replacing every \(Q^{g_j}\) by `Pi` gives \(\prod_i\pi(h_i)\).

Define

\[
 \delta_Q(q):=\max_{a\in E}\|Q^q(a,\cdot)-\pi\|_{TV}.      \tag{4.2}
\]

### Lemma 4.1 (finite-state telescoping bound)

For every `r>=2`, every bounded state readers, and every ordered tuple,

\[
 \left|E\prod_{i<r}h_i(S_{t_i})-\prod_{i<r}\pi(h_i)\right|
 \le2\left(\prod_{i<r}\|h_i\|_\infty\right)
       \sum_{j=1}^{r-1}\delta_Q(g_j).                       \tag{4.3}
\]

**Proof.**  Telescope (4.1) by replacing its transition powers one at a
time.  Positivity makes every intervening `Q` and `Pi` a contraction on
`L-infinity`, and

\[
 \|(Q^q-\Pi)v\|_\infty
 \le2\delta_Q(q)\|v\|_\infty.                              \tag{4.4}
\]

The `j`th telescoping term therefore has the asserted bound.  \(\square\)

This is already a least-order descent, rather than merely a decay estimate.
Let \(M=\prod_i\|h_i\|_\infty\) and
\(\pi_*=\min_a\pi_a\).  If the left side of (4.3) is at least `rho`, then
for some cut `j`, state `a`, and state `b`,

\[
 |\mu(S_0=a,S_{g_j}=b)-\pi_a\pi_b|
 \ge \frac{\pi_*\rho}{M N(r-1)}.                            \tag{4.5}
\]

Indeed, some \(\delta_Q(g_j)\ge\rho/[2M(r-1)]\); one row then has
`l1` deviation at least \(\rho/[M(r-1)]\), and one of its `N` entries has
the stated size after multiplication by \(\pi_a\).  Along a bad row, finite
pigeonhole fixes `j,a,b` on a subsequence.  Since \(g_{m,j}\to\infty\),
(4.5) contradicts twofold mixing of the original `T` on the two fixed atoms
of `C`.

### Theorem 4.2 (fixed-presentation closure)

If, for every finite collection of readers under consideration, there is one
fixed finite Markov state partition of the same system containing those
readers, then twofold mixing implies `Mix(r)` for every fixed finite `r`, for
arbitrary signed pairwise-separated rows.

The word **fixed** means fixed before the row index `m` and before its gaps
are inspected.

### Nummelin form, with no spectral input

For a stochastic matrix define its `k`-step common row mass

\[
 \alpha_k(Q):=\sum_b\min_a Q^k(a,b).                        \tag{4.6}
\]

If \(\alpha_k>0\), then

\[
 Q^k(a,\cdot)=\alpha_k\nu(\cdot)
              +(1-\alpha_k)R_a(\cdot)                      \tag{4.7}
\]

for one state-independent reset law `nu`.  Coupling all starting states by
the same reset coins gives

\[
 \delta_Q(q)\le(1-\alpha_k)^{\lfloor q/k\rfloor}.           \tag{4.8}
\]

If the state name is a factor of a twofold-mixing `T`, then
\(Q^q(a,b)\to\pi_b\) for every `a,b`; finiteness gives
\(\alpha_k>0\) for some fixed `k`.  Thus (4.7), not an eigenvalue estimate,
is the concrete regeneration cut behind Theorem 4.2.

More quantitatively, let

\[
 \epsilon_C(q)=\max_{a,b}
 |\mu(C_a\cap T^{-q}C_b)-\pi_a\pi_b|,
 \qquad \pi_*=\min_a\pi_a.                                 \tag{4.9}
\]

For the Markov state partition,

\[
 \alpha_q(Q)
 \ge \sum_b\max\{0,\pi_b-\epsilon_C(q)/\pi_*\}
 \ge 1-N\epsilon_C(q)/\pi_*.                              \tag{4.10}
\]

Indeed \(Q^q(a,b)\ge\pi_b-\epsilon_C(q)/\pi_a\).  Hence
twofold mixing makes \(\alpha_q(Q)\to1\), and in particular makes every
formerly forbidden transition positive for all sufficiently large `q`.
The stationary atom floor is fixed here; allowing it or the partition to
move destroys this ratio estimate.

### Variable-length contexts and coupling from the past

The same operation extends beyond a fixed-order Markov name.  Let `A` be a
finite alphabet and let
\(K(x_{-\infty}^{-1},a)\) be a regular one-step conditional kernel for a
stationary `A`-name, with stationary past marginal `nu`.  If `x` is a past
and `c` is a symbol, write `xc` for the updated past

\[
 (xc)_{-1}=c,\qquad (xc)_j=x_{j+1}\quad(j\le-2).
\]

Fix a measurable set `H` of pasts such that

\[
 \nu(H)=1,
 \qquad x\in H\ \hbox{and}\ K(x,c)>0\quad\Longrightarrow\quad xc\in H.
                                                                    \tag{4.11}
\]

Thus `H` is not merely conull: it is forward admissible for the chosen
version of the kernel.  For `k>=0`, define the common-next-symbol coefficient
by the **ordinary** infimum

\[
 a_k:=\inf\left\{
       \sum_{c\in A}\min\{K(x,c),K(y,c)\}:
       x,y\in H,\ x_{-k}^{-1}=y_{-k}^{-1}\right\}.        \tag{4.11a}
\]

For `k=0` the suffix condition is vacuous.  The sequence is nondecreasing
and at most one.  It measures, uniformly on the forward-stable set `H`, how
likely two copies with a common suffix of length `k` can append the same next
symbol.

### Lemma 4.3 (summable-context perfect coupling)

If

\[
 p_{\mathrm{sync}}:=\prod_{k=0}^{\infty}a_k>0,             \tag{4.12}
\]

then there is a deterministic sequence \(q(n)\downarrow0\) such that futures
started from any two pasts `x,y in H` admit a coupling which agrees forever
after a random time `tau` satisfying

\[
 \sup_{x,y\in H}P_{x,y}(\tau>n)\le q(n).                  \tag{4.13}
\]

Consequently \(\beta_Y(n)\le q(n)\), and Lemma 3.1 gives all finite mixing
orders along arbitrary signed separated rows.

**Proof.**  Couple the next symbols maximally.  Every symbol realized in
either marginal has positive probability under that marginal kernel, so
(4.11) keeps both updated pasts in `H`.  The ordinary lower bounds (4.11a)
are therefore legal after every update, including along probability-zero
individual pasts inside `H`.

Drive a comparison counter by iid uniforms, incrementing from `k` when
\(U\le a_k\) and resetting to zero otherwise.  If the comparison counter is
`k`, the actual copies share at least their last `k` symbols; the maximal
coupling can be realized with the same uniform so that every comparison
increment forces the next symbols to match.  Starting from zero, the chance
that the comparison counter never resets is at least the product (4.12).
After each failed finite run, fresh uniforms start another trial.  Hence the
probability that the first `M` trials all fail is at most
\((1-p_{\mathrm{sync}})^M\), and the comparison counter has only finitely
many resets almost surely.  Let `q(n)` be the probability that its last reset
is at or after `n`.  Then \(q(n)\downarrow0\), independently of `x,y in H`,
and once that last reset has passed the two complete futures coincide.  This
proves (4.13).

For completeness, let \(P_x^{(n)}\) be the conditional law of the future
from time `n` onward given past `x`.  The coupling just built gives
\(\|P_x^{(n)}-P_y^{(n)}\|_{TV}\le q(n)\) for every `x,y in H`.  Since the
stationary future law is the mixture \(\int_H P_y^{(n)}\,d\nu(y)\), convexity
and then integration in `x` give \(\beta_Y(n)\le q(n)\).  \(\square\)

The full-set qualification cannot be replaced by an essential infimum plus
a claim uniform over topological support.  In the iid fair binary process,
let `z` be the all-zero past and modify a regular version only at `z` by

\[
 K(z,0)=1,\qquad K(z,1)=0,                                \tag{4.13a}
\]

leaving the fair kernel everywhere else.  The point `z` has past measure
zero but lies in the topological support.  Every essential-infimum
coefficient would still equal one, while a future started from `z` is
identically zero and cannot eventually couple to a typical iid future.  By
contrast, the set of pasts containing infinitely many ones is conull,
forward admissible, excludes `z`, and has ordinary coefficients \(a_k=1\).
Thus the old essential-infimum/“supported pasts” uniform formulation is
false.  This null-modified iid example is exactly why Lemma 4.3 is formulated
on `H`.

For a `D`-step kernel, \(a_k=1\) for `k>=D`; hence (4.12) is a finite product.
For the sparse recurrence of Section 6,

\[
 a_0=\cdots=a_{D-1}=1-|\rho|,\qquad a_k=1\ (k\ge D),
 \qquad p_{\mathrm{sync}}=(1-|\rho|)^D.                    \tag{4.14}
\]

The oldest tap can toggle the predictor whenever fewer than `D` past symbols
agree, proving the first equality; after `D` agreements the kernels are
identical.  In the soft case choose `H` to be the whole past space; at a
hard endpoint choose the compatible deterministic subshift.  These sets are
conull and forward admissible, and (4.14) is the exact ordinary infimum in
either case.  Thus the variable-context perfect-simulation calculation
recovers the exact finite-state aperture (6.5), rather than improving it.
Merely knowing \(a_k\to1\) is insufficient for this route: the infinite
product can still be zero, since

\[
 \prod_{k=0}^{n}\frac{k+1}{k+2}=\frac1{n+2}\longrightarrow0. \tag{4.15}
\]

A span-uniform lower bound for (4.12), or a different finite bridge which
avoids complete synchronization, is the missing input.

Lemma 4.3 is sufficient, not necessary.  A finite Markov chain can have
`a_0=0` because of forbidden one-symbol transitions and still have a positive
multi-step Nummelin mass.  In that case one applies (4.7) to a fixed block
power.  Thus no one-step non-nullness assumption has been smuggled into
Theorem 4.2.

### Factor versus predictive approximation

The state partition in (4.1) is a measurable partition of the original
system and its transition powers are literal scalar powers of the same `T`.
This is why (4.5) is a legal twofold coefficient.

A finite predictive approximation is different.  A separately constructed
chain may match one finite row law exactly or in total variation, but its
state atoms are not events in the original system and its `Q^q` is not the
pair matrix of a fixed physical partition.  There is then no legal use of
twofold mixing in (4.5).  If one fixed physical Markov factor approximates
the actual `r`-role law with total-variation error \(\eta_m\to0\), (4.3)
acquires the safe additional defect error

\[
 2(r+1)\eta_m\prod_i\|h_i\|_\infty.                        \tag{4.15a}
\]

Indeed the joint product moment changes by at most `2 eta_m` times the norm
product, while telescoping the product of the `r` one-role means costs at most
another `2r eta_m` times that product.  If all one-role marginals agree
exactly, the latter term is zero and the sharper constant is
\(2\eta_m\prod_i\|h_i\|_\infty\).

The marginal qualification is necessary.  For `r=3`, let

\[
 P=\delta_{(1,1,1)},\qquad
 Q=\tfrac9{10}\delta_{(1,1,1)}+\tfrac1{10}\delta_{(-1,-1,-1)}. \tag{4.15b}
\]

Then \(\|P-Q\|_{TV}=1/10\), but for the coordinate sign readers the defect
\(E[X_1X_2X_3]-\prod_iE[X_i]\) changes from zero to
\(36/125>1/5=2\|P-Q\|_{TV}\).  Finally, the approximation statement still
fails if the factor, state map, or transition kernel is rebuilt with `m`.

### Entropy scope after the Pinsker reduction

The global reset theorems above do not reach the zero-entropy core of the
Rokhlin problem.

### Proposition 4.4 (zero entropy excludes nontrivial global reset)

Let `Y` be a nontrivial finite-alphabet factor name of a mixing automorphism.
If \(h(Y)=0\), then

\[
 \beta_Y(q)=1\qquad\text{for every }q.                     \tag{4.16}
\]

Consequently a nontrivial finite name with \(\beta_Y(q)\to0\) (the hypothesis
of Corollary 3.2), or satisfying Lemma 4.3, has positive entropy.  In fact it
is a weak-Bernoulli name; the standard
finite-alphabet weak-Bernoulli criterion makes its generated factor
Bernoulli.  A nontrivial mixing finite-state Markov name has the exact entropy

\[
 h(S)=\sum_a\pi_a H(Q(a,\cdot))>0.                          \tag{4.17}
\]

**Proof.**  Entropy zero gives

\[
 H(Y_0\mid Y_{-1},Y_{-2},\ldots)=
 H(Y_0\mid Y_1,Y_2,\ldots)=0.                              \tag{4.18}
\]

Iterating the two deterministic reconstructions shows that every remote past
and every remote future half-line generates the whole name factor.  A
nontrivial factor of a mixing automorphism is nonatomic.  The beta coefficient
of the full nonatomic sigma-field with itself is one, proving (4.16).  If a
finite Markov name had entropy zero, every positive-mass row of `Q` would be
deterministic.  Its finite stationary support would be a union of cycles; a
mixing such chain has only one state.  This proves (4.17).  \(\square\)

After the legitimate relative-Pinsker reduction of a least bad row, its
detecting finite name lies in a zero-entropy factor.  Proposition 4.4 says
that this name cannot have global absolute regularity, a nontrivial finite
Markov presentation inside that factor, or the CFTP property (4.12).  Nor can
one hide it as a nontrivial zero-entropy factor of a mixing finite-state
Markov extension: finite mixing Markov shifts are Bernoulli and have trivial
Pinsker factor.  Thus Theorem 4.2 and Lemma 4.3 describe the already
positive-entropy/relative-K branch, not the open core.

The FRBC pivot in Section 8 is deliberately entropy-neutral.  Its fixed
partition `C` need not contain, generate, predict, or screen either coalition;
only the scalar top pairing must have the bounded expansion (8.3).  Hence an
FRBC would not by itself insert a positive-entropy factor into the Pinsker
system.

## 5. Static proper-product parity and its exact cut aperture

For any `r>=3` and \(|\rho|\le1\), define a law on signs by

\[
 \lambda_\rho(z_0,\ldots,z_{r-1})
 =2^{-r}\left(1+\rho\prod_{i<r}z_i\right),
 \qquad z_i\in\{-1,1\}.                                   \tag{5.1}
\]

Then

\[
 E_{\lambda_\rho}\prod_{i<r}z_i=\rho,                     \tag{5.2}
\]

and every proper marginal is the fair product law.  This is the exact hard
parity model at \(|\rho|=1\) and the exact soft parity model for
\(0<|\rho|<1\).

Proper-product marginal data do **not** say that complementary coalitions are
independent.  Across a cut of sizes `j` and `r-j`, let `A` and `B` denote the
two sign vectors.  The maximal state-independent common mass of the channel
`A -> B` is

\[
 \begin{aligned}
 \kappa_j
 &=\sum_b\min_a\lambda_\rho(B=b\mid A=a)\\
 &=\sum_b2^{-(r-j)}(1-|\rho|)
 =1-|\rho|.                                                 \tag{5.3}
 \end{aligned}
\]

Thus hard parity has no regenerative component, while soft parity has
exactly `1-|rho|` common mass at each complementary cut.  Reusing independent
soft cuts multiplies, rather than improves, this common mass.  This is why a
static proper-product joining is not a substitute for a fixed physical reset
field.

Equation (5.1) is an arbitrary finite joining until scalar orbit provenance
is supplied.  The next section shows that even graph realization at one
finite shape is not enough.

## 6. Exact primitive realization of every finite signed shape

Fix an arbitrary distinct finite shape.  Translate and order it as

\[
 0=s_0<s_1<\cdots<s_{r-2}<s_{r-1}=D.                        \tag{6.1}
\]

On \(\mathbb F_2^D\), let one Markov step shift the register left and append

\[
 X_{n+D}=E_n+\sum_{i=0}^{r-2}X_{n+s_i}\pmod2,               \tag{6.2}
\]

where \(E_n\) are independent with \(P(E_n=1)=\varepsilon\).
Equivalently, from state \(x=(x_0,\ldots,x_{D-1})\), the two possible next
states are

\[
 (x_1,\ldots,x_{D-1},\sum_i x_{s_i})
 \quad\hbox{and}\quad
 (x_1,\ldots,x_{D-1},1+\sum_i x_{s_i}),                     \tag{6.3}
\]

with probabilities \(1-\varepsilon\) and \(\varepsilon\).

### Lemma 6.1 (stationarity and primitivity)

The uniform law on \(\mathbb F_2^D\) is stationary.  If
\(0<\varepsilon<1\), the `D`-step transition matrix is strictly positive, so
the two-sided Markov shift is invertible and mixing (indeed it is mixing of
every finite order).  If \(\varepsilon\in\{0,1\}\), the transition is a
permutation and the nontrivial uniform system is not mixing.

**Proof.**  The tap `s_0=0` makes each deterministic update in (6.3) a
bijection, so the transition is a convex combination of two permutation
matrices and is doubly stochastic.  In `D` steps, prescribe the `D` appended
bits arbitrarily.  At each step exactly one choice of `E_n` gives the desired
bit; when both noise values have positive probability, every target state is
reached from every initial state.  \(\square\)

The entropy rate of this state chain, and of its generating coordinate name,
is exactly the binary entropy \(H_2(\varepsilon)\): from every register the
two displayed successors are distinct and have probabilities
\(\varepsilon,1-\varepsilon\).  It is positive at every soft endpoint and
zero at the two nonmixing hard endpoints.  Thus the primitive completion is
an exact finite stress, not a zero-entropy model for the Pinsker-localized
source.

### Lemma 6.2 (exact selected law)

With \(Z_n=(-1)^{X_n}\),

\[
 E\prod_{i=0}^{r-1}Z_{s_i}=1-2\varepsilon,                  \tag{6.4}
\]

and every proper subfamily of
\((Z_{s_0},\ldots,Z_{s_{r-1}})\) is independent and fair.

**Proof.**  Under the uniform stationary register, the tapped input bits are
independent and fair.  Equation (6.2) gives (6.4).  If the output bit is
omitted, the assertion is immediate.  If an input bit is omitted, that fair
bit one-time-pads the output, independently of all retained bits.  \(\square\)

Taking \(\varepsilon=(1-\rho)/2\) realizes (5.1) exactly at the orbit times
(6.1), for every sign of `rho`.  Hence all of the following are insufficient
to distinguish a hypothetical bad cluster from a benign process:

* every proper marginal is product;
* the full soft or hard parity table is known;
* the table occurs at literal powers of one invertible transformation;
* the realizing process has finite memory; and
* at the soft endpoint the realizing process is primitive and all-orders
  mixing.

What is missing is one fixed process realizing an infinite escaping row with
one fixed reader.

### Lemma 6.3 (exact regeneration aperture)

For the transition in (6.2), the maximal `D`-step common row mass is

\[
 \alpha_D
 =\sum_y\min_x P^D(x,y)
 =\bigl(2\min(\varepsilon,1-\varepsilon)\bigr)^D
 =(1-|\rho|)^D.                                             \tag{6.5}
\]

**Proof.**  For fixed initial and final registers there is exactly one
length-`D` noise word.  For a fixed final register, as the initial register
ranges over \(\mathbb F_2^D\), those noise words range bijectively over
\(\mathbb F_2^D\): the map from the noise word to the `D` appended bits is
triangular with diagonal one, and the zero-noise state update is invertible.
The least path probability is therefore
\(\min(\varepsilon,1-\varepsilon)^D\) for each of the `2^D` final states.
Summing gives (6.5).  \(\square\)

For a fixed `D`, (4.8) eventually kills every separated row.  Across a
superlacunary sequence of prescribed shapes, however, the separately built
state spaces have size \(2^{D_m}\), their block length is `D_m`, and their
reset mass is \((1-|\rho|)^{D_m}\).  The all-order mixing threshold can
therefore escape arbitrarily faster than the prescribed row.  This remains
true after starting from signed and interlaced tuples, because (6.1) is just
their invariant chronological normalization.

## 7. Exact failure of moving-primitivity and global regeneration

### 7.1 Two states already defeat uniformity

Let

\[
 Q_\delta=\begin{pmatrix}1-\delta&\delta\\
                          \delta&1-\delta\end{pmatrix},
 \qquad0<\delta\le\tfrac12.                                \tag{7.1}
\]

It is primitive, has only two states, has a one-step common mass
\(\alpha_1=2\delta\), and for the sign state

\[
 E[Z_0Z_n]=(1-2\delta)^n.                                   \tag{7.2}
\]

Its entropy rate is \(H_2(\delta)>0\).  Hence this family tests uniformity of
the reset estimate, not the zero-entropy core.

Taking \(\delta_m=n_m^{-2}\) gives

\[
 (1-2/n_m^2)^{n_m}\ge1-2/n_m\longrightarrow1.              \tag{7.3}
\]

Thus “bounded state number”, “primitive”, and even “a reset is available in
one step” do not provide a row-uniform estimate when the kernel is allowed to
depend on `m`.  For each fixed `delta`, of course, (7.2) tends to zero.  The
countermodel fails precisely the one-`T` provenance requirement.

### 7.2 One fixed Bernoulli `T` still permits moving two-atom escape

Even keeping the automorphism fixed does not make mixing uniform over a
row-dependent state partition.  Let \((X_n)\) be iid fair bits and, for an
arbitrary \(g_m\to\infty\), define the moving two-atom event

\[
 C_m=\{X_0=1\ \hbox{or}\ X_{g_m}=1\}.                       \tag{7.4}
\]

Then

\[
 \mu(C_m)=\frac34,\qquad
 \mu(C_m\cap T^{-g_m}C_m)=\frac58,\qquad
 \mu(C_m\cap T^{-g_m}C_m)-\mu(C_m)^2=\frac1{16}.           \tag{7.5}
\]

The two events share the bit at `g_m`.  This is an exact countermodel inside
one Bernoulli automorphism with a uniformly two-atom state space.  It violates
only the requirement that the physical partition be fixed before `m`.
Consequently, bounded state cardinality in (8.3) cannot be replaced by a
moving bounded-cardinality partition.  The Bernoulli source is all-orders
mixing; this example is not offered as an actual fixed-source bad row.

### 7.3 Qualitative mixing does not imply absolute regularity

Proposition 4.4 is an actual fixed-system obstruction to the global version
of Section 3: a nontrivial mixing zero-entropy name has beta coefficient one
at every distance even though each pair of fixed cylinders mixes.  Hence
pointwise twofold mixing cannot be upgraded to the supremum in (3.2).

Equations (7.1)--(7.5), together with Proposition 4.4, falsify the tempting
intermediate lemmas.  Merely
restating either false lemma with an unspecified “uniformity” would not be a
new route.  One final fixed-source test separates symbolwise CFTP from genuine
renewal regeneration; Section 8 then records the pairing-only invariant that
survives the pivot.

### 7.4 A fixed mixing renewal `g`-measure with zero CFTP product

The product condition (4.12) is not forced even by a particularly benign
fixed mixing source.  Consider the countable-state age chain whose binary
output is `1` exactly when the age is zero.  After `ell-1` consecutive zeros,
let the hazard of the next `1` be

\[
 h_\ell=\frac12+\frac{(-1)^\ell}{4(\ell+1)},
 \qquad \ell\ge1.                                          \tag{7.8}
\]

All hazards lie in `[3/8,7/12]`.  Successive renewal gaps therefore have law

\[
 P(L=\ell)=h_\ell\prod_{j<\ell}(1-h_j),
 \qquad P(L>n)\le(5/8)^n.                                  \tag{7.9}
\]

Precisely, on ages \(k\in\mathbb N_0\), put
\(Q(k,0)=h_{k+1}\) and \(Q(k,k+1)=1-h_{k+1}\).  The stationary law is

\[
 \pi_k=c\prod_{j=1}^{k}(1-h_j),\qquad
 c^{-1}=\sum_{k\ge0}\prod_{j=1}^{k}(1-h_j)<\infty.          \tag{7.9a}
\]

For `k>=1`, stationarity is the recursion
\(\pi_k=\pi_{k-1}(1-h_k)\); the state-zero equation follows by telescoping
\(\pi_kh_{k+1}=\pi_k-\pi_{k+1}\).  All displayed transitions are positive,
so the chain is irreducible, and \(Q(0,0)=h_1>0\) makes it aperiodic.  Every
age also has transition mass at least `3/8` to state zero, a one-step
Nummelin atom.  Common reset coins therefore give

\[
 \beta_{\mathrm{age}}(n)\le(5/8)^n,
 \qquad \beta_{Y}(n)\le\beta_{\mathrm{age}}(n).             \tag{7.9b}
\]

This proves uniqueness of the stationary law, mixing, absolute regularity,
and every finite mixing order without a ratio-limit assertion.  It is an
actual one-source regenerative process, not a moving model.  Its entropy rate is
\(E[H_2(h_{A+1})]\ge H_2(3/8)>0\), where `A` is the stationary age.

Its binary one-step kernel is nevertheless only nonsummably continuous.  If
`H` is the set of pasts having a most recent one, equivalently finite age,
then `H` is conull and forward admissible: appending a one resets the age and
appending a zero increases it by one.  For `x,y in H` whose common length-`k`
suffix contains a one, their next-symbol kernels coincide.  If that suffix is
all zeros, their possible ages range over `ell>k`.  If `e_k` and `o_k` are
the least even and odd integers greater than `k`, respectively, then the
ordinary infimum (4.11a) is attained at these two finite-age pasts and equals

\[
 a_k=1-\left(\frac1{4(e_k+1)}+\frac1{4(o_k+1)}\right),
 \qquad
 1-a_k\ge\frac1{2(k+3)}.                                   \tag{7.10}
\]

Thus \(a_k\to1\) but \(\prod_ka_k=0\).  Natural renewal cuts still succeed;
the symbolwise eternal-match CFTP test fails.  This exact fixed-source model
proves that (4.12) is only a sufficient summable-continuity/minorization
condition and that qualitative twofold mixing supplies no positive lower
bound for it.  The process is all-orders mixing, so it is deliberately **not**
a surrogate for a fixed-source bad row.

## 8. Pivot: localized finite regenerative bridge certificates

Let `C={C_1,...,C_N}` be one fixed finite partition of the original system,
with \(p_a=\mu(C_a)>0\).  Its physical two-point residual matrix is

\[
 R_C(q)_{ab}
 :=\mu(C_a\cap T^{-q}C_b)-p_ap_b.                            \tag{8.1}
\]

For a twofold-mixing `T`,

\[
 \max_{a,b}|R_C(q)_{ab}|\longrightarrow0
 \quad\text{as }|q|\to\infty.                              \tag{8.2}
\]

This convergence is automatically uniform over bounded coefficient vectors
because the state dimension is fixed.

### Definition 8.1 (finite regenerative bridge certificate, FRBC)

A scalar defect sequence \(\Delta_m\) has an `(N,L,K)` FRBC if there are one
fixed `N`-atom partition `C`, integers \(q_{m,\ell}\) with
\(|q_{m,\ell}|\to\infty\) for each \(1\le\ell\le L\), vectors
\(u_{m,\ell},v_{m,\ell}\in\mathbb C^N\) with coordinates bounded by `K`,
and \(e_m\to0\), such that

\[
 \Delta_m=
 \sum_{\ell=1}^{L}\sum_{a,b=1}^N
 u_{m,\ell,a}R_C(q_{m,\ell})_{ab}v_{m,\ell,b}+e_m.          \tag{8.3}
\]

The vectors may depend on the full row.  The partition, the number of bridge
terms, and their norm bound may not.

### Lemma 8.2 (FRBC descent)

In a twofold-mixing system, every defect sequence with an FRBC tends to zero.
Quantitatively,

\[
 |\Delta_m|
 \le L N^2K^2
     \max_{\ell,a,b}|R_C(q_{m,\ell})_{ab}|+|e_m|.            \tag{8.4}
\]

Thus a least-order defect of height `rho` has no FRBC.

This is a literal descent to finitely many fixed two-event coefficients.  It
does not ask for either moving coalition to converge, be precompact, or be
approximated in norm.

### Lemma 8.3 (fixed finite Markov presentations produce FRBCs)

The telescoping identity behind (4.3) is an FRBC with `L=r-1` and `C` the
fixed state partition.

**Proof.**  Write each transition as
\(Q^{g_j}=\Pi+(Q^{g_j}-\Pi)\) and telescope.  Every term is

\[
 a_{m,j}^{\mathsf T}(Q^{g_{m,j}}-\Pi)b_{m,j},               \tag{8.5}
\]

where positivity bounds the two coefficient vectors solely in terms of the
fixed readers.  Since

\[
 R_C(g)_{ab}=p_a(Q^g(a,b)-p_b),                             \tag{8.6}
\]

divide the left coefficient by the fixed positive `p_a`.  This gives (8.3)
with a bound depending only on the fixed state presentation and readers.
\(\square\)

### Fixed-source reset mass and refinement monotonicity

For any fixed finite partition, not necessarily Markov, the endpoint channel
has the genuine one-source common mass

\[
 \kappa_C(q):=\sum_b\min_a
 \frac{\mu(C_a\cap T^{-q}C_b)}{p_a}.                         \tag{8.7}
\]

The ratio estimate (4.10) shows \(\kappa_C(q)\to1\) under twofold mixing.
This resets only the endpoint label `C_b`; without a Markov/screening identity
it does not separate the entire past and future, and therefore does not by
itself control the top word.

The bridge class has an exact monotonicity which the moving-partition model
lacks.  If `C'` is any fixed finite refinement of `C`, then

\[
 R_C(q)_{ab}=
 \sum_{a'\subseteq C_a}\sum_{b'\subseteq C_b}
 R_{C'}(q)_{a'b'}.                                         \tag{8.8}
\]

Hence every FRBC over `C` lifts to `C'` by making each coefficient constant
on refinement fibres, with the same term count and coordinate bound.  This
includes exact stationary refinements
\(C'=\bigvee_{s\in F}T^{-s}C\) for one fixed finite `F` containing zero.

Define the **fixed-source bridge rank** of a scalar defect sequence by

\[
 \operatorname{br}_{T,C}(\Delta)
 :=\inf\{L:\text{(8.3) holds over this fixed }C
                 \text{ for some finite }K\},\qquad
 \operatorname{br}_T(\Delta):=\inf_C\operatorname{br}_{T,C}(\Delta),
                                                                    \tag{8.9}
\]

with value infinity if the set is empty.  Equation (8.8) makes this rank
monotone in the precise sense
\(\operatorname{br}_{T,C'}(\Delta)\le
  \operatorname{br}_{T,C}(\Delta)\) under exact fixed stationary refinement.
Lemma 8.3 gives \(\operatorname{br}_T(\Delta)\le r-1\) for a fixed finite
Markov presentation, whereas Lemma 8.2 gives
\(\operatorname{br}_T(\Delta)=\infty\) for every persistent defect in a
twofold-mixing source.  The clash is intentional: proving a finite-rank bound
from graph provenance would rule out the persistent defect.

The FRBC is the least unresolved assertion left by this family:

> **Localized regenerative bridge problem.**  Does every least-order bad
> one-`T` graph row admit, after a subsequence and at one chronological cut,
> a bounded finite bridge expansion of the form (8.3)?

An affirmative answer for all least bad rows would prove the target by Lemma
8.2.  It is therefore a target-sufficient new input, not a consequence
established here.  It is narrower than global absolute regularity and weaker
than norm-precompact reconstruction, but the parity recurrence proves that
no finite-stage or row-dependent version can suffice.

Equivalently, the desired new theorem is a **span-uniform one-source bridge
rank bound**: `N,L,K` and the physical partition must be chosen once, while
all shape diameters and all signed gaps escape.  Endpoint common mass (8.7),
rowwise primitive completion, and symbolwise CFTP each fail to supply that
bound for the exact reasons audited above.

Its strength is exactly classified.  Fix `r` and assume all lower mixing
orders.  Let `SU-FRBC(r)` assert that every persistent separated order-`r`
row with proper faces asymptotically product has a finite-rank certificate
(8.3) from its one fixed source.  Lemma 8.2 shows
`twofold mixing + SU-FRBC(r) => Mix(r)`.  Conversely, if `Mix(r)` holds,
there is no persistent row to which `SU-FRBC(r)` applies, so the assertion is
vacuously true.  Thus the universal span-uniform theorem, as formulated on
least bad rows, is logically equivalent to the order-`r` upgrade; it is not a
weaker corollary of qualitative mixing.  The value of this family is the
concrete finite bridge object and its exact no-go ledgers, not a claim that
the remaining theorem has already been weakened below the target.

The contrapositive gives a concrete invariant of any hypothetical
counterexample: for every fixed physical partition catalogue, every fixed
number of bridge terms, and every fixed coefficient bound, the top pairing
must escape that bridge class.  In automata language, at least one of state
width, reset block length, inverse atom mass, or bridge coefficient norm must
diverge.  Lemma 6.3 exhibits simultaneous state-width and reset-aperture
escape exactly.

## 9. Provenance and adversarial audit

### 9.1 Arbitrary proper-product joinings versus off-diagonal limits

The law (5.1) is a static proper-product joining and retains the complete top
defect.  Therefore no argument using only its marginals, conditional kernels,
or finite state count can close the problem.

The recurrence in Section 6 proves more: the very same law is an actual
finite off-diagonal law of one primitive Markov shift at one prescribed
scalar shape.  Thus “realizable by powers of one `T` once” is also
insufficient.

For each fixed recurrence, Theorem 4.2 forces every genuine escaping
off-diagonal limit to be product.  Rebuilding the recurrence with diameter
`D_m` realizes each requested finite row separately but changes the state
partition, transition matrix, and automorphism.  Treating those changing
objects as one state process would be an invalid exchange of quantifiers.

The open case is exactly one fixed mixing `T`, one fixed list of readers, and
one infinite row.  Nothing in this report replaces that datum by an arbitrary
joining or a sequence of automorphisms.

| datum | one fixed `T` | fixed reader/state | persistent prescribed escaping row | consequence |
|---|---:|---:|---:|---|
| static \(\lambda_\rho\) | no | n/a | no | proper-product faces do not kill `rho` |
| one recurrence of diameter `D` | yes | yes | no | exact finite graph law; aperture (6.5) |
| recurrences rebuilt at `D_m` | no | no | yes, only across models | thresholds may escape |
| required Rokhlin datum | yes | yes | yes | FRBC/reset remains open |

### 9.2 Soft and hard parity

Hard parity has \(|\rho|=1\), zero cut common mass in (5.3), zero reset
aperture in (6.5), and a permutation recurrence.  It correctly fails mixing.

Soft parity has \(0<|\rho|<1\).  Its one-cut common mass is positive, and its
finite recurrence is primitive, but the physically required `D` successive
updates multiply the aperture to \((1-|\rho|)^D\).  Softness therefore does
not yield a scale-free reset.

At \(\rho=0\), \(\varepsilon=1/2\), the `D`-step register is completely
refreshed and \(\alpha_D=1\), as it should be.

### 9.3 Primitive finite-memory completions

Section 6 is an explicit completion for every arity, every finite ordered
shape, and every soft parameter.  It has a displayed `D`-step presentation
with `2^D` register states (not necessarily a minimal presentation).  It is
not an abstract extension or a
joining-only model: its two-sided path shift is an invertible probability
preserving `Z`-automorphism.

Consequently, no contradiction can be certified from a bounded finite
diagram while allowing its memory and reset threshold to grow with that
diagram.  Cross-stage constancy of the reader and bridge state is essential.

### 9.4 Sparse and superlacunary rows

The positive theorem uses only that every consecutive chronological gap
tends to infinity.  Sparsity, superlacunarity, wildly different gap ratios,
and the absence of a mixing rate do not affect a fixed reset profile.

The countermodel works shape by shape with no additive relation among the
times.  Making `D_m` superlacunary only makes its aperture collapse faster.
There is no hidden positive-density, recurrence, or bounded-diameter
assumption.

### 9.5 Negative times and inverse orientation

Invertibility permits the common translation and sorting in (2.4).  The
finite recurrence realizes a signed shape after that same translation.  The
FRBC allows \(|q_{m,\ell}|\to\infty\), so reversing a cut or applying
`T^{-1}` changes no conclusion.

### 9.6 All finite arities

Every statement is quantified for arbitrary fixed `r>=2`.  The parity law
and recurrence use `r-1` input taps; the positive bounds have exactly `r-1`
cuts.  Therefore a fixed regenerative presentation gives every finite mixing
order, one `r` at a time.  No argument assumes that the least failed order is
three, and no parity-dependent even/odd exception occurs.

### 9.7 Infinite partitions and lack of a finite generator

A failure of mixing is witnessed by finitely many events, so the finite
partition they generate supplies fixed one-site readers.  The obstruction is
not alphabet size.  It is that the name need not admit a fixed finite
regenerative state which screens the relevant top pairing.  Refining to an
infinite generator does not repair (4.16), and coarsening separately at each
row loses one-`T` constancy.

## 10. What is proved, what is falsified, and what remains

The following claims are proved with all quantifiers exposed.

1. Absolute regularity of one fixed finite name implies all finite mixing
   orders along arbitrary signed separated rows, with bound (3.3).
2. A fixed finite Markov presentation gives the exact matrix identity (4.1),
   quantitative bound (4.3), and fixed pair-event descent (4.5).
3. A fixed Nummelin aperture gives the rate-free reset estimate (4.8).
4. A positive variable-context product (4.12) gives a uniform eventual
   coupling, but every nontrivial finite reset name has positive entropy.
5. Static hard/soft parity has proper-product faces and exact cut common mass
   `1-|rho|`.
6. Every finite signed parity shape has the explicit one-`T` recurrence
   (6.2); at the soft endpoint it is primitive, and its exact reset aperture
   is `(1-|rho|)^D`.
7. Every bounded finite regenerative bridge certificate descends to fixed
   two-event correlations and is killed by twofold mixing.

The following proposed intermediate claims are falsified exactly.

* Twofold mixing does not imply absolute regularity of a finite name: the
  nontrivial zero-entropy name has beta coefficient one at every distance.
* Bounded state count plus primitivity does not give row-uniform decay: the
  two-state family (7.1) satisfies (7.3).
* Even in one fixed Bernoulli shift, moving two-atom partitions retain the
  fixed residual (7.5); the bridge partition itself must be fixed.
* The fixed mixing renewal model (7.8) has \(a_k\to1\) but
  \(\prod_ka_k=0\); twofold mixing gives no positive CFTP-product bound.
* Proper-product joining data, or even realization at one literal finite
  orbit shape by a primitive process, do not provide a fixed reset field.

The surviving assertion is the localized one-`T` FRBC problem of Section 8.
It is not proved.  Consequently the exact R-660 verdict is:

**CONDITIONAL ORDER DESCENT PROVED; UNRESTRICTED ROKHLIN MULTIPLE MIXING NOT
PROVED.**
