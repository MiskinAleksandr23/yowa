# Tower collision, common-shift randomization, and martingale audit (R-063)

## 1. Scope and normalization

This file tests a tower/conditional-expectation route which uses no rank,
entropy, generator, or mixing-rate hypothesis.  Write

\[
 C(n_0,\ldots,n_{r-1})=\int_X\prod_{i<r} f_i(T^{n_i}x)\,d\mu(x),
 \qquad \|f_i\|_\infty\leq 1.
\]

A common translation of all the times does not change this integral.  Thus,
for each tuple separately, we may subtract its least time and write

\[
 0=k_0<k_1<\cdots < k_{r-1}=D.
\]

This handles negative times without any one-sided assumption.  Pairwise
separation says that every difference `k_j-k_i` tends to infinity; it does
**not** say that `D` is comparable with the least gap.  In particular, all
tower estimates below must survive superlacunary tuples.

## 2. What an ordinary Rokhlin tower transfers

### Lemma 2.1 (exact safe-level ledger)

Let `B,TB,...,T^(H-1)B` be disjoint and suppose their union has measure at
least `1-epsilon`.  If `0<=k_i<=D<H`, then

\[
 \begin{split}
 &\int_{\bigcup_{s=0}^{H-1-D}T^sB}
       \prod_{i<r}f_i(T^{k_i}x)\,d\mu(x)\\
 &\hspace{18mm}=\int_B\sum_{s=0}^{H-1-D}
       \prod_{i<r}f_i(T^{s+k_i}b)\,d\mu(b),
 \end{split}
\]

and consequently the difference between the original correlation and the
right-hand side is at most

\[
 1-(H-D)\mu(B)\leq \epsilon+D/H.
\]

#### Proof

Use `x=T^s b` on each safe level.  The complement of the safe levels has
measure `1-(H-D)mu(B)`.  Since `H mu(B)>=1-epsilon` and
`mu(B)<=1/H`, this is at most `epsilon+D/H`.  The integrand is bounded by
one.  No mixing is used.  \(\square\)

Thus a tower which represents the prescribed tuple with `o(1)` error must
satisfy

\[
 \epsilon\longrightarrow0,\qquad D/H\longrightarrow0.                 \tag{2.1}
\]

The tower then records precisely the sliding density of the *same* shape;
it does not alter the differences.

### Lemma 2.2 (periodic collision and boundary error are incompatible)

Suppose the height-`H` tower is cyclicized and one tries to obtain a
collision by reading levels modulo `H`.  A wrap, and in particular a
congruence `k_i=k_j (mod H)` with `i!=j`, is possible only when `H<=D`.
On the other hand, the vanishing-error condition (2.1) implies `H>D`
eventually.  Hence every tower stage which is accurate enough to transfer
the given correlation is eventually collision-free.

The same obstruction survives randomizing the height.  If a random tower
height satisfies

\[
 \mathbb E(D/H)=o(1),
\]

then

\[
 \mathbb P\{H\leq D\}\leq\mathbb E(D/H)=o(1).
\]

Thus the total probability of collision-capable heights tends to zero.

This is not merely a rough union bound.  For a uniformly random starting
level of a cyclic height-`H` tower, the probability that an orbit segment of
span `D` crosses the top is exactly `D/H` (up to the endpoint convention).
Random offsets therefore realize, rather than improve, the ledger in Lemma
2.1.

### Uniform-metric version

If two automorphisms agree off a set of measure `delta`, then

\[
 d_u(T^n,S^n)\leq |n|\delta
\]

by telescoping the orbit error.  A cyclic tower approximation has a top-level
error of order `1/H`; controlling iterates through span `D` again costs
`D/H`.  Choosing `H` at the collision scale and then appealing to closeness
of iterates loses an order-one set.

## 3. Common random shifts preserve the obstruction exactly

For every nonempty finite set `I subset Z`, invariance gives

\[
 C(n_0,\ldots,n_{r-1})
 =\int_X \frac1{|I|}\sum_{s\in I}
     \prod_{i<r}f_i(T^{n_i+s}x)\,d\mu(x).                \tag{3.1}
\]

Consequently, a random common shift only samples translates of the original
shape.  It never changes any difference `n_j-n_i`.  More generally, for any
random measure-preserving change of variable `S`, shared by all coordinates,

\[
 \mathbb E_S\int_X\prod_{i<r}f_i(T^{n_i}Sx)\,d\mu(x)=C(n_0,\ldots,n_{r-1}).
\]

Every sampled tuple is still `(T^(n_i)y)_i` for one common `y`.  Independent
random shifts of the coordinates would factorize after averaging, but there
is no identity relating that average to (3.1).  Such an interpolation is
exactly where higher independence would have to be proved.

A block permutation of a tall tower does not evade this.  Precomposing the
common base point permutes columns or levels, but all `r` orbit points still
start at that common image and retain the same difference pattern.  Making
different coordinate neighborhoods move independently destroys the
change-of-variables identity; requiring the required coordinatewise
invariance is not supplied by a Rokhlin tower.

### Lemma 3.1 (the exact uniform Cesaro statement)

There is one useful uniform estimate, but it has only an averaged
conclusion.  Let `f in L^2_0(mu)` be fixed, let `||h_m||_2<=1` be completely
arbitrary and moving, and let `N_m->infinity`.  Ergodicity gives

\[
 \left|\frac1{N_m}\sum_{s=0}^{N_m-1}
       \langle f,U^s h_m\rangle\right|
 \leq\left\|\frac1{N_m}\sum_{s=0}^{N_m-1}U^{-s}f\right\|_2
 \longrightarrow0.                                                    \tag{3.2}
\]

Because mixing implies weak mixing, the same argument on `T x T` yields the
stronger nonnegative form

\[
 \frac1{N_m}\sum_{s=0}^{N_m-1}
       |\langle f,U^s h_m\rangle|^2\longrightarrow0                    \tag{3.3}
\]

uniformly over all such `h_m`: write the summand as the matrix coefficient
of `f tensor conjugate(f)` against
`h_m tensor conjugate(h_m)`.  The fixed anchor tensor is centered on the
product space.

For the multiple-correlation problem take
`h_m=prod_(j>=1)U^(d_j(m))f_j`.  Formula (3.3) says that shifting the whole
remote block while keeping the anchor fixed makes the bad correlation small
for a density-one set of auxiliary shifts.  It does not control the
prescribed shift `s=0`.  A fair Bernoulli coordinate already has the exact
correlation sequence `1_(s=0)`, so an isolated spike is fully compatible
with (3.3).  To use this lemma one would have to broaden the off-diagonal
spike to a positive-density set of shifts.  Lemma 2.2 shows that randomized
tower wrap cannot do so with vanishing transfer error.

Nor can one broaden it by replacing the fixed anchor with a bounded
tower-slow approximation.  If `||v_m||_2<=1` and
`||Uv_m-v_m||_2->0`, every weak cluster point of `v_m` is invariant.  For an
ergodic transformation it is constant, and hence

\[
 \langle f,v_m\rangle\longrightarrow0\qquad(f\in L^2_0).
\]

Thus an asymptotically invariant tower vector cannot retain a fixed nonzero
pairing with the centered anchor.  Smoothing enough to obtain shift
persistence necessarily loses the original defect.

## 4. The strongest unconditional finite-partition estimate

Let `alpha,beta` be fixed finite measurable partitions, and let
`L^2_0(alpha)` denote the centered functions measurable with respect to
`alpha`.  Twofold mixing and finite dimensionality imply

\[
 \left\|P_\beta U^n\big|_{L^2_0(\alpha)}\right\|_{2\to2}\longrightarrow0.
                                                               \tag{4.1}
\]

Indeed, in fixed atom bases every matrix coefficient tends to zero, and all
norms on the resulting fixed finite-dimensional matrix space are equivalent.
This is a legitimate uniformity statement: it is uniform over the unit
balls of two **fixed** finite algebras.

It has no moving-algebra extension.  In every nontrivial probability system,
take a nontrivial finite partition `alpha` and set `beta_n=U^n alpha`.  Then

\[
 \left\|P_{\beta_n}U^n\big|_{L^2_0(\alpha)}\right\|_{2\to2}=1.           \tag{4.2}
\]

Tower bases, long name partitions, or decoders selected after seeing the
time tuple are moving algebras of precisely this kind.  Fixing a stage and
then using mixing gives a threshold `R(stage,eta)`, but ordinary mixing gives
no comparison between that threshold and the already prescribed gaps of
the same stage.

This countertest is entropy-free: it applies unchanged to a zero-entropy
mixing automorphism.  Likewise, the slow tower vectors discussed after
(3.3) exist for every aperiodic automorphism.  Therefore positive entropy or
Bernoulli randomness is not being used to manufacture the uniformity gap.

## 5. Exact martingale form at a least failed order

The conditional-expectation route does yield a clean structural lemma.

### Lemma 5.1 (pure final martingale jump)

Assume `r` is the least failed mixing order.  After passing to a subsequence
and approximating the bounded observables by finite-valued ones, suppose

\[
 f_0\in L^\infty(\alpha_0),\quad \int f_0=0,\qquad
 \left|\int f_0\prod_{j=1}^{r-1}U^{d_j(m)}f_j\,d\mu\right|\geq c>0,     \tag{5.1}
\]

where `f_j` is measurable with respect to a fixed finite partition
`alpha_j`, and all pairwise differences among `0,d_1(m),...,d_(r-1)(m)`
tend to infinity.  Put

\[
 \mathcal G_{m,J}=\bigvee_{j\in J}U^{d_j(m)}\alpha_j
 \quad(J\subseteq\{1,\ldots,r-1\}).
\]

Then

\[
 \left\|\mathbb E(f_0\mid\mathcal G_{m,J})\right\|_2\longrightarrow0
 \quad\text{for every proper }J\subsetneq\{1,\ldots,r-1\},            \tag{5.2}
\]

whereas

\[
 \left\|\mathbb E(f_0\mid\mathcal G_{m,\{1,\ldots,r-1\}})\right\|_2
 \geq c.                                                              \tag{5.3}
\]

#### Proof

For a proper `J`, expand the conditional expectation on the finitely many
atoms

\[
 G=\bigcap_{j\in J}U^{d_j(m)}A_j,qquad A_j\in\alpha_j.
\]

Mixing of order `|J|` makes `mu(G)` tend to the product of the atom
measures, and mixing of order `|J|+1<=r-1` makes `int_G f_0` tend to zero.
Discarding null atoms, the finitely many denominators are bounded away from
zero, proving (5.2).  For the full algebra, the product in (5.1) is
measurable with respect to it and has `L^2` norm at most one.  Conditional
expectation and Cauchy--Schwarz give (5.3).  Finite-valued approximation has
a correlation error bounded by the sum of the `L^1` errors, uniformly in all
times.  \(\square\)

Thus the entire defect is a genuine `(r-1)`-share synergy: every proper
collection of remote algebras asymptotically predicts nothing, while their
join predicts a fixed amount.  A martingale telescoping in any ordering has
one final jump of norm at least `c-o(1)`.  Orthogonality of martingale
increments does not split that jump into pairwise information.

The finite probability model

\[
 X_1,\ldots,X_{r-1}\ \text{iid fair signs},\qquad
 X_0=\prod_{j=1}^{r-1}X_j
\]

satisfies exactly the conditional pattern (5.2)--(5.3).  Hence no abstract
conditional-expectation inequality can replace the missing dynamical input.
Common-shift averaging translates both the target and the whole decoder and
leaves the same pure jump.

## 6. Exact parity-collision identity and its attenuation barrier

There is an exact local-to-global collision mechanism in the particularly
favorable homogeneous sign setting, but its quantitative output explains
why towers alone do not close the proof.

Let `G` be a centered sign observable and let

\[
 A=\{0=a_0<a_1<\cdots<a_{r-1}=D\},\qquad
 Y_s=\prod_{a\in A}G\circ T^{s+a}.
\]

Over `F_2[u]` put `p(u)=sum_(a in A)u^a`.  Since `p(0)=1`, multiplication by
`u` is a unit in the finite ring `F_2[u]/(p)`.  Let `P` be its finite order.
Then `P>=D`, `P<=2^D-1`, and there is a polynomial `q` such that

\[
 p(u)q(u)=1+u^P.                                                       \tag{6.1}
\]

Writing `Q` for the support of `q`, cancellation of repeated signs gives the
pointwise identity

\[
 \prod_{s\in Q}Y_s=G\,G\circ T^P.                                    \tag{6.2}
\]

Thus every finite shape admits a finite network of translated copies whose
interior variables cancel and whose boundary consists of two points.  Since
`P>=D` and `D` tends to infinity, twofold mixing forces the expectation of
the right-hand side to zero.

There is one useful sharp positivity consequence.  For any `K` signs
`y_1,...,y_K`,

\[
 \prod_{j=1}^K y_j\ \geq\ \sum_{j=1}^K y_j-(K-1).                     \tag{6.3}
\]

(If there are `ell` negative signs, the two sides are `(-1)^ell` and
`1-2ell`.)  Apply this to `sign(rho)Y_s`.  If `K=|Q|` is fixed, (6.2) gives

\[
 (\operatorname{sign}\rho)^K\mathbb E(G\,G\circ T^P)
 \geq K|\rho|-(K-1).                                                  \tag{6.4}
\]

Along separated shapes this proves the necessary bound
`limsup |rho|<=1-1/K`.  For the three-term arithmetic progression below,
`K=2`, so every such homogeneous defect must have `|rho|<=1/2`.  This is a
genuine restricted collision estimate, but it cannot exclude an arbitrarily
small fixed defect.

The bound is sharp at the level of one collision gadget.  Give mass `1/2`
to the all-plus vector and mass `1/(2K)` to each of the `K` vectors having
exactly one negative coordinate.  Every coordinate then has mean `1-1/K`,
while the full product has mean zero.  Convex mixing with the uniform law
realizes every mean between zero and `1-1/K` with the same zero full-product
moment.  Therefore no stronger inequality follows merely from the `K`
one-check marginals and the endpoint product identity.

For the AP two-check gadget this compatibility can even be made stationary
and strongly mixing at the syndrome level.  Given `0<=rho<1/2`, use the
two-state stationary Markov chain with adjacent joint probabilities

\[
 p_{++}=(1+2\rho)/4,\quad p_{+-}=p_{-+}=1/4,\quad
 p_{--}=(1-2\rho)/4.
\]

Each coordinate has mean `rho`, the adjacent product has mean zero, and the
transition matrix is strictly positive.  For a fixed gap `a`, interleave `a`
independent copies of this chain on the residue classes modulo `a`.  The
one-step process is stationary, and its `a`-th power is a finite product of
mixing Markov shifts, hence the one-step shift is mixing.  It satisfies
`E Y_s=rho` and `E(Y_sY_(s+a))=0` for every `s`.  This is a syndrome-only
stress model, not a realization by one fixed site observable at infinitely
many moving AP shapes; it proves that stationarity and translated gadget
compatibility do not improve (6.4) at one stage.

What is missing is a lower bound for the left-hand side from the one-check
bias `E(Y_s)=E(Y_0)`.  The quotient `Q` depends on the moving shape and can
have exponentially many sites.  Even an iid sign field with mean `rho`
satisfies

\[
 \mathbb E\prod_{s\in Q}Y_s=\rho^{|Q|}\longrightarrow0
\]

when `|Q|` grows.  Hence a fixed positive local bias does not survive the
collision network.  Ordinary mixing provides no positive association or
uniform multi-check estimate.

The resonance tests are consistent with this ledger.  For the arithmetic
progression shape `A={0,a,2a}`,

\[
 (1+u^a+u^{2a})(1+u^a)=1+u^{3a},
\]

so two translated checks already collapse to endpoints at distance `3a`.
For a generic or superlacunary sparse polynomial, the order `P` and the
weight of `q` can be enormous.  A tower proof must handle both cases and
cannot assume a bounded collision certificate.

### Lemma 6.1 (exact-cancellation maps cannot nonlinearly amplify)

Taking independent product copies makes a row syndrome a vector in a finite
abelian group `Gamma` (for signs, `Gamma={+-1}^d`).  Suppose a Boolean row
test `F:Gamma->{+-1}` retains the two-row cancellation property in the
strong pointwise form

\[
 F(a)F(b)=H(ab)\qquad(a,b\in\Gamma)                                  \tag{6.5}
\]

for some endpoint test `H`.  Then `F/F(1)` is a character of `Gamma`.

Indeed, putting `b=1` identifies `H(a)=F(a)F(1)`, and (6.5) becomes
`F(ab)F(1)=F(a)F(b)`.  Thus `chi=F/F(1)` is multiplicative.  For a product
of `d` independent biased sign syndromes with mean `rho`, every nonconstant
such test has bias `|rho|^k` for some `1<=k<=d`, hence at most `|rho|`.

Majority or likelihood tests can make the one-row success probability tend
to one, but they necessarily lose the pointwise endpoint cancellation.
Conversely, every test which preserves that cancellation is a character and
attenuates rather than amplifies.  This isolates the exact incompatibility
between nonlinear row amplification and the tower collision identity; an
argument using nonlinear tests must control the full overlapping-row
fibers, not only their endpoint product.

### Lemma 6.2 (remote congruent lifts factorize, but cannot be folded)

Fix one stage, so that the sign check `Y` and a modulus `H` are now fixed.
For any residues `q_1,...,q_K (mod H)` and any `eta>0`, twofold mixing alone
allows integers

\[
 s_j=q_j+\ell_jH
\]

to be chosen successively, with arbitrarily large mutual separations, so
that

\[
 \left|\int\prod_{j=1}^K U^{s_j}Y\,d\mu-(\int Y\,d\mu)^K\right|<\eta. \tag{6.6}
\]

For the induction, after `s_1,...,s_(j-1)` are fixed, their product is one
fixed bounded observable.  Letting `ell_j->infinity` in the prescribed
arithmetic progression and applying ordinary mixing factors off the next
copy.  Since `K` is finite at this stage, the errors can be budgeted by
`eta/K`.  This is a valid use of twofold mixing even when `K` depends on the
stage.

For the quotient in (6.1), choose `q_j` to enumerate `supp(q)`.  Formula
(6.6) produces remote translates with a nonzero product moment approximately
`rho^K`, while their residues have the endpoint cancellation (6.2).  This is
the closest tower-folding mechanism found here.  Folding `s_j` back to
`q_j` requires a period-`H` identification through `ell_j` wraps.  A cyclic
tower crosses its top on every such orbit segment; the only general
uniform-metric ledger is of scale `|s_j|/H` and is therefore vacuous, while
the safe-level set is empty after the first full wrap.  Taking an ambient
tower taller than all `s_j`
removes boundary error but also removes every residue collision.  Thus the
exact `epsilon+D/H` ledger blocks the one remaining passage from the
factorized remote lifts to the cancelling residue rows.

Conditional averaging over macroblocks also loses the signal.  For this
fixed stage and fixed `H`, the natural residue-folding operator on a centered
observable is

\[
 A_{M,H}G=\frac1M\sum_{\ell=0}^{M-1}U^{\ell H}G.
\]

The power `T^H` is ergodic (indeed mixing), so
`||A_(M,H)G||_2->0` as `M->infinity`.  Hence averaging enough blocks to make
their common residue statistically canonical annihilates every centered
site label.  Keeping only finitely many blocks retains a stage-dependent
folding error and supplies no uniform passage to (6.2).

## 7. Finite-name adversary to moving-block uniformity

The following exact construction shows why checking every fixed block at a
single tower stage is insufficient.

Fix a window length `L`, a tower height `H`, and prescribed positions
`0<=n_0<...<n_(r-1)<H` whose gaps exceed `2L`.  Let `V` have basis
`e_t` for `0<=t<H`, `t!=n_(r-1)`, and define labels

\[
 v_t=e_t\quad(t\neq n_{r-1}),\qquad
 v_{n_{r-1}}=e_{n_0}+\cdots+e_{n_{r-2}}.
\]

For a uniform random linear functional `S in V^*`, set

\[
 \xi_t=(-1)^{S(v_t)}.
\]

Then:

1. every proper subfamily of the `r` distinguished signs is independent and
   fair, while `prod_i xi_(n_i)=1`;
2. any two disjoint intervals of length at most `L` have independent,
   internally fair binary names.

For (2), each interval contains at most one distinguished position.  If one
interval contains `n_(r-1)`, its exceptional label has support on all
`r-1` remote distinguished basis vectors, while the other interval contains
at most one of them.  Because `r>=3`, the two label spans intersect only at
zero.  All other cases use disjoint basis vectors.  Independence follows
from the elementary rank criterion for linear images of a uniform vector.

Split a Rokhlin base into equal atoms indexed by `S` and label its levels by
these names.  This realizes the model exactly on that finite tower.  It does
not by itself give a stationary counterexample: the special relation is
anchored at one level, and making it hold on most translates introduces a
recurrence whose later pair certificates must be audited.  It does prove
that no one-stage argument using only pair laws of all fixed `L`-blocks can
give a uniform multiple-correlation bound.  The obstructing block length may
move with the tuple.

A translation-wide linear version makes the same point.  In
`F_2[u]/(p)`, take a uniform linear functional `S` and
`xi_t=(-1)^(S(u^t))`.  All translated `A`-parities equal one.  The coordinates
are pairwise independent for all separations below the order `P` from
Section 6, while the first forced pair repetition occurs at `P`.  Thus a
finite tower of length `H<P` can display exact local pair independence and a
translation-wide `r`-defect; detecting it may require a scale comparable to
the moving algebraic order.

## 8. Inducing does not repair the quantifiers

On an induced set `B`, an original deterministic time `n` corresponds to the
random visit count

\[
 N_n(x)=\sum_{j=0}^{n-1}1_B(T^j x),
\]

not to one fixed iterate of the induced map.  Partitioning according to
return-time words produces finitely many fixed tests only after a
truncation; the number and complexity of these tests move with `n` and with
the truncation.  Ordinary mixing supplies a threshold after those tests are
fixed, with no uniform comparison to the prescribed gaps.  Moreover, the
task assumes no theorem transferring strong mixing to every induced map.
Consequently, replacing deterministic times by return counts either changes
the target correlation or reintroduces the same moving-set uniformity.

## 9. Surviving result and exact unresolved step

The tower branch supplies three fully quantified facts:

* accurate tower transfer costs `epsilon+D/H`, so cyclic collisions occur
  only in the order-one error regime;
* twofold mixing is uniform on fixed finite algebras, but not on moving tower
  or decoder algebras;
* at a least failed order the defect is a pure final martingale jump, and in
  homogeneous sign form there is an exact finite parity network collapsing
  the shape to two endpoints.

To finish by this route one would need a new estimate which transports a
fixed one-check bias through a shape-dependent collision network (or turns
the pure final martingale jump into a fixed-algebra pair obstruction) with a
lower bound independent of the network size and of the tuple.  Such an
estimate is not a consequence of ordinary tower error, random common shifts,
finite-dimensional mixing, martingale orthogonality, or the one-check
marginals: the iid attenuation and finite-name models above violate those
abstract versions.  Any reopening must therefore add a dynamical identity
specific to simultaneous off-diagonal translates while keeping all tests
fixed when twofold mixing is invoked.
