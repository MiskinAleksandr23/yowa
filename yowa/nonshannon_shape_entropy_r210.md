# R-210 — Non-Shannon shape entropy and the soft-circuit boundary

## 0. Question and exact verdict

All logarithms are base two.  The finite sign reduction at a least failed
order produces an `r`-tuple whose proper marginals are product but whose top
total correlation is positive.  R-131 tested translated copies of this
constraint with Shearer/fractional-cover inequalities.  The question here is
whether a genuinely non-Shannon finite-variable inequality, applied to two or
more exact overlaps of shapes in `Z`, can do either of the following:

1. add the top deficits with a coefficient unavailable to Shannon
   submodularity; or
2. force a dependent proper-role set, equivalently a bounded lower-order
   circuit.

The audit has a sharp negative answer to the second question and a more
precise answer to the first.

* On every **peelable** finite family of shapes, ordinary Shannon
  submodularity already adds the deficits with coefficient one.  For two
  distinct `r`-shapes this always applies when their intersection is proper.
* This additive atomic entropy gap does not eliminate the shared vertices.
  An explicit full-support law has prescribed noisy-parity defects on all
  listed shapes and is exactly product on every set containing none of the
  whole shapes.  It realizes arbitrary fixed overlap diagrams, including
  globally Sidon diagrams.
* Near product, its global deficit is the sum of the individual deficits to
  second order.  Thus no universal homogeneous information inequality can
  improve the Shannon coefficient uniformly near product.
* Every universally valid Zhang--Yeung/DFZ-type inequality holds on this law
  simply because it is an actual probability law.  Ingleton and other
  linear-rank inequalities cannot be imposed on the full-support noisy law;
  at the noiseless linear secret-sharing endpoint they all hold.
* The noisy cyclic Reed--Muller family from R-131 makes every bounded time
  chart a product of one-time soft circuits while its whole-cycle row total
  correlation is `o(N)`.  Hence a fixed finite-variable inequality cannot
  convert the atomic deficit into a positive zero-Pinsker rate or a bounded
  proper-role correlation.

The route therefore stops at an entropy gap.  A successful descent still has
to use the one-generator off-diagonal origin, not only the entropic vector of
finitely many translated shapes.

## 1. One soft parity circuit

For a nonempty finite set `E` and `x in {+-1}^E`, write

\[
 \chi_E(x)=\prod_{v\in E}x_v.
\]

For `|alpha|<1`, define

\[
 p_{E,\alpha}(x)=2^{-|E|}\bigl(1+\alpha\chi_E(x)\bigr).       \tag{1.1}
\]

### Lemma 1.1 (normalization, proper marginals, and exact deficit)

The law (1.1) has full support and fair product marginal on every proper
subset of `E`.  Its total correlation is

\[
 d(\alpha)
   = |E|-H(X_E)
   = 1-h_2\!\left(\frac{1+\alpha}{2}\right),                 \tag{1.2}
\]

where

\[
 h_2(q)=-q\log_2q-(1-q)\log_2(1-q).                          \tag{1.3}
\]

In particular, `d(alpha)>0` exactly when `alpha != 0`.

#### Proof

The nontrivial Walsh character `chi_E` has mean zero under uniform measure,
so (1.1) sums to one.  It is bounded below by
`2^(-|E|)(1-|alpha|)>0`.  If `W` is a proper subset of `E`, summing over one
coordinate in `E\W` kills `chi_E`; hence the `W`-marginal is uniform.

Let `P=chi_E(X)`.  Then

\[
 \Pr(P=1)=\frac{1+\alpha}{2},\qquad
 \Pr(P=-1)=\frac{1-\alpha}{2}.                               \tag{1.4}
\]

Conditioned on `P`, the vector `X_E` is uniform on a fiber of size
`2^(|E|-1)`.  Therefore

\[
 H(X_E)=|E|-1+h_2\!\left(\frac{1+\alpha}{2}\right),          \tag{1.5}
\]

which gives (1.2).  QED.

The small-bias expansion, used below, is

\[
 d(\alpha)=\frac{\alpha^2}{2\ln 2}+O(\alpha^4).              \tag{1.6}
\]

## 2. Two translated shapes: additive entropy without circuit elimination

Let

\[
 E=\{e\}\sqcup A,\qquad F=\{e\}\sqcup B,                    \tag{2.1}
\]

where `A` and `B` are nonempty and disjoint.  Thus `E cap F={e}`.  On
`V={e} sqcup A sqcup B`, put

\[
 p_{\alpha,\beta}(x)
 =2^{-|V|}\left(
   1+\alpha x_e\prod_{a\in A}x_a
    +\beta x_e\prod_{b\in B}x_b\right),                     \tag{2.2}
\]

where

\[
 |\alpha|+|\beta|<1.                                        \tag{2.3}
\]

### Lemma 2.1 (the exact shared-anchor stress)

The density (2.2) is normalized and full-support.  Its `E`-marginal is
`p_(E,alpha)` and its `F`-marginal is `p_(F,beta)`.  More generally, for
`W subset V`, the `W`-marginal is fair product unless `W` contains `E` or
contains `F`.  In particular,

\[
 X_{A\cup B}\quad\hbox{is exactly fair product}.             \tag{2.4}
\]

Thus the two top deficits `d(alpha)` and `d(beta)` do not force any
dependence after the common anchor is deleted.

#### Proof

Both displayed Walsh characters in (2.2) are nontrivial, so their uniform
means vanish and the density sums to one.  Its bracket is at least
`1-|alpha|-|beta|>0`.  Marginalizing a Walsh character onto `W` kills it
unless its entire support is contained in `W`.  Consequently

\[
 p_W(x_W)=2^{-|W|}\left(
   1+1_{E\subset W}\alpha\chi_E(x)
    +1_{F\subset W}\beta\chi_F(x)\right).                   \tag{2.5}
\]

This proves every assertion, including (2.4), since summing out `x_e`
kills both characters.  QED.

There is nevertheless an additive entropy statement.  For fair signs set

\[
 \Delta(W)=|W|-H(X_W).                                       \tag{2.6}
\]

Shannon submodularity, written as conditional mutual information, gives the
exact identity

\[
 \Delta(V)
 =d(\alpha)+d(\beta)+I(X_A;X_B\mid X_e).                     \tag{2.7}
\]

Indeed,

\[
\begin{aligned}
 \Delta(V)-\Delta(E)-\Delta(F)
 &=H(X_E)+H(X_F)-H(X_V)-H(X_e)\\
 &=I(X_A;X_B\mid X_e)\geq0.                                 \tag{2.8}
\end{aligned}
\]

For `alpha beta !=0` the last conditional mutual information is positive:
conditional on `X_e`, the parity means of `X_A` and `X_B` are respectively
`alpha X_e` and `beta X_e`, whereas their joint parity moment is zero; their
conditional product law would have joint moment `alpha beta`.

Equation (2.7) is the key distinction.  The deficits add, but their slack is
stored in a conditional dependence of the **two complete petals**.  It is
not dependence of a proper subset of either circuit, and after deleting the
anchor all petals are product by (2.4).

The complete deficit has the explicit formula

\[
 \Delta(V)=\frac14\sum_{u,v\in\{+-1\}}
  (1+\alpha u+\beta v)\log_2(1+\alpha u+\beta v).             \tag{2.9}
\]

Hence

\[
 \Delta(V)=\frac{\alpha^2+\beta^2}{2\ln2}
             +O((|\alpha|+|\beta|)^3),                       \tag{2.10}
\]

while (1.6) gives the same quadratic term for
`d(alpha)+d(beta)`.  Even at the first nonzero order, the Shannon coefficient
one is sharp.

## 3. Several shapes and arbitrary bounded overlap diagrams

Let `E_1,...,E_M` be distinct nonempty subsets of a finite vertex set `V`,
all of the same size `r`.  For coefficients satisfying

\[
 \sum_{j=1}^M|\alpha_j|<1,                                   \tag{3.1}
\]

define

\[
 p(x)=2^{-|V|}\left(1+\sum_{j=1}^M
                   \alpha_j\chi_{E_j}(x)\right).             \tag{3.2}
\]

### Lemma 3.1 (finite hypergraph soft-circuit law)

The law (3.2) is normalized and full-support, and for every `W subset V`,

\[
 p_W(x_W)=2^{-|W|}\left(1+
       \sum_{j:E_j\subset W}\alpha_j\chi_{E_j}(x_W)\right). \tag{3.3}
\]

Consequently:

1. the marginal on `E_j` is exactly `p_(E_j,alpha_j)`;
2. every proper marginal of `E_j` is product;
3. every set `W` containing no whole `E_j` is product.

#### Proof

Normalization and positivity are as in Lemma 2.1.  A character survives
marginalization onto `W` exactly when its support lies in `W`, which proves
(3.3).  Since the edges have equal size and are distinct, `E_k subset E_j`
forces `k=j`; this gives the first assertion, and the other two follow.
QED.

Thus, for every fixed `M`, choosing all `alpha_j=alpha` with
`0<|alpha|<1/M` gives the same positive top deficit `d(alpha)` on every
shape, independently of the locations and diameters, while creating no
unlisted bounded circuit.

There is also an exact near-product sharpness statement.  Put
`alpha_j=lambda a_j` with fixed `a_j` and let `lambda ->0`.  Orthogonality of
distinct Walsh characters gives

\[
 \mathbb E_{\rm unif}\left(\sum_j a_j\chi_{E_j}\right)^2
 =\sum_j a_j^2.                                               \tag{3.4}
\]

Taylor expansion of `(1+z)log_2(1+z)` therefore yields

\[
 D(p\|\mathrm{Unif}_V)
 =\frac{\lambda^2}{2\ln2}\sum_j a_j^2+O(\lambda^3),          \tag{3.5}
\]

whereas

\[
 \sum_j d(\lambda a_j)
 =\frac{\lambda^2}{2\ln2}\sum_j a_j^2+O(\lambda^4).         \tag{3.6}
\]

No universal inequality can therefore force a uniform multiplicative
improvement over the additive coefficient one near product.

### 3.2 What Shannon submodularity already adds

A family `E_1,...,E_M` is peelable in the displayed order if

\[
 R_j=E_j\cap\bigcup_{i<j}E_i\quad\hbox{is a proper subset of }E_j
                                                                    \tag{3.7}
\]

for every `j`.  If every edge has proper-product marginals and deficit
`delta_j`, repeated submodularity gives

\[
 \Delta\!\left(\bigcup_{j=1}^M E_j\right)
 \geq\sum_{j=1}^M\delta_j.                                  \tag{3.8}
\]

Indeed, with `U_j=union_(i<=j)E_i`,

\[
\begin{aligned}
 \Delta(U_j)-\Delta(U_{j-1})-\delta_j
 &=H(X_{U_{j-1}})+H(X_{E_j})-H(X_{U_j})-H(X_{R_j})\\
 &=I(X_{U_{j-1}\setminus R_j};
       X_{E_j\setminus R_j}\mid X_{R_j})\geq0,              \tag{3.9}
\end{aligned}
\]

because `X_(R_j)` is product and has entropy `|R_j|`.  The coefficients in
(3.9) are the fixed Shannon coefficients `(+1,+1,-1,-1)` and do not depend
on any diameter.

Two distinct equal-size shapes are automatically peelable.  More generally,
any finite ordered collection in which each new edge has a private vertex is
peelable.  Thus genuinely non-Shannon inequalities are not needed for the
available additive statement.  When a finite overlap core is not peelable,
Lemma 3.1 is the exact adversary: it preserves every listed top defect while
leaving every subset which contains no listed edge product.

### 3.3 Globally Sidon shapes and stationary realization

Call a finite set `F subset Z` oriented Sidon if each nonzero directed
difference `a-b`, `a,b in F`, has a unique ordered representation.  If
`E,E' subset F` and two translates `E+t`, `E'+s` meet in two distinct
points, then

\[
 e_1-e_2=e'_1-e'_2.                                         \tag{3.10}
\]

Sidon uniqueness gives `e_i=e'_i`, and hence `t=s`.  Therefore distinct
translation levels have at most one accidental overlap; at the same level
the overlap is exactly the prescribed abstract overlap `E cap E'`.

Every finite abstract overlap hypergraph can be embedded this way: label its
vertices by a sufficiently separated oriented Sidon set, for example a
scaled copy of `{0,4,4^2,...}`.  Scaling makes the minimum gap arbitrarily
large without changing the law (3.2) or any `d(alpha_j)`.

For a stationary stress one can use the local extension theorem of R-188.
Its precise applicable clause says that every fair one-site law on an
oriented Sidon chart, sufficiently close to fair product, is the exact chart
marginal of one two-sided primitive finite-state Markov sign shift.  Taking
the coefficients in (3.2) small enough gives such a law.  Hence, for every
fixed finite overlap diagram and every prescribed gap bound, there are

* a mixing finite-state Markov shift `(T,mu)`,
* one fair coordinate sign `G`, and
* globally Sidon times carrying the desired shapes,

such that the joint law of the selected translates of `G` is exactly (3.2).
Stationarity supplies the same chart on every common translate.

This is stronger than an abstract polymatroid stress: it is an entropic
vector inside a genuine mixing stationary process.  The process may depend
on the finite chart, and the permitted neighborhood of product may shrink
with `M`; no one-system moving-diameter counterexample is claimed.

## 4. Audit of genuinely non-Shannon and linear-rank inequalities

Consider any fixed homogeneous information inequality

\[
 \mathcal L(Z_1,\ldots,Z_q)
 =\sum_{\varnothing\ne J\subset[q]}c_JH(Z_J)\geq0,            \tag{4.1}
\]

whose coefficients `c_J` are independent of the locations and diameters of
the shapes.

If (4.1) is a universally valid entropy inequality, then it holds on (2.2),
(3.2), and their stationary Markov realizations.  This includes every
universally valid non-Shannon inequality.  Lemma 3.1 then rules out a
conclusion asserting dependence on a coordinate set which contains no whole
`E_j`: every entropy and every conditional mutual information on such a set
has its product value.  The only additive conclusion common to all these
laws is compatible with (3.8), and (3.5)--(3.6) show that its leading
coefficient cannot uniformly exceed one.

Ingleton has a different logical status.  In mutual-information notation it
is

\[
 I(A;B\mid C)+I(A;B\mid D)+I(C;D)\geq I(A;B).                 \tag{4.2}
\]

It is valid for linear-rank entropy vectors, not for arbitrary probability
laws.  At the hard secret-sharing endpoint, take independent uniform message
bits and let every share be a linear function of the message.  Every joint
entropy is then the rank of the corresponding linear maps (in logarithmic
field units), so (4.2) and all other valid linear-rank inequalities hold.
This includes the noiseless cyclic Reed--Muller diagrams below.  Passing the
shares through independent BSC noise gives full support but destroys the
linear-rank hypothesis; a linear-rank-only inequality cannot then be used.

Thus the two possible uses of named inequalities both fail for exact reasons:

* universal Zhang--Yeung/DFZ-type entropy inequalities accept the soft law
  because it is genuinely entropic;
* Ingleton/linear-rank families accept the hard linear code and have no
  hypothesis at the full-support noisy endpoint.

No unverified displayed form of a named non-Shannon inequality is needed for
this conclusion.

## 5. Full-support noisy cyclic Reed--Muller stress

The finite-chart construction above handles arbitrary bounded overlap
diagrams.  The following family tests whether a fixed inequality can gain
strength by using several time translates.

Let `C subset F_2^N` be a cyclic linear code of dimension `k` and dual
distance `d_perp`.  Choose independent uniform codewords
`Z_1,...,Z_(r-1)` and set

\[
 Z_r=Z_1+\cdots+Z_{r-1}.                                     \tag{5.1}
\]

Pass every coordinate independently through a BSC with crossover
`0<epsilon<1/2`, obtaining `Y_1,...,Y_r`.  Every proper row collection is
independent.  At a single time the output law is (1.1) with

\[
 \theta=(1-2\varepsilon)^r,\qquad
 \delta_{r,\varepsilon}=d(\theta)>0.                         \tag{5.2}
\]

If `J subset Z/N` has `|J|<d_perp`, projection of `C` onto `J` is all of
`F_2^J`; otherwise a nonzero functional annihilating the projection would be
a dual codeword supported on `J`.  Hence the exact restricted law is

\[
 \operatorname{Law}(Y_{[r]}^J)
   =\bigotimes_{t\in J}p_{[r],\theta}.                        \tag{5.3}
\]

In particular,

\[
 \operatorname{TC}(Y_1^J,\ldots,Y_r^J)
   =|J|\delta_{r,\varepsilon}.                               \tag{5.4}
\]

More generally, let each variable in (4.1) be a block of row/time
coordinates inside `J`.  For every entropy term, (5.3) gives

\[
 H(Y_B)=\sum_{t\in J}H(Y_{B_t}(t)).                           \tag{5.5}
\]

Therefore the value of (4.1) is exactly the sum of its one-time values.  A
fixed non-Shannon inequality obtains no cross-time amplification and no
bounded time circuit before the dual-distance scale.

For the punctured cyclic Reed--Muller choice from R-131,

\[
 N=2^m-1,\qquad
 k_{m,\rho}=\sum_{j=0}^{\rho}{m\choose j},\qquad
 d^\perp\geq2^{\rho+1}.                                     \tag{5.6}
\]

Taking `rho=floor(sqrt(m))` gives

\[
 k_{m,\rho}=o(N),\qquad d^\perp\longrightarrow\infty.        \tag{5.7}
\]

Data processing from the latent linear shares gives the whole-cycle bound

\[
 \operatorname{TC}(Y_1^{\mathbb Z/N},\ldots,
                    Y_r^{\mathbb Z/N})\leq k_{m,\rho}=o(N).  \tag{5.8}
\]

Thus every fixed coordinate chart eventually consists of independent
one-time soft circuits with exactly additive local row deficit, while the
global row deficit has zero rate.  This simultaneously stress-tests full
support, cyclic stationarity, linear secret sharing, and diverging bounded
circuit scale.

## 6. Stationary Folner and moving-diameter audit

There is a useful fixed-shape consequence, but it is only an atomic entropy
statement.  Let `S subset Z` be a fixed `r`-shape whose every translate has
deficit `delta`, and put `I_N={0,...,N-1}`.  Order the edges `S+t` by
increasing `t`.  The point `max(S)+t` is private when its edge is added, so
the family is peelable.  Equation (3.8) gives

\[
 \Delta(S+I_N)\geq N\delta.                                 \tag{6.1}
\]

Since

\[
 |S+I_N|\leq N+\operatorname{diam}(S),                        \tag{6.2}
\]

one obtains

\[
 \frac{H(X_{S+I_N})}{|S+I_N|}
 \leq1-\delta\frac{N}{N+\operatorname{diam}(S)}
 \longrightarrow1-\delta.                                  \tag{6.3}
\]

The coefficients are diameter-free Shannon coefficients.  The boundary is
the explicit ratio `diam(S)/N`.

For a moving bad shape `S_m`, (6.3) is useful only on windows

\[
 N\gg\operatorname{diam}(S_m).                               \tag{6.4}
\]

The off-diagonal row limit takes `m -> infinity` first on every fixed
cylinder and only then lets the row-block length tend to infinity.  It does
not provide a common diagonal satisfying (6.4).  This is the same
moving-shape order barrier as in R-131.

The boundary statement persists for any fixed coefficient vector in (4.1).
For finite coordinate sets `A,B` of signs,

\[
 |H(X_A)-H(X_B)|\leq |A\mathbin\triangle B|.                  \tag{6.5}
\]

Hence replacing an interval calculation by its interior or cyclic version
costs at most the sum of `|c_J|` times the number of coordinates in the two
support-boundary strips.  For fixed supports this is `O(diam/N)` after
normalization; for `diam=diam(S_m)` it is not uniform in `m`.  Summing a
valid local inequality over translates merely sums nonnegative one-chart
values, and the stationary Markov/RM stresses show that no hidden negative
bulk term appears.

Finally, (6.1) concerns deficit from the product of **all atomic sites**.  It
does not isolate cross-role total correlation.  The exact decomposition is

\[
 |[r]\times J|-H(Y_{[r]}^J)
 =\sum_{i=1}^r\bigl(|J|-H(Y_i^J)\bigr)
  +\operatorname{TC}(Y_1^J,\ldots,Y_r^J).                    \tag{6.6}
\]

In a zero-entropy factor, the first term on the right can absorb a linear
atomic saving, while the last term is only `o(|J|)`.  Equation (5.8) is the
finite-code version of exactly this cancellation.

## 7. Zero Pinsker rate and the absence of lower-order correlation

After the deterministic-tail reduction, every relevant finite partition has
zero entropy rate.  Every normalized entropy vector of finitely many such
row blocks therefore tends to the zero polymatroid.  A homogeneous Shannon
or non-Shannon inequality gives only `0 >= 0` at the rate scale.  Its finite
block remainder can be positive and unbounded, but R-131 proves it is
sublinear, and Sections 5--6 show that a fixed finite-variable inequality
does not localize it.

If an information inequality produced a genuine order drop, it would have to
give, for some proper-role coordinate sets `U,V,W`, a fixed bound

\[
 I(X_U;X_V\mid X_W)\geq c>0.                                 \tag{7.1}
\]

When `U union V union W` contains no whole listed edge, Lemma 3.1 makes its
law product, so the left side is exactly zero.  In the Reed--Muller stress the
same is true on every bounded chart below `d_perp`.  If the sets in (7.1)
contain a whole `r`-edge, the statement has not lowered the order.  Pinsker's
inequality can then turn a KL gap into a correlation only on that complete
edge or on an equally large conditional coalition, not on fewer roles.

Therefore no tested genuinely non-Shannon inequality survives to the step
requested by the multiple-mixing argument.  The exact frontier is a theorem
which uses the common cyclic graph origin to standardize a moving complete
coalition; finite entropy geometry, exact shape overlaps, stationarity, full
support, and linear secret-sharing structure do not supply it.

## 8. Scope

This note proves a mechanism no-go, not a counterexample to Rokhlin's
multiple-mixing conjecture.

* The laws (2.2) and (3.2) are exact full-support finite laws.
* For sufficiently small fixed coefficients, every fixed globally Sidon
  chart has an exact mixing finite-state Markov realization by R-188.
* The noisy Reed--Muller family is cyclic finite-volume and its system changes
  with the code length.
* None of these constructions is asserted to be one fixed mixing
  zero-entropy `Z`-system with a bad escaping off-diagonal row.

What they prove is exactly that a finite-variable inequality whose
coefficients ignore the moving diameters cannot manufacture the missing
one-generator provenance or a bounded lower-order circuit.
