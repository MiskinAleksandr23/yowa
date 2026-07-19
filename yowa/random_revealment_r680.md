# R-680: stationary random revealment and the tight-radius barrier

## Status and outcome

This branch does **not** prove that qualitative twofold mixing implies mixing
of all orders.  It does prove a new robust, origin-sensitive stopping lemma.
The lemma applies to an arbitrary randomized adaptive decision tree which
queries a fixed finite name in rooted copies of one orbit.  The tree may
depend on the whole signed gap word, may have arbitrarily many leaves, and
may use an arbitrary stopping rule.  There is no tree-size or leaf-count
loss.

For a fixed query radius `R`, compare the actual `r` rooted views of one
source with `r` independent copies of the same stationary name process.  If
`B_R` is the event that the tree either touches every role or queries an
offset of modulus greater than `R`, then its stopped output obeys

\[
 d_{\rm TV}(P_m^Z,Q^Z)
 \leq {P_m(B_R)+Q(B_R)\over2}
      +\sum_{i=1}^r
       d_{\rm TV}\bigl((P_m)_{-i,R},Q_{-i,R}\bigr).       \tag{0.1}
\]

Every proper stopped path is assigned to one canonical role which it omits.
All paths assigned to role `i`, including their stopped outputs and external
randomness, form one sub-Markov kernel of the fixed `(-i)` block.  Total
variation contraction gives one error for that omitted role, not one error
per leaf.  This is the point missing from a naive union bound.

At a least failed order, each error on the right of (0.1) tends to zero in
the ordinary row limit for every **fixed** `R`.  Therefore a stopped detector
with persistent advantage and negligible full-role probability must have a
non-tight physical query radius.  If its radius were uniformly tight, a
fixed finite `R`, one omitted role, and then one fixed block atom would give
a persistent correlation on `r-1` orbit clusters.  That would contradict
minimality.  The order of limits is always `m -> infinity` with `R` fixed,
followed by `R -> infinity` under an explicit uniform-tightness estimate.
No moving reader is ever passed through qualitative mixing.

The missing assertion is the existence of a **defect-selective, proper-stop,
uniformly tight** revealment scheme for every hypothetical least-order bad
row.  Nothing here supplies it.  Pure-top XOR puts every likelihood and Doob
jump at the final reveal.  Auxiliary orbit queries can avoid the final role
only by letting their physical radius escape; literal Bernoulli collisions
and zero-entropy prediction explain two different ways this can happen.
Thus the missing assertion is target-sufficient/theorem-strength, not a
consequence of optional stopping, Efron--Stein, or OSSS.

## 1. Conventions and the least-order row

For probability laws `alpha,beta` on the same measurable space, use

\[
 d_{\rm TV}(\alpha,\beta)
   :=\sup_E|\alpha(E)-\beta(E)|
    ={1\over2}|\alpha-\beta|(\Omega).                \tag{1.1}
\]

For a signed finite measure, `|.|` denotes its total variation norm.
Consequently a Markov or sub-Markov kernel contracts the half-norm in
(1.1).  If `0 <= h <= 1`, then

\[
 |\alpha h-\beta h|\leq d_{\rm TV}(\alpha,\beta),    \tag{1.2}
\]

whereas for `|h| <= 1` the right side is
`2 d_TV(alpha,beta)`.

Let `T` be an invertible probability-preserving transformation on
`(X,B,mu)`.  An arbitrary signed pairwise-separated `r`-row is

\[
 \mathbf t_m=(t_{1,m},\ldots,t_{r,m})\in\mathbb Z^r,
 \qquad
 \min_{i\ne j}|t_{i,m}-t_{j,m}|\longrightarrow\infty. \tag{1.3}
\]

No role is assumed earliest, latest, positive, or equal to zero.  A common
translation of all `t_(i,m)` changes none of the laws below.  Invertibility
is used only to permit negative query offsets.

If twofold mixing failed to imply all finite orders, choose the least failed
arity `r>=3`.  Then `T` mixes at every arity smaller than `r`.  In the
measurable-set formulation, a failure is witnessed by fixed sets
`A_1,...,A_r`; take `P` to be their finite common refinement.  The bounded-
function formulation reduces to the same situation by fixed simple-function
approximation, with a uniform error under all translates.  Thus one may use
one finite partition `P` with alphabet `A`, fixed bounded functions of its
zero-coordinate symbol, and a row (1.3).  Equivalently, for every proper
`S subsetneq [r]`, every collection of fixed finite blocks centered at the
roles has product law in the ordinary limit.  This last assertion is proved
explicitly in Section 2; no rate is assumed.

## 2. The exact common-origin experiment

Write

\[
       X_n(x):=P(T^n x)\in A,\qquad n\in\mathbb Z,   \tag{2.1}
\]

and let `nu` be the law on `A^Z` of the stationary name process
`(X_n)_(n in Z)`.

For row `m`, define `r` rooted views of the **same** orbit by

\[
 Y^{(m)}_{i,u}(x):=X_{t_{i,m}+u}(x),
 \qquad i\in[r],\ u\in\mathbb Z.                    \tag{2.2}
\]

Let `P_m` be their joint law on `(A^Z)^r`.  The comparison law is exactly

\[
                 Q:=\nu^{\otimes r}.                \tag{2.3}
\]

Thus `Q` does **not** replace each rooted view by iid symbols.  It preserves
the complete temporal dependence within each view and only makes the `r`
source copies independent.  This distinction is essential for arbitrary
zero-entropy or long-memory processes.

For `S subseteq [r]` and `R>=0`, put

\[
 \mathcal Y_{S,R}
   :=\sigma(Y_{i,u}:i\in S,\ |u|\leq R),             \tag{2.4}
\]

and denote the corresponding finite block marginals by `(P_m)_(S,R)` and
`Q_(S,R)`.  Set

\[
 \delta_{m,S}(R)
   :=d_{\rm TV}((P_m)_{S,R},Q_{S,R}).                \tag{2.5}
\]

### Lemma 2.1 (ordinary fixed-radius face convergence)

If `T` mixes at every arity at most `s` and `|S|<=s`, then for every fixed
finite `R`,

\[
                    \delta_{m,S}(R)\longrightarrow0 \tag{2.6}
\]

along the ordinary limit (1.3).

#### Proof

The block

\[
       B_R(x)=(X_u(x))_{|u|\leq R}\in A^{2R+1}       \tag{2.7}
\]

is one fixed finite-valued observable.  The marginal in (2.5) is the law of
`(B_R o T^(t_(i,m)))_(i in S)`.  Mixing of arity `|S|` makes the probability
of every fixed block rectangle converge to the product probability.  There
are finitely many atoms, so the sum of their absolute errors, hence total
variation, tends to zero.  The finiteness also makes the convergence uniform
over all tests of these fixed blocks, including row-dependent decision
rules.  The proof says nothing about `R=R_m -> infinity`.  `square`

For a least failed arity `r`, (2.6) is available for every proper `S`.  In
particular it is available for all maximal faces `S=[r]\{i}` used below.

## 3. The tight-radius stopped-transcript theorem

A randomized rooted revealment algorithm `D_m` has an external seed `U`,
with the same seed law under `P_m` and `Q` and independent of the input in
both experiments.  At each finite step it
chooses a query `(i,u) in [r] x Z` as a measurable function of `U`, the
signed gap word `(t_(j,m)-t_(1,m))_j`, and the previous queries and answers.
It then observes `Y_(i,u)`.  It stops after finitely many queries almost
surely under both laws and returns an output `Z_m` in an arbitrary standard
Borel space which is measurable with respect to the stopped transcript and
`U`.  Repeated queries cause no difficulty.  This definition
includes randomized pivots, independent clocks, depth-first or breadth-first
search, and stopping times tied to the ordered gaps.

Let

\[
 S_m=\{i:\hbox{role }i\hbox{ was queried at least once}\},\qquad
 C_m=\max\{|u|:(i,u)\hbox{ was queried}\},           \tag{3.1}
\]

with `C_m=0` for an empty transcript.  Define

\[
 F_m=\{S_m=[r]\},\qquad
 B_{m,R}=F_m\cup\{C_m>R\}.                           \tag{3.2}
\]

The probabilities of these events under the two input laws are written
`P_m(B_(m,R))` and `Q(B_(m,R))`.

### Theorem 3.1 (canonical-omission stopping bound)

For every `m`, every `R>=0`, and every algorithm above,

\[
\boxed{
 d_{\rm TV}\bigl(\mathcal L_{P_m}(Z_m),
                   \mathcal L_{Q}(Z_m)\bigr)
 \leq {P_m(B_{m,R})+Q(B_{m,R})\over2}
      +\sum_{i=1}^r\delta_{m,-i}(R). }
                                                               \tag{3.3}
\]

Here `-i=[r]\{i}`.  The same estimate holds with the complete stopped
transcript as output.

#### Proof

On a path outside `B_(m,R)`, the visited role set `S` is proper and every
answer lies in the fixed blocks (2.4).  Assign this path to the canonical
omitted role

\[
                  \iota(S):=\min([r]\setminus S).   \tag{3.4}
\]

For fixed `i`, let `G_i` be the union of all good stopped paths assigned to
`i`.  An honest adaptive path is determined by its seed and the answers it
actually queried.  More formally, run the algorithm until it stops, and
kill the run if it requests role `i` or an offset outside `[-R,R]`; on a
surviving stop, retain it exactly when (3.4) assigns its visited set to `i`.
At every finite step this simulation is measurable in the sigma-field
generated by `U` and the fixed `(-i)` blocks.  Almost-sure finite stopping
and a countable
union over stopping depths show that `G_i`, its stopped output, and its
restricted output law have the same measurability.  Integrating over `U`
gives one common sub-Markov kernel

\[
 K_i:A^{(2R+1)(r-1)}\rightsquigarrow\mathcal Z     \tag{3.5}
\]

such that the output sublaws on `G_i` are `(P_m)_(-i,R) K_i` and
`Q_(-i,R) K_i`.  Although the canonical omitted role depends on the
transcript through `S`, (3.4) partitions the paths first; it creates no
mixture weight and no leaf factor.  Sub-Markov contraction gives

\[
 {1\over2}\left|(P_m)_{-i,R}K_i-Q_{-i,R}K_i\right|(\mathcal Z)
       \leq\delta_{m,-i}(R).                         \tag{3.6}
\]

The bad output sublaws have masses `P_m(B_(m,R))` and `Q(B_(m,R))`, so half
the total variation of their difference is at most half the sum of those
masses.  Sum the `r+1` signed submeasure differences and apply the triangle
inequality.  This proves (3.3).  `square`

The proof supplies the `sum_i` in (3.3), not a maximum: different branches
may omit different roles, and the resulting submeasure differences need not
have aligned signs.  A sum over all `2^r-1` proper coalitions or over leaves
is unnecessary because the canonical assignment combines them into `r`
sub-Markov kernels.  There are no path-count or seed-mixture weights.

### Corollary 3.2 (persistent detection forces full reveal or radius escape)

At a least failed arity, suppose

\[
 \liminf_m d_{\rm TV}(\mathcal L_{P_m}(Z_m),
                       \mathcal L_{Q}(Z_m))\geq\epsilon>0. \tag{3.7}
\]

Then for every fixed `R`,

\[
 \liminf_m\{P_m(B_{m,R})+Q(B_{m,R})\}\geq2\epsilon. \tag{3.8}
\]

In particular, if

\[
        P_m(F_m)+Q(F_m)\longrightarrow0,             \tag{3.9}
\]

then for every fixed `R`,

\[
 \liminf_m\{P_m(C_m>R)+Q(C_m>R)\}\geq2\epsilon.     \tag{3.10}
\]

This asserts only non-tightness.  It gives no bound comparable to the
minimum row gap.  A zero-entropy decoder could have radius tending to
infinity while remaining `o(min gap)`, whereas the Bernoulli collision in
Section 7 uses a radius equal to a gap.

#### Proof

Fix `R` first.  Lemma 2.1 sends every term in the finite sum in (3.3) to
zero.  Rearranging gives (3.8), and the union bound with (3.9) gives (3.10).
No `R=R_m` is inserted into (2.6).  `square`

### Corollary 3.3 (the exact uniform-tightness criterion)

If (3.9) holds and

\[
 \lim_{R\to\infty}\limsup_{m\to\infty}
 \{P_m(C_m>R)+Q(C_m>R)\}=0,                          \tag{3.11}
\]

then

\[
 d_{\rm TV}(\mathcal L_{P_m}(Z_m),
             \mathcal L_{Q}(Z_m))\longrightarrow0.  \tag{3.12}
\]

Indeed, take `limsup_(m->infinity)` in (3.3) with `R` fixed, and only then
send `R` to infinity using (3.11).  This is the sole reader-limit exchange
in the report, and (3.11) is its uniform estimate.

If `0<=Z_m<=1` and

\[
 |E_{P_m}Z_m-E_QZ_m|\geq\rho,                        \tag{3.13}
\]

then (1.2) gives `epsilon=rho` in (3.7).  If `|Z_m|<=1`, it gives
`epsilon=rho/2`.

## 4. Why tightness really gives a fixed lower-order witness

The use of total variation in (3.3) is not hiding a moving-reader limit.
For fixed `R`, the maximal proper block has

\[
             N_R=|A|^{(2R+1)(r-1)}                  \tag{4.1}
\]

atoms.  If along a subsequence

\[
       \delta_{m,-i}(R)\geq\eta>0,                  \tag{4.2}
\]

then

\[
 \sum_{a}|(P_m)_{-i,R}(a)-Q_{-i,R}(a)|\geq2\eta.    \tag{4.3}
\]

Some atom has discrepancy at least `2 eta/N_R`.  There are finitely many
atoms and finitely many omitted roles, so after a further subsequence both
`i` and the atom `a=(a_j)_(j!=i)` are fixed.  Its indicator is the rectangle

\[
 \prod_{j\ne i}
  1_{\{B_R\circ T^{t_{j,m}}=a_j\}},                 \tag{4.4}
\]

made of fixed block functions on the fixed proper role set.  Equation (4.2)
therefore yields an ordinary, fixed-witness `(r-1)`-cluster correlation
defect of size at least `2 eta/N_R`.  Lower-order mixing forbids it.

This also describes the exact strength of Corollary 3.3.  Uniform tightness
lets one choose a fixed `R` carrying positive stopped advantage; (3.3) then
forces (4.2), and finiteness freezes (4.4).  Pointwise finiteness of every
`C_m`, or merely `C_m=o(min gap_m)`, does not choose such an `R` and is not
enough without a mixing rate.

## 5. Pure-top XOR and randomized stopping

Let `Q` be fair product measure on `{-1,+1}^r` and, for `|rho|<=1`, put

\[
 P_\rho(x)=2^{-r}\left(1+\rho H(x)\right),\qquad
 H(x)=\prod_{i=1}^r x_i.                             \tag{5.1}
\]

Every proper marginal of `P_rho` equals the corresponding marginal of `Q`,
the top moment is `E_(P_rho)H=rho`, and

\[
             d_{\rm TV}(P_\rho,Q)={|\rho|\over2}.    \tag{5.2}
\]

The likelihood is `L=1+rho H`.  For any randomized adaptive tree which
queries whole role symbols, condition on its external seed.  Every proper
leaf is a cylinder in a proper role set, hence

\[
 E_Q(L\mid\hbox{stopped transcript})=1              \tag{5.3}
\]

there.  If a full leaf records all answers, its conditional likelihood is
`1+rho H`.  Thus

\[
 E_Q(L-1\mid\hbox{transcript})
       =1_{F_{\rm full}}\rho H.                      \tag{5.4}
\]

The event that role `i` is the last new role queried is decided before the
answer of role `i` is seen and is measurable in the other `r-1` roles and
the seed.  Therefore its probability is the same under `P_rho` and `Q`.
Summing over the possible last roles gives

\[
 P_\rho(F_{\rm full})=Q(F_{\rm full}),\qquad
 d_{\rm TV}(P_\rho^{\rm transcript},Q^{\rm transcript})
 ={|\rho|\over2}Q(F_{\rm full}).                     \tag{5.5}
\]

Consequently an exponential-clock reveal, a random pivot, or a gap-weighted
random permutation only changes which role is last.  Stopping strictly
before the last role gives zero advantage; reaching the last role retains
the full interaction.  The scalar terminal energy may be allocated among
physical labels, but its vector is still top-order.  This exact full-reveal
part overlaps R-102, R-393, and R-648; it is included here as the sharp
adversarial audit, not claimed as the new R-680 lemma.

Under `P_rho`, for every proper `S`,

\[
                  E_{P_\rho}(H\mid X_S)=\rho.        \tag{5.6}
\]

Hence the Doob martingale of `H-rho` is zero until the final reveal and then
jumps to `H-rho`.  Its expected (equivalently, predictable total) quadratic
variation is `1-rho^2`.  Averaging
over reveal permutations assigns `(1-rho^2)/r` to each possible terminal
role but produces no proper-role conditional expectation.

## 6. Efron--Stein and OSSS under dependence

There are three different operations which must not be conflated.

1. Independently resampling one role is law-preserving under the product
   comparison `Q`, but generally not under the actual row law.
2. Conditional heat-bath resampling is law-preserving under the actual law,
   but its coordinate projections need not tensorize and may have no
   uniform spectral gap.
3. Doob martingale orthogonality is always valid, but (5.6) shows that all
   its energy can occur at the final top-order jump.

The soft parity family makes the second failure exact.  Let

\[
 E_i f=E_{P_\rho}(f\mid X_{-i}),\qquad
 \mathcal L=\sum_{i=1}^r(I-E_i),\qquad
 \mathcal E(f)=\langle f,\mathcal Lf\rangle
             =\sum_i\|f-E_i f\|_2^2.                \tag{6.1}
\]

For `f=X_1`,

\[
             \operatorname {Var}(f)=1,
 \qquad \mathcal E(f)=1-\rho^2.                     \tag{6.2}
\]

Thus the product-measure Efron--Stein inequality with constant one is false
for every nonzero `rho`.

There is an exact sharp replacement.  For `S subseteq[r]`, write
`chi_S=product_(i in S)X_i`.  If `i in S`, then

\[
 E_i\chi_S=\rho\chi_{S^c},                           \tag{6.3}
\]

while if `i notin S`, `E_i chi_S=chi_S`.  The mutually orthogonal
complementary Walsh pairs `span{chi_S,chi_(S^c)}` are invariant under the
operator in (6.1), since, for `s=|S|`,

\[
 \mathcal L\chi_S=s(\chi_S-\rho\chi_{S^c}),\qquad
 \mathcal L\chi_{S^c}=(r-s)(\chi_{S^c}-\rho\chi_S). \tag{6.4}
\]

Its characteristic polynomial on that pair is

\[
 z^2-rz+(1-\rho^2)s(r-s).                            \tag{6.5}
\]

For `|rho|<1`, the sharp nonzero spectral gap is therefore

\[
 \lambda_r(\rho)
 ={r-\sqrt{(r-2)^2+4(r-1)\rho^2}\over2},             \tag{6.6}
\]

attained at `s=1` or `r-1`, and

\[
 \operatorname {Var}_{P_\rho}(f)
       \leq {1\over\lambda_r(\rho)}\mathcal E(f).  \tag{6.7}
\]

The constant equals one only at `rho=0` and diverges as `|rho| -> 1`.  At
hard parity, every coordinate is determined by the others and the
heat-bath chain has zero gap.  This audits any dependent OSSS proposal:
the product resampling proof is unavailable, its conditional-resampling
replacement already contains the full top interaction in its constant, and
even a finite positive constant would bound energy rather than create a
fixed lower-order coefficient.

## 7. Exact Bernoulli common-origin collision lemma

The query radius in Theorem 3.1 is not an artificial bookkeeping device.
For an iid source it exactly measures when a proper-role algorithm can first
notice that the role streams share one physical origin.

Let `(Z_n)_(n in Z)` be iid with any alphabet law `p`, fix distinct roots
`d_1,...,d_r`, and put

\[
       Y_{i,u}=Z_{d_i+u}.                             \tag{7.1}
\]

Compare this common-source family with independent iid role streams.  A
cross-role physical collision occurs when two queried pairs `(i,u)` and
`(j,v)`, `i!=j`, satisfy

\[
                         d_i+u=d_j+v.                \tag{7.2}
\]

### Lemma 7.1 (coupling until the first origin collision)

Every adaptive randomized query tree admits a coupling of its actual and
independent-copy transcripts under which they agree up to the first query
which creates (7.2).  Hence for every stopped output,

\[
 d_{\rm TV}(P^Z,Q^Z)
 \leq \Pr(\hbox{a cross-role physical collision is queried}). \tag{7.3}
\]

The probability on the right is computed from the common pre-collision
transcript law.  Moreover every collision between roles `i,j` satisfies

\[
 \max\{|u|,|v|\}\geq {|d_i-d_j|\over2},              \tag{7.4}
\]

by the triangle inequality.  Thus in a pairwise-separated Bernoulli row,
common-origin detection without all roles has radius comparable to a gap
whenever it works by a literal address collision.

#### Proof

Cache repeated queries within one role.  As long as (7.2) has not occurred,
every newly queried common-source address and every newly queried
independent-copy coordinate is fresh.  Draw one new `p`-symbol and give it
to both experiments.  Their histories, and therefore their next adaptive
queries, agree.  The decision to make the first colliding query is made from
this common history before its answer is seen.  On paths with no collision,
the complete stopped transcripts and outputs coincide.  The coupling bound
for total variation gives (7.3).  `square`

For fair signs and roots `(0,5,12)`, the proper two-role queries `(1,0)` and
`(2,-5)` hit the same physical site.  Equality of their answers has
probability one under the common source and `1/2` under independent copies,
so its output TV is exactly `1/2`.  Its radius is five.  This detects the
universal diagonal consistency of the source, not a top-order defect, and
it produces no separated lower-order correlation.  It shows concretely why
an origin-sensitive stopping rule can evade Corollary 3.3 only through
moving physical offsets.

For a general discrete alphabet law `p`, the same equality test has TV
`1-sum_a p(a)^2`.  The collision bound (7.4) is sharp up to integer rounding
by splitting the root gap between the two offsets.

For non-Bernoulli systems, distinct physical addresses need not be
independent, so Lemma 7.1 is a stress lemma rather than an input to the
general theorem.  In a zero-entropy mixing name, an escaping but sub-gap
window may predict a root without any literal collision.  Theorem 3.1
allows both phenomena by concluding non-tightness and nothing stronger.

## 8. Literal one-row compilers

Abstract XOR is not the only obstruction.  The following constructions
really are graph rows of invertible all-orders-mixing `Z`-actions.

### Proposition 8.1 (universal typed Bernoulli compiler)

Let `lambda` be any probability law on
`A_1 x ... x A_r`, and let `d_1,...,d_r` be any distinct signed integers.
Take the two-sided Bernoulli shift whose iid site vector
`V_n=(V_(n,1),...,V_(n,r))` has law `lambda`.  For role `i`, define the fixed
cylinder reader

\[
                 f_i(x):=V_{-d_i,i}(x).              \tag{8.1}
\]

With the convention `f o T^d` shifts its read address by `d`,

\[
          (f_i\circ T^{d_i})_{i=1}^r
              =(V_{0,i})_{i=1}^r\sim\lambda.        \tag{8.2}
\]

Thus every finite law, including hard or soft pure-top XOR, occurs at any
one prescribed signed off-diagonal tuple inside a Bernoulli automorphism.
The readers depend on that finite tuple through their cylinder offsets.
This construction does not realize an escaping sequence of tuples with one
fixed family of readers.

### Proposition 8.2 (homogeneous primitive Markov compiler)

There is also a scalar, same-reader realization of soft parity.  Normalize
an arbitrary finite signed shape to

\[
              D=\{0=d_1<\cdots<d_r=K\},             \tag{8.3}
\]

and fix `0<|rho|<1`.  On states
`x=(x_0,...,x_(K-1)) in {-1,+1}^K`, append `z` with probability

\[
 p_\rho(z\mid x)
 ={1\over2}\left(1+\rho z
      \prod_{d\in D\setminus\{K\}}x_d\right).       \tag{8.4}
\]

Both transitions are strictly positive.  The uniform `K`-block law is
stationary: for a fixed target block, summing over the predecessor symbol
`x_0` cancels the interaction because `0 in D`.  Every target state can be
reached from every initial state in exactly `K` steps by appending its word,
so the `K`th transition matrix power is strictly positive.  The two-sided
stationary Markov shift is therefore mixing of all orders.

The exact transition floor is

\[
                       \min_{x,z}p_\rho(z\mid x)
                            ={1-|\rho|\over2}.        \tag{8.5}
\]

Under the stationary law, sum out the unselected coordinates in the uniform
old block.  The selected scalar symbols have exactly

\[
 \Pr((X_d)_{d\in D}=x)
       =2^{-r}\left(1+\rho\prod_{d\in D}x_d\right).  \tag{8.6}
\]

This is the `q=2` case of the primitive quasigroup compiler already present
in R-648.  It is repeated here because it checks the stronger homogeneous
literal-origin objection: neither finite memory, positivity, aperiodicity,
stationarity, nor using the same scalar name rules out a top-only law on one
chosen shape.  Its memory `K` grows with the shape diameter; one fixed chain
does not provide a persistent bad row.

## 9. What random gap revealment can and cannot do

Consider any scheme which reveals centers or surrounding name symbols in an
order chosen from the signed gaps.

* If it only queries the role symbols, (5.3)--(5.5) show that XOR is invisible
  until all roles are touched.
* If it queries auxiliary orbit symbols but its physical radius is uniformly
  tight, Theorem 3.1 turns any persistent proper-stop advantage into the
  fixed lower-order witness (4.4).
* If it uses gap-sized collision queries, Lemma 7.1 shows that it may detect
  common origin with fewer roles, but this detects a zero physical gap and
  has no top-defect selectivity.
* If its radius merely tends to infinity more slowly than the row gaps,
  qualitative mixing supplies no uniform block estimate.  Zero-entropy
  systems make this a real obstruction, not a technicality.
* Optional stopping of a likelihood, posterior, or Doob martingale preserves
  expectation but supplies no radius tightness.  In XOR the stopped score is
  exactly supported on the full-reveal event.

Thus stationary randomization solves neither compactness nor deconditioning.
It cleanly separates the only three possibilities: full coalition, fixed
proper block, or moving physical reader.

## 10. Exact remaining assertion and strength

Here is the first sufficient statement not proved by this branch.

### Defect-selective tight proper-revealment assertion

For every least-order bad finite-name row with fixed defect `rho>0`, there
are rooted algorithms and outputs `0<=Z_m<=1`, and a constant
`c(r,rho)>0`, such that

\[
 \liminf_m|E_{P_m}Z_m-E_QZ_m|\geq c(r,\rho),         \tag{10.1}
\]

\[
             P_m(F_m)+Q(F_m)\longrightarrow0,        \tag{10.2}
\]

and

\[
 \lim_{R\to\infty}\limsup_{m\to\infty}
   \{P_m(C_m>R)+Q(C_m>R)\}=0.                        \tag{10.3}
\]

Theorem 3.1 makes (10.1)--(10.3) inconsistent with lower-order mixing, so a
universal proof of this assertion would close the all-orders problem by
least-order induction.  It has not been derived from twofold mixing and is
not claimed equivalent to the target in isolation; it is a target-sufficient
extra theorem.  XOR and Propositions 8.1--8.2 show that it cannot follow from
one finite law, one finite graph row, stationary finite memory, or a generic
decision-tree/OSSS identity.  Lemma 7.1 shows that arbitrary origin detection
is too weak: (10.1) must isolate the top defect while canceling universal
same-source collisions.

No all-`r` induction or measurable-set extension is claimed because the
assertion is open.  The proved Theorem 3.1 itself is valid for every fixed
finite `r>=2`, every invertible pmp action, every signed row, and every fixed
finite name.  In the least-failure application it uses ordinary lower-order
mixing at each proper arity and no decay rate.

## 11. Mechanism and overlap audit

The part counted as new is the **common-origin, fixed-radius, canonical-
omission TV theorem** (3.3), together with its exact non-tightness and fixed-
atom consequences.  The following borders are explicit.

* **R-102 / R-393.**  Their exact pure-top full-reveal and coordinatewise
  localization identities imply (5.3)--(5.4) in the exact proper-product
  model.  R-680 does not count those identities as new.  Equation (3.3) is
  robust under approximate proper marginals, arbitrary auxiliary orbit-name
  queries, row-dependent stopping trees, and gives a physical-radius escape
  alternative with only `r` face errors.
* **R-648 / R-650.**  R-648 allocates terminal quadratic energy by Shapley
  averaging; R-650 transports terminal flux by priorities and Palm mass
  transport.  R-680 neither allocates energy nor moves occurrence mass.  It
  groups stopped output submeasures by an omitted role and contracts total
  variation.  Its frontier—moving reader complexity—is compatible with
  theirs.
* **R-677.**  The chronological last Hellinger jump is another form of the
  duplicate full-reveal fact.  R-680 uses no square-root likelihood budget
  and permits arbitrary, nonchronological adaptive queries.
* **R-670 / R-624.**  Norm-precompact readers make qualitative mixing uniform;
  zero-entropy remote predictors make moving readers unavoidable.  R-680
  supplies one concrete finite-name compactness condition—uniform tightness
  of query radius—and an exact stopped-output estimate.  It does not infer
  that tightness.
* **R-678.**  The neighboring reserved branch studies ordered-gap crossing
  flux and mass transport.  No crossing count, interval flux, or Palm
  operation appears here; the gap word is merely allowed as side information
  to the decision rule.

The comparisons with replica trees, finite diagrams, and finite automata are
completed in Section 12 after inspecting their exact registered scopes.

## 12. Further registry boundary audit

* **R-036 / R-214 replica trees.**  R-036 symmetrizes a growing finite
  catalogue of mutually separated rows and obtains an empirical directing
  kernel whose moving conditioning need not live in the fixed anchor.
  R-214 puts independent row copies on hypergraph edges and loses uniform
  integrability in the vertex likelihoods.  Theorem 3.1 performs neither
  amplification: `Q` is only the exact independent-copy comparison
  experiment, and no independent branch is asserted to retain the defect.
* **R-398 finite diagrams.**  Its balanced de Bruijn/Eulerian theorem and
  primitive noisy recurrence already show that fixed finite diagrams and
  selected parity shapes are realizable.  Proposition 8.2 is deliberately
  an overlapping scalar stress, not new positive content.  R-680's new
  statement is instead the stopped-transcript inequality across an
  arbitrary row-dependent family, conditional on one fixed physical
  radius.
* **R-624 moving readers.**  Its zero-entropy causal relays demonstrate that
  prediction radii may escape without a rate.  This is exactly the branch
  left open by (3.10); R-680 neither truncates nor interchanges those moving
  relays.
* **R-660 finite predictive automata.**  A fixed finite automaton or bounded
  regenerative bridge rank telescopes to finitely many fixed readers.  A
  revealment tree confined to one fixed finite-name radius is likewise a
  finite input experiment, even if its syntactic tree is huge, and (3.3)
  kills it directly.  Allowing the queried radius or name complexity to grow
  leaves the fixed-automaton regime and is precisely the unresolved escape.

Accordingly, Theorem 3.1 is a narrow new origin-sensitive lemma, not a new
solution mechanism disguised from a prior full-reveal, compact-reader,
replica, diagram, or finite-state result.

## 13. Checker

`verify_r680_random_revealment.py` uses exact rational arithmetic to verify:

1. every proper marginal and every preterminal conditional parity mean;
2. the exact adaptive full-reveal transcript formula (5.5);
3. the canonical-omission subprobability contraction in a non-pure-top law;
4. failure of unit Efron--Stein and the exact characteristic polynomial
   (6.5), with the closed spectral gap (6.6);
5. stationarity, positivity, `K`-step primitivity, and exact selected law for
   the homogeneous Markov compiler;
6. the arbitrary-signed typed Bernoulli address ledger; and
7. zero TV before, and TV `1/2` at, a fair Bernoulli common-origin collision.

Run:

```text
python3 verify_r680_random_revealment.py
python3 -m py_compile verify_r680_random_revealment.py
```

The script prints `all R-680 random-revealment checks passed` on success.
