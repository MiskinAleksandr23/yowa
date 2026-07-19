# R-653 — Nonmonotone margin fusion, convex transport, and the joint-cost wall

**Status.**  The finite atom problem has a sharp solution, but it does not
close the infinite fusion.  If topology is ignored, the whole finite join of
all old and new predictors can be moved to one unused product coordinate.
Every protected deletion loss then becomes zero, so old predictors may move
completely nonmonotonically and every finite weighted margin potential can be
decreased.  With a finite two-sided topology control present, the least cost
of the same operation is an explicit multi-marginal optimal-transport LP.
For Hamming control cost it is exactly

\[
 \sum_z P(Z=z)\operatorname {TV}
       \bigl(\mathcal L(D\mid Z=z),\mathcal L(D)\bigr).             \tag{0.1}
\]

Here `D` is the joined topology-control label and `Z` is the entire payload,
not a list of its one-dimensional margins.

This exact theorem identifies the first failed step.  For independent fair
signs `A,B` and the hard secret `C=AB`, each of `A` and `B` is independent of
the control `C`, but moving the joint payload `(A,B)` to a fresh coordinate
must change the `C`-label on probability at least `1/2`.  For an order-`q`
quasigroup secret the cost is `1-1/q`; a soft mixture has cost
`theta(1-1/q)`.  Thus preservation of every separate margin does not imply a
cheap joint correction.  This remains true when all old predictor labels are
allowed to move jointly.

There is a genuinely nonmonotone **conditional** infinite fusion below.
Nested chart neighborhoods of diameter `1/(s+1)`, rather than nested
physical reservoirs or pointwise old codes, preserve the old deletion
margins.  Their path-length bound is deliberately nonsummable, yet their
diameters force convergence in a complete two-sided automorphism metric.  A
singleton block is assigned to every integer in a tail, with tolerance
`epsilon_s=1/log(s+2)`, so there are no time gaps and no summable
zero-entropy error ledger.  If the required prescribed-time local extension
is legal at every stage, the limit is one invertible generating product
chart satisfying the full deletion-tail property.  The shared-source
argument then proves every finite mixing order along arbitrary signed
pairwise-separated rows.

Twofold mixing does not provide that local extension.  After the current
chart neighborhood and finite joint target have been frozen it supplies a
finite eventual threshold.  In the no-gap schedule the next time is already
fixed, while the next threshold depends on the correction just made.  The
transport LP shows that componentwise margins cannot replace the missing
joint estimate; hard parity is the exact finite countermodel.  Convex
Birkhoff/Sinkhorn relaxation also does not help: its zero minimizer is the
independent-averaging Markov kernel, not a graph.  On the four-point square
the relaxed deletion energy is `0`, whereas every permutation has energy at
least `1`.

Accordingly no one-chart theorem for an arbitrary mixing automorphism, and
no unrestricted implication from twofold to multiple mixing, is claimed.
The strongest unconditional result is the atomwise transport theorem with
its exact cost.  The first false proposed inference is

\[
 \text{small separate old/new margins}
 \quad\Longrightarrow\quad
 \text{small joint chart-correction cost}.                         \tag{0.2}
\]

The checker `verify_r653_nonmonotone_fusion.py` verifies the finite parity,
quasigroup, Birkhoff, weighted-escape, scalar-trading, and inverse-control
ledgers using exact rational arithmetic.

---

## 1. Product charts and deletion losses

Work on the standard atomless product space

\[
 \Omega=[0,1]^{\mathbb N},\qquad
 \mathcal U_i=\sigma(u_i),\qquad
 \mathcal C_i=\bigvee_{j\ne i}\mathcal U_j.                       \tag{1.1}
\]

A product chart on a standard atomless probability space
`(X,B,mu)` is an isomorphism with this reference product.  After fixing one
reference identification, charts are represented by

\[
 G=\operatorname {Aut}(\Omega,\lambda^{\mathbb N}).                 \tag{1.2}
\]

For `g in G`, the transported deletion algebra on the source is

\[
 \mathcal A_i^g=g^{-1}\mathcal C_i.                                \tag{1.3}
\]

The coordinate algebras are independent and generate.  Consequently

\[
 \bigcap_{i\ge1}\mathcal A_i^g=\{\varnothing,\Omega\}\pmod0.       \tag{1.4}
\]

Indeed, a function measurable after every one-coordinate deletion has a
constant conditional expectation on every finite coordinate head; the
increasing martingale theorem makes the function constant.

Let `E_i` denote conditional expectation onto `C_i`.  For a bounded scalar
`f` and a finite labeled partition `P=(P_a)_(a in A)`, define the reference
variance losses

\[
 d_i(f;g)=\|(I-E_i)(f\circ g^{-1})\|_2,                              \tag{1.5}
\]

\[
 V_i(P;g)=\sum_{a\in A}
 \|(I-E_i)1_{gP_a}\|_2^2,                                         \tag{1.6}
\]

and the entropy loss

\[
 L_i(P;g)=H(P\mid\mathcal A_i^g)=H(gP\mid\mathcal C_i).            \tag{1.7}
\]

The harmless choice between images and pullbacks in (1.5) is fixed so that
all three quantities are evaluated in the reference chart.  Only (1.6)--
(1.7) are used in the fusion theorem.

All logarithms are natural.  On `[0,1-1/M]`, the function `F_M` below is
continuous and increasing.  Its generalized inverse is

\[
 F_M^{-1}(u)=\inf\{t\in[0,1-1/M]:F_M(t)\ge u\},
 \qquad 0\le u\le\log M.                                             \tag{1.7a}
\]

If `p=(p_a)` is the posterior law of `P` conditional on `C_i`, then

\[
 V_i(P;g)=\mathbb E\left(1-\sum_ap_a^2\right).                      \tag{1.8}
\]

Since

\[
 1-\max_ap_a\le1-\sum_ap_a^2\le H(p),                              \tag{1.9}
\]

the maximum-posterior label error is at most `V_i`, while `V_i<=L_i`.
Fano therefore gives, for `M=|A|`,

\[
 V_i(P;g)\le L_i(P;g)
 \le F_M\bigl(V_i(P;g)\bigr),                                      \tag{1.10}
\]

where

\[
 F_M(t)=h_2(t)+t\log(M-1),\qquad 0\le t\le1-1/M,                   \tag{1.11}
\]

with the evident value `0` for `M=1`.  Thus entropy and conditional
variance have the same zero and the same vanishing sequences.

For bounded functions the exact ledger needed later is

\[
 d_i\left(\prod_{j=1}^r f_j;g\right)
 \le\sum_{j=1}^r
 \left(\prod_{k\ne j}\|f_k\|_\infty\right)d_i(f_j;g).              \tag{1.12}
\]

Use the product of the conditional expectations as a measurable candidate
and telescope.  This is the reason preservation of each deletion margin of
a fixed finite collection automatically preserves every fixed bounded
product of that collection.  It is also why the margin assertion sufficient
for the closing argument is already strong.

### 1.1 The closing target

Fix a Rokhlin-metric-dense sequence `(P_r)_(r>=1)` of finite partitions.
The desired chart property is

\[
 L_i(T^nP_r;g)\longrightarrow0
 \quad(n\to+\infty)\quad\text{for every fixed }r,i.                 \tag{SC}
\]

The Rokhlin metric is

\[
 d_R(P,Q)=H(P\mid Q)+H(Q\mid P).                                  \tag{1.13}
\]

For any subalgebra `A`,

\[
 H(P\mid A)\le H(P\mid Q)+H(Q\mid A).                            \tag{1.14}
\]

Hence (SC) on the dense list implies (SC) for every finite measurable
partition.  Binary partitions then handle every measurable set, and bounded
simple approximation handles every bounded reader.  Section 7 records the
full arbitrary-signed shared-source induction.

---

## 2. Exact atomwise multi-marginal transport

The finite lemma is most transparent before dynamics are inserted.  Let

\[
 D:X\to\mathsf D,\qquad Z:X\to\mathsf Z                            \tag{2.1}
\]

be finite labeled partitions on a standard atomless probability space.
Think of `D` as the join of every finite set testing a two-sided chart
neighborhood and `Z` as the join of all old and new predictor partitions
which are allowed to move together.  Let `W:X->Z` have the same law as `Z`
and be independent of `D`.

For a nonnegative cost `c:D x D -> [0,infinity)`, define

\[
 \begin{aligned}
 \rho_c(D,Z):=\min_{\pi\ge0}\quad&
      \sum_{z,d,d'}c(d,d')\pi_{zdd'}\\
 \text{subject to}\quad&
      \sum_{d'}\pi_{zdd'}=P(Z=z,D=d),\\
 &    \sum_d\pi_{zdd'}=P(Z=z)P(D=d').
 \end{aligned}                                                       \tag{2.2}
\]

This is a finite transportation LP.  Its rows are the source cells
`{Z=z,D=d}` and its columns are the target cells `{W=z,D=d'}`.  The second
constraint uses precisely the independence of `W` and `D`.

### Theorem 2.1 (exact controlled joint recoding)

There is a measure-preserving automorphism `k` satisfying

\[
 kZ=W                                                               \tag{2.3}
\]

and

\[
 \mathbb E\,c(D(x),D(kx))=\rho_c(D,Z).                              \tag{2.4}
\]

No automorphism satisfying (2.3) has smaller cost.  Every feasible point of
(2.2), not only an optimizer, is realized by such an atomwise automorphism.

The action convention in this section is by images:

\[
 kZ=W\quad\text{means}\quad k\{Z=z\}=\{W=z\}
 \quad(z\in\mathsf Z),                                               \tag{2.3a}
\]

equivalently `W(kx)=Z(x)` almost everywhere.

#### Proof

Fix a feasible `pi`.  Atomlessness permits splitting each source cell

\[
 \{Z=z,D=d\}                                                        \tag{2.5}
\]

into pieces indexed by `d'` of masses `pi_(zdd')`.  It also permits
splitting each target cell

\[
 \{W=z,D=d'\}                                                       \tag{2.6}
\]

into pieces indexed by `d` of the same masses.  Choose a
measure-preserving isomorphism between every matching source and target
piece.  Their finite disjoint union is an automorphism `k`.  It sends all
of `{Z=z}` onto `{W=z}`, proving (2.3), and its control-label transition
table is exactly `pi`, proving (2.4).

Conversely, every automorphism satisfying (2.3) defines

\[
 \pi_{zdd'}=P\{Z=z,D=d,D\circ k=d'\}.                               \tag{2.7}
\]

Its first marginal is the source cell table.  Since `kZ=W`, invariance of
measure and independence of `(W,D)` give the second marginal in (2.2).
Thus its cost is at least the LP minimum.  Compactness of the finite
transportation polytope gives an optimizer.  \(\square\)

The theorem is a genuine multi-marginal statement when
`D=(D_1,...,D_m)` and `Z=(Z_1,...,Z_l)`.  The coupling `pi` is common to
all components.  Solving a separate two-marginal problem for every `D_j` or
`Z_l` need not produce compatible couplings.

### Corollary 2.2 (Hamming cost and the exact dependence number)

For the joined-label Hamming cost

\[
 c(d,d')=1_{\{d\ne d'\}},                                           \tag{2.8}
\]

one has

\[
 \rho_c(D,Z)
 =\sum_zP(Z=z)\operatorname {TV}
       \bigl(\mathcal L(D\mid Z=z),\mathcal L(D)\bigr)             \tag{2.9}
\]

\[
 ={1\over2}\sum_{d,z}
   |P(D=d,Z=z)-P(D=d)P(Z=z)|=:\eta(D,Z).                            \tag{2.10}
\]

#### Proof

Condition on `Z=z` in (2.2).  The normalized plan couples
`L(D|Z=z)` to `L(D)`.  The least mismatch probability of two finite laws is
their total variation, attained by maximal coupling.  Average with weights
`P(Z=z)` and expand.  \(\square\)

If instead

\[
 c(d,d')=\sum_{j=1}^m\lambda_j1_{\{d_j\ne d'_j\}},
 \qquad \lambda_j\ge0,                                             \tag{2.11}
\]

then every feasible common coupling gives

\[
 \rho_c(D,Z)\ge
 \sum_j\lambda_j\sum_zP(z)
 \operatorname {TV}
 \bigl(\mathcal L(D_j\mid z),\mathcal L(D_j)\bigr).                \tag{2.12}
\]

Equality can fail because the componentwise maximal couplings may be
incompatible.  Formula (2.12) is the first formal distinction between
preserving every margin and performing one joint correction.

### 2.1 The exact finite caravan lemma

Return to the reference product space.  Suppose `D` is a finite cylinder
partition and `I` is a finite coordinate head containing its support.  Let

\[
 Z=R_1\vee\cdots\vee R_m\vee Q                                  \tag{2.13}
\]

be the finite join of every old predictor and one new target.  Choose
`j notin I`.  Partition the fresh coordinate `u_j` into intervals with the
atom probabilities of `Z`; call the resulting label `W`.  Then `W` has the
law of `Z` and is independent of `D`.  Theorem 2.1 supplies an automorphism
which maps the **whole** join `Z` to `W`.

Consequently every coarsening `R_alpha` and `Q` becomes a function of the
single coordinate `u_j`, and

\[
 H(kR_\alpha\mid\mathcal C_i)=0
 \quad(i\ne j),                                                   \tag{2.14}
\]

while

\[
 H(kR_\alpha\mid\mathcal C_j)=H(R_\alpha).                         \tag{2.15}
\]

Equation (2.15) uses independence of `u_j` from its deletion complement.
Thus for any nonnegative coordinate weights `w_(alpha,i)`,

\[
 \Phi(k;R_1,\ldots,R_m)
 :=\sum_{\alpha,i}w_{\alpha i}
        H(kR_\alpha\mid\mathcal C_i)
 =\sum_\alpha w_{\alpha j}H(R_\alpha).                            \tag{2.16}
\]

This proves the strongest topology-free version of the proposed finite
lemma.

* If the potential protects only a finite head, choose `j` outside it and
  the old potential becomes exactly zero.
* If, for each of the finitely many old predictors,
  `w_(alpha,j)->0`, the right side of (2.16) tends to zero.  It is no larger
  than any prescribed positive old potential for all sufficiently large
  `j`.
* If every coordinate weight is positive and the old potential is already
  zero, exact nonincrease is impossible for a nontrivial old partition.
  Zero loss at every coordinate would put it in the scalar common core.

The finite join is moved jointly, so no old label is protected pointwise.
Every stage chart remains an invertible generating product chart because
`k` is an automorphism.  What (2.16) does **not** control is how far `k` is
from the current chart.  The exact price of that missing requirement is
`rho_c(D,Z)`.

### 2.2 Sharp neighborhood form

Let

\[
 \mathcal V(D,\delta)
 =\{k:P(D\circ k\ne D)<\delta\}.                                  \tag{2.17}
\]

If `W` is fresh as above, Corollary 2.2 gives the equivalence

\[
 \exists k\in\mathcal V(D,\delta),\ kZ=W
 \quad\Longleftrightarrow\quad
 \eta(D,Z)<\delta,                                                  \tag{2.18}
\]

with the evident non-strict version.  Moreover membership changes for every
union of `D`-atoms only on the label-change event.  After changing variables,
the same bound controls inverse images.  Hence a sufficiently fine joined
control `D` makes (2.17) a sufficient test for an arbitrary prescribed
two-sided identity neighborhood in `G`.

This is the exact finite local lemma.  It contains no monotone retention of
old predictor labels.  It also shows why a convex deletion potential cannot
replace the joint number `eta(D,Z)`.

---

## 3. Hard and soft secrets: the first false inference

### Proposition 3.1 (hard parity)

Let `A,B` be independent fair signs and put `C=AB`.  Then

\[
 \mathcal L(C,A)=\mathcal L(C)\otimes\mathcal L(A),\qquad
 \mathcal L(C,B)=\mathcal L(C)\otimes\mathcal L(B),                 \tag{3.1}
\]

but

\[
 \eta(C,(A,B))={1\over2}.                                          \tag{3.2}
\]

Therefore every automorphism which moves `(A,B)` to a fresh joint label
independent of the old control `C` changes the `C`-label on probability at
least `1/2`, and this bound is attained atomwise.

#### Proof

Each pair in (3.1) is uniform on four values.  The joint triple law is
uniform on the four points satisfying `c=ab`; the independent comparison is
uniform on all eight points.  Their total variation is

\[
 {1\over2}\left(4\left|{1\over4}-{1\over8}\right|
                 +4\left|0-{1\over8}\right|\right)={1\over2}.      \tag{3.3}
\]

Apply Corollary 2.2.  \(\square\)

This countermodel allows every old and new predictor to move.  The only
approximately fixed object is `C`, a finite chart-topology test.  Some such
tests are unavoidable if the charts are to converge to an automorphism.

### Proposition 3.2 (soft quasigroup secret sharing)

Let `G` be a finite group of order `q`, let `A,B` be independent uniform
elements, and let the hard secret be `C=A+B`.  Write `lambda_hard` for the
law of `(C,A,B)` and `pi` for the product of its one-coordinate marginals.
For `0<=theta<=1`, put

\[
 \lambda_\theta=(1-\theta)\pi+\theta\lambda_{\rm hard}.             \tag{3.4}
\]

Every proper marginal of `lambda_theta` agrees with the corresponding
product marginal, while

\[
 \operatorname {TV}(\lambda_\theta,\pi)
 =\eta_{\lambda_\theta}(C,(A,B))
 =\theta\left(1-{1\over q}\right).                                \tag{3.5}
\]

#### Proof

For each `(a,b)`, the hard conditional law of `C` is a point mass and the
product conditional law is uniform.  Their total variation is `1-1/q`.
The signed difference in (3.4) is `theta` times the hard-product difference,
so total variation scales by `theta`.  Summing out any one variable leaves
uniform product law.  Corollary 2.2 gives the transport identity.
\(\square\)

With `r` independent uniform shares and secret equal to their group sum,
the secret is independent of every proper share coalition, yet correction
of the full share tuple still costs `1-1/q`.  Thus adding more separately
protected margins strengthens rather than repairs the parity wall.

### 3.1 What the countermodel does and does not say

The parity and quasigroup tables refute the proposed finite implication

\[
 \eta(D,Z_j)\text{ small for every }j
 \quad\Longrightarrow\quad
 \eta(D,Z_1\vee\cdots\vee Z_m)\text{ small}.                        \tag{3.6}
\]

They do not give a mixing transformation which fails multiple mixing, and
they do not disprove existence of some final chart satisfying (SC).  In a
least-order bad row, however, all proper role margins converge to product
while a full-role defect persists.  Equation (3.6) is exactly the
illegitimate inference one would need in order to prove the fixed-start
transport stage from lower-order information alone.

---

## 4. Convex Lyapunov functions and the graph boundary

There are two different convexifications, and confusing them hides the
obstruction.

1. A probability law on actual chart automorphisms keeps graph points but
   averages their **payoffs**.
2. A bistochastic Markov operator averages the graph operators first and
   evaluates a convex conditional-variance payoff at the barycenter.

Only the first is a randomized chart.  The second can erase the payload.

### 4.1 The finite Birkhoff relaxation

On a uniform `N`-point probability space let `B_N` be the Birkhoff
polytope of bistochastic matrices.  Fix conditional-expectation matrices
`E_i`, centered payload vectors `f_alpha`, and positive weights
`w_(alpha,i)`.  The proposed relaxed Lyapunov function is

\[
 \widetilde\Phi(K)
 =\sum_{\alpha,i}w_{\alpha i}
   \|(I-E_i)Kf_\alpha\|_2^2,
 \qquad K\in\mathfrak B_N.                                          \tag{4.1}
\]

It is a convex quadratic function of `K`.  Let `Theta` be the matrix all of
whose rows are uniform.  Since every `f_alpha` is centered,

\[
 \widetilde\Phi(\Theta)=0.                                          \tag{4.2}
\]

Thus the universal convex relaxation always has the independent-averaging
kernel as a zero minimizer.  It forgets all named joint laws and is not an
invertible chart.

### Proposition 4.1 (strict four-point graph gap)

Let the four states be `(x,y) in F_2^2`, let

\[
 f(x,y)=(-1)^{x+y},                                                      \tag{4.3}
\]

and let `E_1,E_2` condition on `y,x`, respectively.  Then

\[
 \min_{P\text{ permutation}}
 \left(\|(I-E_1)Pf\|_2^2+\|(I-E_2)Pf\|_2^2\right)=1,                \tag{4.4}
\]

whereas the minimum over `B_4` is zero.

#### Proof

Every permutation sends `f` to a balanced sign on the square.  If its two
positive points form an edge, the sign is a function of exactly one
coordinate.  Its two deletion losses are `0` and `1`.  If they form a
diagonal, both conditional expectations vanish and the losses are `1` and
`1`.  These are the six possible balanced signs, so the graph minimum is
`1`.  The barycenter `Theta` sends `f` to zero, proving the relaxed claim.
\(\square\)

Among the `24` permutations, `16` have objective `1` and `8` have objective
`2`; the checker enumerates all of them.

Birkhoff's theorem does not round the minimizer in the desired direction.
If `K=sum_t alpha_t P_t`, convexity says

\[
 \widetilde\Phi(K)
 \le\sum_t\alpha_t\widetilde\Phi(P_t),                              \tag{4.5}
\]

so a small barycentric value gives no small permutation value.  Entropic
Sinkhorn regularization favors the interior even more.  Alternating
conditional expectations sends centered data toward zero and has the same
defect.

Requiring `Kf` to have the same law as a nonconstant sign restores the
constraint `(Kf)^2=1`, equivalently equality in the Markov contraction on
that vector.  This is not convex: averaging two law-preserving images can
reduce the norm.  If equality is imposed on a dense algebra of named
functions, positivity and the equality case of Jensen force a deterministic
composition operator; imposing the corresponding condition on the adjoint
is what restores an automorphism rather than an endomorphism.  The graph and
inverse requirements therefore reintroduce exactly the nonconvex boundary
which (4.1) removed.

### 4.2 Random charts do not equal the relaxed operator

For a probability law `nu` on permutations,

\[
 \int\widetilde\Phi(P)\,d\nu(P)                                    \tag{4.6}
\]

is the expected deletion loss of a genuinely randomized chart.  It is not
the quantity

\[
 \widetilde\Phi\left(\int P\,d\nu(P)\right).                        \tag{4.7}
\]

The latter can vanish by cancellation even when every integrand in (4.6)
is at least one.  Finite-payoff purification applies, when its atomlessness
hypotheses hold, to (4.6), not to (4.7).  It also does not purify countably
many time/deletion payoffs while retaining one common product chart.

### 4.3 What scalar margin monotonicity actually preserves

Let `ell=(ell_gamma)_(gamma in K)` be a finite vector of nonnegative old
losses.  A raw weighted potential

\[
 \Phi_w(\ell)=\sum_{\gamma\in K}w_\gamma\ell_\gamma
 \quad\text{or}\quad
 \Phi_w^{(2)}(\ell)=\sum_{\gamma\in K}w_\gamma\ell_\gamma^2         \tag{4.8}
\]

does not preserve its components.  With equal weights, the two vectors

\[
 (0,1),\qquad(1,0)                                                    \tag{4.9}
\]

have the same value for both potentials.  Alternating between them keeps a
convex Lyapunov function nonincreasing while neither margin converges.
Strict convexity of the function in the loss vector does not help when the
iteration can move along one of its level sets.

The exact convex potential which encodes componentwise tolerances is the
hinge barrier

\[
 \Psi_{K,\varepsilon}(\ell)
 =\sum_{\gamma\in K}w_\gamma
      [\ell_\gamma-\varepsilon_\gamma]_+^2,
 \qquad w_\gamma>0.                                                \tag{4.10}
\]

It has the precise properties

\[
 \Psi_{K,\varepsilon}=0
 \quad\Longleftrightarrow\quad
 \ell_\gamma\le\varepsilon_\gamma\quad(\gamma\in K),             \tag{4.11}
\]

and

\[
 \Psi_{K,\varepsilon}\le b
 \quad\Longrightarrow\quad
 \ell_\gamma\le\varepsilon_\gamma+\sqrt{b/w_\gamma}.             \tag{4.12}
\]

Thus a zero-level nonincrease really preserves every prior margin, but this
is exactly componentwise feasibility written as one scalar.  It creates no
new transport and controls no chart topology.  At positive level, (4.12)
shows explicitly how small weights permit escape.

### 4.4 Coordinate-weight escape

Let `(a_i)` be positive summable coordinate weights and let `R` be a fair
binary partition stored entirely in coordinate `j`.  Equations
(2.14)--(2.15) give

\[
 \sum_i a_iH(R\mid\mathcal C_i)=a_j\log2.                           \tag{4.13}
\]

Since `a_j->0`, the infimum of this potential over graph charts is zero.
It is not attained: attainment would put `R` in every deletion complement
and hence in their scalar common core.  The potential is therefore
noncoercive even before dynamics enter.

On a fair-bit product, let `g_j` swap coordinate `1` with coordinate `j`.
For the fixed source bit `R=u_1`, the image `g_jR=u_j` realizes (4.13), but

\[
 P(g_jR\ne g_kR)={1\over2}\quad(j\ne k).                            \tag{4.14}
\]

Thus the charts have no convergent subsequence in the topology required for
the image of this fixed set.  A decreasing deletion potential has merely
pushed the information to infinity.

### 4.5 Square-summable mirror steps still do not give a chart

Represent two product coordinates by independent standard Gaussians
`Z_1,Z_2`.  The rotations

\[
 R_\theta(Z_1,Z_2)
 =(\cos\theta Z_1+\sin\theta Z_2,
   -\sin\theta Z_1+\cos\theta Z_2)                                 \tag{4.15}
\]

are genuine product-chart automorphisms.  For the reader `Z_1`, its two
deletion losses after rotation are

\[
 \ell_1(\theta)=\cos^2\theta,\qquad
 \ell_2(\theta)=\sin^2\theta,                                     \tag{4.16}
\]

so their equal-weight sum is constantly one.

During excursion \(m\), move the angle from \(0\) to \(\pi/2\) in
\(2^m\) equal steps and then back to \(0\) in another \(2^m\) equal
steps.  The sum of squared angular steps over all excursions is

\[
 2\sum_{m\ge1}2^m\left({\pi/2\over2^m}\right)^2<\infty,             \tag{4.17}
\]

but the charts have subsequences converging to the two distinct endpoints
`R_0` and `R_(pi/2)`.  Hence a mirror-descent estimate controlling only
squared path length, or only the scalar potential drop, does not give
two-sided chart convergence.  A Cauchy or nested-diameter control is still
needed.

---

## 5. Stress ledgers beyond the finite LP

### 5.1 Selector common cores

Suppose a probability law on charts has good averaged finite payoffs.  There
are only three elementary ways to turn the selector into a deterministic
object.

1. Average the graph operators.  This gives the nongraph Markov kernel of
   Section 4.
2. Put the selector `S` into one genuine product coordinate.  Deleting that
   coordinate removes `S`, so the payoff at precisely that deletion is not
   the conditional averaged payoff used for the other coordinates.
3. Retain `S` under every coordinate deletion, for example by copying it
   into every conditional chart fiber.  Then

   \[
    \sigma(S)\subseteq\bigcap_i\mathcal A_i,                         \tag{5.1}
   \]

   and the common core is nontrivial.

Finite Dvoretsky--Wald--Wolfowitz purification can match finitely many
payoffs, but the target has countably many coordinate/time margins and also
requires the scalar common core.  The selector trichotomy shows why a
convexly averaged certificate is not already one standard product chart.

### 5.2 Forward control without inverse control

Let `g_N` cyclically permute the first `N` product coordinates so that

\[
 g_Nu_j=u_{j+1}\ (j<N),\qquad g_Nu_N=u_1.                            \tag{5.2}
\]

For every fixed `j`, the forward image is eventually the fixed coordinate
`u_(j+1)`.  On the other hand

\[
 g_N^{-1}u_1=u_N,                                                     \tag{5.3}
\]

which has no limit in measure.  The apparent one-sided limit is the
unilateral coordinate shift, an endomorphism rather than an automorphism.
Any legal fusion must use a compatible complete metric controlling both a
chart and its inverse.  Conditional variances of the current payload do not
provide (5.3).

### 5.3 Zero entropy and the retained-past wall

Let `P` be a nontrivial finite partition and let

\[
 \mathcal B_P=\bigvee_{n\in\mathbb Z}T^nP                            \tag{5.3a}
\]

be the invariant factor it generates.  Assume this factor has zero entropy.
Every future half-line of the `P`-name generates `B_P`.  Consequently, for
every subalgebra `A` which does not contain `B_P`,

\[
 \sum_{n\ge0}H(T^nP\mid\mathcal A)=\infty.                           \tag{5.4}
\]

Indeed, for each `N` the finite algebras

\[
 \mathcal G_{N,K}=\bigvee_{n=N}^KT^nP
 \quad\text{increase to }\mathcal B_P.                              \tag{5.4a}
\]

If the series converged, approximate an arbitrary finite
`B_P`-measurable partition by `G_(N,K)`.  Conditional subadditivity bounds
its entropy over `A` by the tail of (5.4); first let `K` and then `N` tend to
infinity.  This proves \(\mathcal B_P\subseteq\mathcal A\), a
contradiction.  When `P`
generates the whole system, `B_P=B` and the familiar conclusion is that
`A=B`.

Thus, whenever \(\mathcal B_P\not\subseteq\mathcal A_i\), a proposed
fusion with \(H(T^nP\mid\mathcal A_i)\le\varepsilon_n\) cannot use a
summable \((\varepsilon_n)\).  In particular this applies to every deletion
algebra when \(P\) is a finite generator of the whole zero-entropy system.
The schedule in Section 6 uses

\[
 \varepsilon_s={1\over\log(s+2)},                                  \tag{5.5}
\]

which tends to zero and has divergent sum.

There is also a finite moving-horizon warning.  Put

\[
 P^-_L=\bigvee_{j=1}^LT^{-j}P,\qquad
 I_\infty=H(P)-h(T,P)>0.                                             \tag{5.6}
\]

Entropy continuity gives an `alpha>0` and `L_0` such that

\[
 \eta(P^-_L,P)\ge\alpha
 \quad(L\ge L_0),\qquad
 \alpha=F_M^{-1}(I_\infty/2)                                      \tag{5.7}
\]

for `M=|P|`.  If a topology control predicts `P^-_L` with label error
`zeta`, data processing and two total-variation triangle inequalities give

\[
 \eta(D,P)\ge\alpha-2\zeta.                                       \tag{5.8}
\]

The exact transport theorem then forces the same lower bound on the
control-movement probability needed to freshen the next symbol.

The nonmonotone scheme does avoid the automatic conclusion that a growing
past is pointwise protected at every intermediate stage.  Therefore (5.8)
is not, by itself, a refutation of all nonmonotone fusion.  It refutes any
version which quietly places a vanishing-error code of that growing past
among the topology controls.  Recent predictors must remain free to move
until a different convergence mechanism has stabilized them.

### 5.4 Typewriters and loss-vector motion

The swap sequence in (4.14) moves one unit of deletion loss to coordinates
of smaller and smaller weight.  A second typewriter alternates the defect:
at level `m`, visit in turn each of `m` disjoint cells of mass `1/m` and
flip a binary label there.  Every individual move has mass `1/m`, while one
completed level is the global flip.  Without nested chart neighborhoods or
summable path length, the endpoints alternate and do not converge.

These examples distinguish three assertions:

\[
 \begin{array}{c|c}
 \text{assertion}&\text{what it controls}\\ \hline
 \Phi(g_s)\downarrow&\text{one scalar payoff only}\\
 \ell_\gamma(g_s)\le\varepsilon_\gamma&
        \text{each named deletion margin}\\
 \operatorname {diam}F_s\downarrow0, F_{s+1}\subset F_s&
        \text{the actual two-sided chart endpoint.}
 \end{array}                                                        \tag{5.9}
\]

No implication upward in this table holds without an additional hypothesis.

---

## 6. A conditional nonmonotone no-gap fusion

This section gives the exact infinite theorem which the finite transport
would feed if its prescribed-time costs were small.  Unlike protected-code
fusion, no old predictor partition is kept close to an old label.  Old
requirements survive only because the chart remains in nested open sets on
which their deletion margins are good.

### 6.1 The complete two-sided chart metric

Fix a compatible complete metric `d_G` on the Polish group `G` which
controls an automorphism and its inverse.  Starting with a countable Boolean
generator `(B_m)`, the usual expression

\[
 \sum_{m\ge1}2^{-m-1}
 \left(\mu(gB_m\triangle hB_m)
      +\mu(g^{-1}B_m\triangle h^{-1}B_m)\right)                    \tag{6.1}
\]

is a compatible two-sided weak metric; use a compatible complete
replacement if necessary.  The only facts used are completeness and
continuity of images and inverse images of every fixed measurable set.

For fixed `P,i,n`, the function

\[
 g\longmapsto L_i(T^nP;g)                                           \tag{6.2}
\]

is upper semicontinuous.  To see this, let `C_(i,k)` be the finite algebra
generated by the first `k` reference coordinates other than `i`.  Then

\[
 H(gP\mid\mathcal C_i)
 =\inf_kH(gP\mid\mathcal C_{i,k}).                                  \tag{6.3}
\]

For fixed `k` the right side is continuous in the finite joint atom table,
and that table is continuous in `g`.  An infimum of continuous functions is
upper semicontinuous.  Therefore every strict good-margin set is open.

### 6.2 Fully fixed tails, weights, and tolerances

Fix an integer `N_0` and put

\[
 n_s=N_0+s-1,\qquad
 \varepsilon_s={1\over\log(s+2)},\qquad
 \rho_s={1\over s+1}.                                                 \tag{6.4}
\]

The singleton blocks `{n_s}` partition the entire integer tail, so there
are no gaps.  Both `epsilon_s` and `rho_s` tend to zero; neither sequence is
summable.  Define

\[
 \mathcal O_s
 =\bigcap_{1\le r,i\le s}
   \{g:L_i(T^{n_s}P_r;g)<\varepsilon_s\}.                           \tag{6.5}
\]

Each `O_s` is open.  Give its individual constraints the weights

\[
 \omega_{sri}=2^{-(s+r+i)}.                                        \tag{6.6}
\]

They obey the explicit finite-total-mass bound

\[
 \sum_{s\ge1}\sum_{r,i\le s}\omega_{sri}
 =\sum_{s\ge1}2^{-s}
   \left(\sum_{r=1}^s2^{-r}\right)^2<1.                            \tag{6.7}
\]

For the constraints installed through stage `m`, the promised convex
loss-vector Lyapunov function is

\[
 \Psi_m(g)=
 \sum_{s\le m}\sum_{r,i\le s}\omega_{sri}
 [L_i(T^{n_s}P_r;g)-\varepsilon_s]_+^2.                            \tag{6.8}
\]

It is convex as a function of the finite vector of entropy losses.  No
convexity in the nonconvex chart variable is asserted.  Its zero set is
exactly the intersection of all componentwise old margin requirements.  At
positive budget `b`, every installed component has the fully quantified
bound

\[
 L_i(T^{n_s}P_r;g)
 \le\varepsilon_s+2^{(s+r+i)/2}\sqrt b.                            \tag{6.9}
\]

The fusion below keeps (6.8) at zero.  This is the strongest use of one
scalar potential which really preserves every margin.

### Hypothesis 6.1 (nonmonotone self-fitting transport, NSF)

The substantive extra hypothesis is recursive.  Start with some nonempty
open \(V_0\).  Whenever \(V_{s-1}\) has been constructed, NSF supplies a
point \(h_s\in V_{s-1}\), a finite reference-cylinder control \(D_s\),
and \(\delta_s>0\) such that

\[
 P(D_s\circ k\ne D_s)<\delta_s
 \quad\Longrightarrow\quad kh_s\in V_{s-1}.                       \tag{6.10}
\]

The full joined target must also obey the prescribed-time inequality

\[
 \eta\left(D_s,h_sT^{n_s}R_s\right)<\delta_s,
 \qquad R_s=\bigvee_{r=1}^sP_r.                                   \tag{6.10a}
\]

After the exact transport, the proof will choose a nonempty open
\(V_s\) satisfying

\[
 \overline {V_s}\subset V_{s-1}\cap\mathcal O_s,\qquad
 \operatorname {diam}_{d_G}\overline {V_s}\le\rho_s.              \tag{6.11}
\]

The choice in (6.11) is automatic after the transported chart lies in the
open intersection: take a sufficiently small metric ball.  A control/radius
pair in (6.10) always exists for fixed \(h_s\); NSF asserts that \(h_s\)
can be selected so that the **full joined** target satisfies (6.10a) at the
already fixed time \(n_s\).  This displays the local extension input rather
than hiding it in a good-set definition.

### Theorem 6.2 (nonmonotone nested-neighborhood fusion)

Assume NSF.  Then there is one \(g_\infty\in G\) satisfying

\[
 L_i(T^{n_s}P_r;g_\infty)<\varepsilon_s
 \quad(1\le r,i\le s).                                               \tag{6.12}
\]

Consequently \(g_\infty\) is an invertible generating product chart and
satisfies (SC) for every finite measurable partition.  No sum of physical
chart movements, deletion errors, or neighborhood diameters is used.

#### Proof

Given the NSF data at stage `s`, choose a fresh coordinate outside the
support of `D_s` and the head `{1,...,s}`.  Theorem 2.1 and (6.10a) give an
automorphism `k_s` such that

\[
 g_s:=k_sh_s\in V_{s-1},\qquad
 L_i(T^{n_s}P_r;g_s)=0\quad(r,i\le s).                             \tag{6.11b}
\]

Thus \(g_s\in V_{s-1}\cap\mathcal O_s\), a nonempty open
intersection.  Choose the ball `V_s` promised after (6.10a) and put
`F_s=closure(V_s)`.  This explicitly makes every `F_s` nonempty and closed,
with

\[
 F_{s+1}\subseteq F_s,\qquad
 \operatorname {diam}_{d_G}F_s\le\rho_s\longrightarrow0.           \tag{6.11c}
\]

The Cantor intersection theorem in the complete space \(G\) gives a unique

\[
 g_\infty\in\bigcap_sF_s.                                           \tag{6.13}
\]

The closed set `F_s` was chosen inside the open set `O_s`, so the limit
belongs to `O_s`; no boundary-continuity claim is being used.  Thus (6.12)
follows.  For fixed \(r,i\), it applies at every
\(s\ge\max\{r,i\}\).  The times \(n_s\) contain every integer at least
\(N_0\), and \(\varepsilon_s\to0\), proving (SC) on the dense list.
Equation (1.14) extends
it to every finite partition.

The limit belongs to \(G\), rather than merely to a compact space of Markov
couplings, because \(d_G\) is complete on the automorphism group.  Pulling
back the reference coordinates by \(g_\infty\) therefore gives independent
atomless coordinates whose join is the whole source algebra.  This proves
invertibility and generation.  \(\square\)

Choose the center of the ball `V_s` as `g_s`.  If `t>s`, then both `g_t`
and `g_s` lie in `F_s`, so

\[
 d_G(g_t,g_s)\le\rho_s\longrightarrow0.                             \tag{6.14}
\]

The available bound on consecutive movement is only
`d_G(g_s,g_(s-1))<=rho_(s-1)`, whose series diverges.  Thus Theorem 6.2 is a
genuine nonsummable fusion.  Its convergence comes from nested diameters,
not from protected physical supports and not from pointwise old labels.

### 6.3 The exact numerical content of one NSF stage

Fix a point `h in V_(s-1)`.  There are a finite reference-cylinder control
`D_s` and `delta_s>0` such that every automorphism `k` satisfying

\[
 P(D_s\circ k\ne D_s)<\delta_s                                    \tag{6.15}
\]

obeys `kh in V_(s-1)`.  The control may include finite approximations to
all forward and inverse sets testing that neighborhood.

Put

\[
 R_s=\bigvee_{r=1}^sP_r,\qquad
 Z_s(h,n)=hT^nR_s.                                                    \tag{6.16}
\]

Choose a fresh reference coordinate outside the support of `D_s` and the
deletion head `{1,...,s}`.  Theorem 2.1 gives the exact sufficient stage
condition

\[
 \eta(D_s,Z_s(h,n_s))<\delta_s.                                    \tag{6.17}
\]

Indeed, the resulting `k` lies in the required identity neighborhood,
`g=kh` remains in `V_(s-1)`, and `gT^(n_s)R_s` is measurable in the fresh
coordinate.  Hence

\[
 L_i(T^{n_s}P_r;g)=0
 \quad(r,i\le s),                                                     \tag{6.18}
\]

so `g in O_s`.  Old predictors can change arbitrarily subject only to
remaining inside `V_(s-1)`; their good margins, not their labels, are what
the neighborhood preserves.

Condition (6.17) is also optimal for the joined control label if exact
freshening is required.  Replacing its left side by the individual numbers
`eta(D_s,hT^(n_s)P_r)` is false by Proposition 3.1.

### 6.4 What qualitative mixing supplies

For fixed `h,D_s,R_s,delta_s`, conjugacy invariance and twofold mixing give

\[
 \eta(D_s,hT^nR_s)\longrightarrow0\quad(n\to\infty).                \tag{6.19}
\]

Define the finite eventual threshold

\[
 \tau(h,D_s,R_s,\delta_s)
 :=\min\{N:\eta(D_s,hT^nR_s)<\delta_s\ \forall n\ge N\}.           \tag{6.20}
\]

The transport construction certifies the prescribed no-gap stage if

\[
 n_s\ge\tau(h,D_s,R_s,\delta_s).                                   \tag{6.21}
\]

But `n_s=N_0+s-1` is already fixed.  The point `h`, the control `D_s`, the
radius `delta_s`, and therefore the threshold are determined by all previous
corrections.  Qualitative mixing gives no bound on the right side of (6.21)
in terms of `s` or `n_s`.

Waiting until some `N>=tau` proves a good singleton at `N` but leaves the
times from `n_s` to `N-1` uncontrolled.  Attempting to fill that gap in one
operation replaces (6.16) by

\[
 R_{s,L}=\bigvee_{\substack{r\le s\\0\le q\le L}}T^qP_r,
 \qquad L=N-n_s,                                                     \tag{6.22}
\]

and mixing supplies a new threshold

\[
 \tau_s(L)=\tau(h,D_s,R_{s,L},\delta_s)                             \tag{6.23}
\]

only after `L` has been fixed.  The qualitative-mixing threshold certifies
fixed-start legality when

\[
 n_s\ge\tau_s(L).                                                    \tag{6.24}
\]

Choosing `N` from the old threshold does not prove (6.24) for the enlarged
horizon.  This is the moving-horizon self-fitting circle in its exact form.

As a pure quantifier stress, the monotone profiles

\[
 \tau_s(L)=A_s+L,\qquad A_s=2^{2^s},                               \tag{6.25}
\]

give a finite eventual threshold for every fixed `s,L`, but no finite
singleton tail `n_s=N_0+s-1` satisfies all threshold inequalities.  More
generally, with consecutive blocks and
`n_(s+1)=n_s+L_s+1`, (6.24) implies

\[
 n_{s+1}\le2n_s-A_s+1,                                              \tag{6.26}
\]

which is eventually below `A_(s+1)`.  This is an abstract threshold model,
not a mixing-transformation counterexample.  It records exactly what a proof
using no quantitative rate is missing.

### 6.5 Why alternating projection and mirror descent do not repair (6.21)

Alternating conditional expectations can reduce the relaxed quadratic
potential for the frozen finite stage, but their limit can be the averaging
kernel of (4.2).  Projecting back to a graph pays the strict gap (4.4).
Mirror descent on the graph orbit needs a proximal topology term; a squared
step ledger alone is defeated by (4.15)--(4.17).  If the proximal term is
strong enough to keep `kh` in `V_(s-1)`, its feasible radius is once again
the control budget `delta_s`, and the exact obstruction is (6.17).  These
methods change the algorithm for solving the finite LP; they do not change
its joint right-hand side or the threshold quantifiers.

---

## 7. Exact shared-source closure if the fusion is legal

This section proves, rather than imports, the claimed all-order consequence
of Theorem 6.2.  Let \(g=g_\infty\), and put

\[
 \mathcal A_i=g^{-1}\mathcal C_i,\qquad
 E_i=E(\,\cdot\mid\mathcal A_i).                                  \tag{7.1}
\]

The \(E_i\) commute, and their common fixed space is scalar by (1.4).

### Lemma 7.1 (entropy recovery gives every bounded reader)

Under (SC), for every fixed \(i\), every bounded \(f\), and every integer
sequence \(q_m\to+\infty\),

\[
 \|(I-E_i)(f\circ T^{-q_m})\|_2\longrightarrow0.                   \tag{7.2}
\]

#### Proof

First let \(f\) be simple and measurable with respect to a finite labeled
partition \(P\).  Conditional entropy
\(H(T^{q_m}P\mid\mathcal A_i)\to0\) gives a maximum-posterior
\(\mathcal A_i\)-measurable label whose
error tends to zero; (1.8)--(1.10) give the same conclusion through the
conditional variance.  Replacing the labels by the finitely many values of
\(f\) gives an \(\mathcal A_i\)-measurable predictor converging in
\(L^2\).  Conditional expectation is the best \(L^2\) predictor, proving
(7.2) for simple \(f\).  Approximate a bounded \(f\) uniformly, or in
\(L^2\) with a uniform boundedness truncation.  The operator \(I-E_i\) has
norm one, and invariance of \(T\) preserves the
approximation error.  \(\square\)

The orientation in (7.2) is worth noting.  The indicator of an image set
\(T^qP\) is \(1_P\circ T^{-q}\), exactly the translate appearing there.

### Lemma 7.2 (one shared deleted-coordinate resampling)

Let \(q_i(x,dy)\) be the relatively independent resampling kernel over
\(\mathcal A_i\).  For bounded \(a,g_1,\ldots,g_l\), put
\(G=\prod_jg_j\).  Then

\[
 \left|\int aG-\int(E_i a)G\right|
 \le\sqrt 2\,\|a\|_\infty
 \sum_{j=1}^l
 \left(\prod_{k\ne j}\|g_k\|_\infty\right)
 \|(I-E_i)g_j\|_2.                                                   \tag{7.3}
\]

#### Proof

Use one sample \(y\) from \(q_i(x,dy)\) for every remote role:

\[
 \int aG
 =\int\mu(dx)q_i(x,dy)a(y)\prod_jg_j(y).                           \tag{7.4}
\]

Telescope the factors from \(g_j(y)\) to \(g_j(x)\).  Reversibility of
conditional resampling gives

\[
 \int\mu(dx)q_i(x,dy)|g_j(y)-g_j(x)|^2
 =2\|(I-E_i)g_j\|_2^2.                                              \tag{7.5}
\]

Cauchy--Schwarz bounds every telescope term.  After all replacements, the
integral is

\[
 \int\mu(dx)q_i(x,dy)a(y)G(x)=\int(E_i a)G,                         \tag{7.6}
\]

which proves (7.3).  \(\square\)

The same \(y\) in every factor is essential.  Independently resampling the
roles would compute a different coupling and would not equal the original
graph correlation.  This is the exact shared-source feature.

### Theorem 7.3 (all finite signed separated rows)

Assume (SC).  For every \(r\ge2\), bounded readers
\(f_0,\ldots,f_{r-1}\), and integer arrays \((n_{j,m})\) satisfying

\[
 \min_{j\ne k}|n_{j,m}-n_{k,m}|\longrightarrow\infty,              \tag{7.7}
\]

one has

\[
 \int\prod_{j=0}^{r-1}f_j(T^{n_{j,m}}x)\,d\mu(x)
 \longrightarrow\prod_{j=0}^{r-1}\int f_j\,d\mu.                 \tag{7.8}
\]

No sign, common direction, arithmetic progression, or fixed initial
ordering is assumed.

#### Proof

Induct on \(r\), with the one-reader assertion as the base.  Given any
subsequence of a row, pass to a further subsequence on which the ordering of
the finitely many times is fixed.  Relabel so that \(n_{0,m}\) is largest and
put

\[
 q_{j,m}=n_{0,m}-n_{j,m}\longrightarrow+\infty
 \quad(1\le j<r).                                                     \tag{7.9}
\]

Invariance changes the correlation into

\[
 \int f_0G_m,\qquad
 G_m=\prod_{j=1}^{r-1}(f_j\circ T^{-q_{j,m}}).                      \tag{7.10}
\]

For every fixed deletion \(i\), Lemma 7.1 and the bounded Leibniz estimate
(1.12) give

\[
 \|(I-E_i)G_m\|_2\longrightarrow0.                                \tag{7.11}
\]

Equivalently, (7.3) makes the same conclusion using the one shared
resampling source.

The sequence \((G_m)\) is uniformly bounded in \(L^2\).  Take a weakly
convergent further subsequence, say \(G_m\rightharpoonup h\).  Boundedness
of \(E_i\)
and weak lower semicontinuity of the norm imply

\[
 E_ih=h\quad\text{for every }i.                                    \tag{7.12}
\]

The common fixed space is scalar, so \(h=c1\).  It follows along this further
subsequence that

\[
 \int f_0G_m-\left(\int f_0\right)\left(\int G_m\right)
 \longrightarrow0.                                                  \tag{7.13}
\]

Every subsequence has such a further subsequence, so (7.13) holds along the
full row.  The \(r-1\) times remaining in \(G_m\) are still pairwise
separated.
The induction hypothesis therefore gives

\[
 \int G_m\longrightarrow\prod_{j=1}^{r-1}\int f_j,                \tag{7.14}
\]

and (7.8) follows.  If the original order did not stabilize, any allegedly
bad subsequence would have a further fixed-order subsequence, already ruled
out.  \(\square\)

### 7.1 Measurable sets and arbitrary finite partitions

Taking \(f_j=1_{B_j}\) in Theorem 7.3 gives the usual measurable-set
formulation

\[
 \mu\left(\bigcap_{j<r}T^{-n_{j,m}}B_j\right)
 \longrightarrow\prod_{j<r}\mu(B_j).                              \tag{7.15}
\]

Finite linear combinations give simple readers; uniform bounded
approximation gives all bounded readers.  Conversely, the dense partition
extension (1.14) shows that the singleton fusion schedule recovers every
translated finite reader, not merely the named list `(P_r)`.  Thus the
conditional fusion has exactly the full shared-source Rokhlin strength and
not a one-sided or positive-row surrogate.

---

## 8. Strength classification and circularity audit

### 8.1 What is proved unconditionally

1. **Exact finite multi-marginal transport.**  The LP (2.2) is necessary
   and sufficient, every feasible plan is realized by an atomwise
   automorphism, and Hamming control cost is exactly the dependence number
   (2.9)--(2.10).
2. **Genuinely nonmonotone finite recoding.**  The entire old/new finite
   join can be moved to one unused coordinate.  All protected-head deletion
   losses become zero, with the exact weighted residual (2.16).  No old
   predictor label is retained.
3. **First failed step and explicit countermodel.**  Hard parity has zero
   separate control margins and joint cost `1/2`; a soft order-`q`
   quasigroup has cost `theta(1-1/q)`.  Thus marginal preservation cannot
   certify the joint local correction.
4. **Convex-relaxation boundary.**  The variance Lyapunov (4.1) is convex,
   but its zero minimizer is a nongraph averaging kernel.  On four atoms the
   relaxed optimum is `0` and the graph optimum is `1`.
5. **Exact conditional fusion.**  Under the explicit nonmonotone
   self-fitting hypothesis NSF, nested neighborhoods with nonsummable diameters
   yield one invertible generating no-gap chart, and Theorem 7.3 gives every
   finite signed mixing order.

### 8.2 What is not proved

* NSF is not derived from twofold mixing.  Mixing gives (6.19)--(6.20) after
  the current finite state is frozen; it does not solve the prescribed-time
  inequalities (6.21) or the moving-horizon inequalities (6.24).
* The parity and quasigroup laws are finite stress tables, not counterexample
  transformations to multiple mixing.
* A decreasing raw weighted deletion potential does not prove convergence
  of its components or of the chart.  The only scalar potential used in the
  fusion is the zero-level hinge (6.8), which is exactly componentwise margin
  feasibility.
* The Birkhoff/Sinkhorn minimizer is not purified into a graph.  Requiring
  preservation of all named laws and inverse controls makes the admissible
  boundary nonconvex.
* No summable deletion-error schedule is asserted.  The explicit envelope
  `1/log(s+2)` is nonsummable, as required by the zero-entropy stress.

### 8.3 Circularity checks

The following tempting shortcuts would already assume the desired
conclusion or a known false finite inference.

* Replacing `eta(D,Z)` in (6.17) by the maximum of the separate
  `eta(D,Z_j)` assumes away full-role synergy; Proposition 3.1 falsifies it.
* Assuming the NSF inequality (6.10a) at the recursively prescribed time is
  the missing local extension.  The Baire theorem for selectable later good
  windows does not imply it.
* Choosing a late legal time and then enlarging the target backward to fill
  the gap changes the finite partition and hence its mixing threshold.
* Taking a weak limit of graph charts can produce an independent Markov
  coupling.  Completeness inside `G`, supplied conditionally by nested
  diameters, is essential.
* Concluding from small individual role losses that their bounded product
  has a nontrivial weak cluster contradicts (1.12).  Conversely, proving all
  those individual losses for a least bad row would already put its weak
  product cluster in the scalar common core and close that row.
* Protecting a growing zero-entropy past in the topology control reinstates
  the positive lower bound (5.8).  Calling the update nonmonotone does not
  remove a past code that was actually placed in `D_s`.
* A selector shared by every deletion leaves a nontrivial common core; a
  selector put in one genuine coordinate fails at that deletion; averaging
  it out loses the graph.

The surviving frontier is therefore exact and narrow: prove prescribed-time
local feasibility (6.10a), or an equivalent self-fitting joint-transport
estimate, without a quantitative mixing rate and without replacing the
full joined cost by its proper margins.  By Sections 6--7, that statement is
already theorem-strength.

---

## 9. Executable finite audit

Run

```bash
python3 verify_r653_nonmonotone_fusion.py
```

The exact output is

```text
Birkhoff graph minimum: 1
Birkhoff relaxed minimum: 0
permutation objective histogram: loss 1 -> 16 , loss 2 -> 8
hard q=2 parity transport cost: 1/2
hard q=6 quasigroup transport cost: 5/6
soft q=2, theta=1/3 cost: 1/6
weighted caravan costs: 1/2 1/4 1/8 1/16 1/32 1/64 1/128 1/256
equal scalar potentials for (Fraction(0, 1), Fraction(1, 1)) and (Fraction(1, 1), Fraction(0, 1)) : 1 1
cyclic (N, forward image of 2, inverse image of 1): [(4, 3, 4), (5, 3, 5), (6, 3, 6), (7, 3, 7), (8, 3, 8), (9, 3, 9)]
all R-653 finite checks passed
```
