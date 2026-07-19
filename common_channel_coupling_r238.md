# R-238 — Common-channel coupling rigidity for zero-entropy PI joinings

## 0. Verdict

Let `lambda` be a stationary joining of `r>=3` copies of one nontrivial
finite-alphabet zero-entropy process, and suppose every proper process
marginal is product.  There is no stationary process `Y` which is
simultaneously the **same raw positive-retention visible-erasure output** of
every coordinate.  For fair signs there is likewise no `Y` which is
simultaneously the same raw nondegenerate BSC output of every coordinate.

There are two exact proofs.

1. The canonical zero-entropy BEC or BSC posterior is Dirac.  Its decoder is
   determined by the one fixed source-output law.  If every `(X_i,Y)` has
   that law, the same decoder sends `Y` to every `X_i`, so all source paths
   are equal.
2. The full source tuple has entropy zero.  An iid common mask, or the iid
   BSC noise relative to one role, is therefore independent of the entire
   tuple by Bernoulli--zero-entropy disjointness.  A retained symbol forces
   equality in the BEC case.  In the BSC case

   `E_j=YX_j=(YX_i)(X_iX_j)=E_iD_(ij)`

   and the equal nonzero noise means give

   `a=a E(D_(ij))`,

   hence `D_(ij)=1`.

There is also an algebraic form which needs neither equality of the source
coordinate maps nor equality of the channel parameters.  Recovery makes a
genuine channel output the product of its source factor and its Bernoulli
noise, so its completed Pinsker algebra is exactly the source algebra.  If
one raw `Y` is canonical for several roles, all their source algebras equal
`Pi(Y)`.  Two nontrivial independent source algebras cannot coincide.

Pairwise product marginals make this diagonal conclusion impossible unless
the source is trivial.

This rigidity is finitely witnessed at every fixed nondegenerate channel
parameter.  Approximate the unique canonical decoder by one finite output
window.  If all role-output block laws were sufficiently close to the same
canonical channel law, that one finite decoder would recover all roles at
the origin, contradicting their fixed product-law disagreement probability.
Consequently finite off-diagonal graph joinings cannot carry stationary
common outputs whose rolewise channel laws converge to one fixed positive
BEC or nondegenerate BSC.

The obstruction begins only at the process level.  At one letter, exact
common channels are plentiful.  Visible erasure is precisely balanced
thinning of the all-agreement atoms.  For fair signs a common BSC is a
finite linear program, and an external role selector always gives parameter
`|a|<=1/r`.  Iid noisy-parity letters extend these kernels to genuine
memoryless common channels.  Zero entropy prevents the extension: an iid
mask cannot be stochastically embedded in a nontrivial zero-entropy
agreement process, and selector noises inherit source memory.

Graph provenance supplies separate shifted outputs of one ambient channel,
not one common raw output.  A visible role label can multiplex all
zero-entropy sources into a common carrier, but the role projections are
different erasure outputs.  Hiding the label leaves only the one-letter
selector coupling.  A fixed finite decoder cannot transport graph
provenance across offsets tending to either `+infinity` or `-infinity`.

Thus the new common-channel rigidity theorem is exact, but the hypotheses of
a least-order failure do not construct the common channel to which it
applies.  The missing step is an origin-specific, shift-covariant common
Bernoulli selector whose **same raw output** has the canonical iid noise law
relative to every graph leg.  The theorem proves that such a selector cannot
already live on the limiting zero-entropy joining; graph approximation,
ordinary external randomization, and finite decoders do not create it.

## 1. Setup and the zero-entropy tuple

Let `(A^Z,mu,S)` be a stationary finite-alphabet process.  On a stationary
joining `lambda` write

`X_i=(X_(i,n))_(n in Z)`, `1<=i<=r`.                         (1.1)

Assume throughout the main theorem that

`h(mu)=0`,                                                      (1.2)

and that every nonempty proper role set `J subsetneq [r]` has

`Law_lambda((X_j)_(j in J))=mu^tensor|J|`.                     (1.3)

Only pairwise product is needed for the final contradiction.  The full
proper-product hypothesis is retained because it is the exact least-failed-
order cluster-joining hypothesis.

The full tuple is itself a finite-alphabet zero-entropy process.  Indeed,
for every block length `N`,

`H((X_i[0,N))_(i<=r)) <= sum_i H(X_i[0,N))`,                  (1.4)

so division by `N` gives

`h(X_1,...,X_r)<=r h(mu)=0`.                                  (1.5)

If `mu` is nontrivial, two independent source letters disagree with
positive probability

`delta_mu=P_(mu tensor mu)(X_0!=X'_0)
          =1-sum_(b in A)mu(X_0=b)^2>0`.                      (1.6)

For sign sources, put `m=E_mu X_0`; then

`E_lambda(X_(i,0)X_(j,0))=m^2` for `i!=j`.                   (1.7)

### Lemma 1.1 (Bernoulli--zero-entropy disjointness)

Let `B` be an iid finite-alphabet process and `Z` a stationary
finite-alphabet process with `h(Z)=0`.  Every stationary joining of their
prescribed marginal laws is product.

#### Proof

Let `alpha=sigma(B_0)`, let `B^-` be the strict past algebra, and let
`mathcal Z` be the full two-sided `Z` algebra.  Factor monotonicity and
subadditivity give

`h(B)<=h(B,Z)<=h(B)+h(Z)=h(B)`.                         (1.8)

The relative entropy formula over `mathcal Z` is

`h(B,Z)=h(Z)+H(alpha | B^- join mathcal Z)`.            (1.9)

Since `B` is iid, equality in (1.8)--(1.9) says

`H(alpha | B^- join mathcal Z)=H(alpha)`.               (1.10)

Thus `B_0` is independent of the full `Z` process together with all earlier
`B` coordinates.  Shift, induct over finite ordered sets of times, and use a
monotone class.  QED

This is the only entropy-disjointness input below.  No spectral, rank-one,
or threshold-minimal hypothesis enters it.

## 2. Posterior uniqueness gives common-channel rigidity

Fix a channel parameter once and for all.

For visible erasure with retention `0<p<=1`, the canonical pair law is

`O_n=X_n` if `M_n=1`, and `O_n=*` if `M_n=0`,                (2.1)

where `M` is iid Bernoulli `p` and independent of the full source path.

For a BSC, use fair source signs and write

`O_n=X_nE_n`, `E_n in {-1,1}` iid, `E E_n=a`.               (2.2)

The nondegenerate range is `a!=0`; `a=0` is the completely noisy channel.

The universal posterior-square theorem of R-223/R-231 says that for every
finite-alphabet zero-entropy source the posterior in (2.1) is Dirac for all
`p>0`, and for a sign source the posterior in (2.2) is Dirac for every
`a!=0`.  Hence there is a measurable shift-equivariant canonical decoder

`d_(p):O^Z->A^Z`, or `d_(a):{-1,1}^Z->{-1,1}^Z`,             (2.3)

which is unique modulo the canonical output law.

### Theorem 2.1 (same-law posterior uniqueness)

Let `X_1,...,X_r` be arbitrary copies of the same zero-entropy source on one
probability space, and let `Y` be one stationary output process.

1. If every `(X_i,Y)` has the same canonical BEC(`p`) process law with
   `p>0`, then

   `X_1=...=X_r` as full paths almost surely.                         (2.4)

2. For fair signs, if every `(X_i,Y)` has the same canonical BSC(`a`)
   process law with `a!=0`, then (2.4) again holds.

#### Proof

The pair law is identical for every role, not merely isomorphic.  Under that
fixed pair law the conditional source law given the output is the point mass
at the same function `d(Y)`.  Therefore

`X_i=d(Y)` almost surely for every `i`.                              (2.5)

Intersect the finitely many conull events.  QED

### Corollary 2.2 (proper-independent no-go)

Under (1.2)--(1.3), if `mu` is nontrivial, no common raw output from Theorem
2.1 exists.

#### Proof

For `i!=j`, (1.3) and (2.4) would give

`delta_mu=P(X_(i,0)!=X_(j,0))=0`,                                    (2.6)

contrary to (1.6).  QED

The word **same** is essential.  Distinct rolewise outputs can all recover
their sources, and one larger carrier can contain all those outputs, without
identifying the recovered factors.

### Theorem 2.3 (Pinsker uniqueness of a genuine channel output)

Work with completed sigma-algebras in one stationary coupling.  Let
`mathcal X_i=sigma(X_(i,n):n in Z)` and `mathcal Y=sigma(Y_n:n in Z)`.
Suppose `h(mathcal X_i)=0`.

1. If `Y` is a canonical visible BEC(`p`) output of `X_i`, `p>0`, then

   `Pi(mathcal Y)=mathcal X_i`.                                  (2.7)

2. If `Y` is a canonical BSC(`a`) output of a sign source `X_i`, `a!=0`,
   then (2.7) again holds.

Consequently, if the same raw `Y` is a genuine nondegenerate channel output
of every role, then

`mathcal X_1=...=mathcal X_r=Pi(mathcal Y)` modulo null sets.     (2.8)

If two role process algebras are independent and nontrivial, this is
impossible.

#### Proof

For BEC, the mask algebra `mathcal M_i` is visible from `Y`.  Universal
zero-entropy recovery gives `mathcal X_i subseteq mathcal Y`, while the
channel construction gives the reverse product inclusion.  Hence

`mathcal Y=mathcal X_i join mathcal M_i`.                       (2.9)

The factors on the right are independent, `mathcal X_i` has zero entropy,
and `mathcal M_i` is Bernoulli (or constant at the noiseless endpoint).
The Pinsker algebra of this product is exactly `mathcal X_i`.

For BSC, recovery again gives `mathcal X_i subseteq mathcal Y`.  The noise
path `E_i=YX_i` is then measurable from `Y`, and conversely `Y=X_iE_i`, so

`mathcal Y=mathcal X_i join sigma(E_i)`.                         (2.10)

The two factors are independent and the second is Bernoulli (or constant at
the hard endpoint), giving (2.7).  Equation (2.8) follows by applying (2.7)
to the same completed output algebra.

Finally, if independent completed algebras `mathcal X_i,mathcal X_j` are
equal and `C` is an event in their common algebra, independence applied to
the two copies of `C` gives `P(C)=P(C)^2`.  The common algebra is trivial.
QED

The Pinsker proof is stronger than the same-law decoder proof when roles are
presented by different finite generators or when nondegenerate channel
parameters differ.  The direct same-symbol identities below recover actual
path equality for the identical raw BEC/BSC parameter used in the main
question.

## 3. Direct common-noise classification

The posterior proof is short but conceals the decisive same-symbol
relations.  They give a second classification and useful quantitative
identities.

### Theorem 3.1 (common visible-erasure mask)

Let the full source tuple have entropy zero.  Suppose one process `Y` is a
canonical BEC(`p`) output of every `X_i`, with the same raw erasure symbol.
If `p>0`, then (2.4) holds.

#### Proof

The mask is read from the one raw output:

`M_n=1_(Y_n!=*)`.                                            (3.1)

Its marginal process is iid Bernoulli `p`.  Lemma 1.1 and (1.5) make `M`
independent of the entire source tuple.  On `{M_n=1}`, canonical erasure for
every role gives

`Y_n=X_(1,n)=...=X_(r,n)`.                                  (3.2)

Thus for every `i,j`,

`0=P(M_0=1,X_(i,0)!=X_(j,0))
  =p P(X_(i,0)!=X_(j,0))`.                                  (3.3)

Stationarity and a countable intersection finish.  QED

At `p=0`, `Y_n=*` is a common output for every tuple.  For `p>0`, a common
output exists exactly when the source tuple is diagonal; on a diagonal tuple
one simply applies one canonical mask to the common source.

### Theorem 3.2 (common BSC noise)

Let the full sign tuple have entropy zero.  Suppose one sign process `Y` is
a canonical BSC with the same mean `a!=0` relative to every `X_i`.  Then
(2.4) holds.

#### Proof

Fix one role `i` and put

`E_i=YX_i`.                                                    (3.4)

Its marginal process is iid with mean `a`.  Lemma 1.1 makes `E_i`
independent of the entire zero-entropy tuple.  For another role `j`, put

`D_(ij)=X_iX_j`, `E_j=YX_j=E_iD_(ij)`.                       (3.5)

The canonical law for role `j` has the same noise mean `a`.  Therefore

`a=E(E_(j,0))=E(E_(i,0))E(D_(ij,0))
  =a E(D_(ij,0))`.                                           (3.6)

Since `a!=0`, `E(D_(ij,0))=1`.  A sign of mean one is identically one, so
`X_(i,0)=X_(j,0)`.  Shift and intersect.  QED

The completely noisy endpoint is different.  If `a=0`, take one external
iid fair sign process `Y` independent of the full tuple.  Given any `X_i`,
the process `YX_i` is iid fair and independent of `X_i`, so the same `Y` is
a common BSC(0) output.  At `|a|=1`, Theorem 3.2 reduces to the evident hard
diagonal relation.

For unequal nonzero biases `a_i,a_j`, the same calculation in both
directions gives

`a_j=a_i d_(ij)`, `a_i=a_j d_(ij)`,
`d_(ij)=E(X_(i,0)X_(j,0))`.                                (3.7)

Hence `|d_(ij)|=1`, the two paths differ by a constant sign, and
`a_j=d_(ij)a_i`.  Equal parameters select the positive diagonal.

### Remark 3.3 (what posterior recovery alone does not say)

Individual zero-entropy recovery only puts every `X_i` inside `sigma(Y)`.
One output algebra may contain many independent zero-entropy factors.  The
diagonal conclusion uses either uniqueness for the **same canonical pair
law** or the common raw mask/noise identities (3.1)--(3.6).  It does not
follow from sigma-algebra inclusion alone.

## 4. The rigidity has a finite-window witness

The global canonical decoder is not finite-memory.  Nevertheless, at a
fixed channel parameter it has a finite-cylinder approximation strong enough
to rule out approximate common channels.

Let `gamma` denote the fixed canonical BEC(`p`) or BSC(`a`) pair law over
`mu`, in the nondegenerate range.  Let `d(Y)=X_0` be its almost-sure
coordinate decoder.  Cylinder approximation gives finite `F subset Z` and
a deterministic map `d_F` such that

`P_gamma(d_F(Y_F)!=X_0)<epsilon`                               (4.1)

for any prescribed `epsilon>0`.

### Theorem 4.1 (finite common-channel separation)

Assume the source marginal of `(X_1,...,X_r)` has a product `(i,j)`
marginal `mu tensor mu`, with `delta_mu>0`.  Choose `F,d_F` so that the
error in (4.1) is less than `delta_mu/16`.  There is no joint law with one
output block `Y_F` for which, for every role `i`,

`d_TV(Law(X_(i,0),Y_F), gamma_(X_0,Y_F))<delta_mu/16`.          (4.2)

#### Proof

Total variation transfers the error event in (4.1).  Under (4.2), for every
`i`,

`P(d_F(Y_F)!=X_(i,0))<delta_mu/8`.                            (4.3)

For `i!=j`, the union bound gives

`P(X_(i,0)!=X_(j,0))<delta_mu/4`,                             (4.4)

whereas the product marginal makes the left side exactly `delta_mu`.  QED

No stationarity of the approximating joint law is needed in Theorem 4.1.
Stationarity and zero entropy enter only in the existence of the canonical
decoder used to select the common finite witness.

### Corollary 4.2 (no weak common-channel approximation)

Let `eta_k` be stationary extensions of source joinings `lambda_k`, all with
one fixed output alphabet.  Suppose `lambda_k->lambda`, where `lambda` has a
nontrivial product pair marginal.  It is impossible that, for every role
`i`,

`Law_(eta_k)(X_i,Y)->gamma` in process finite-dimensional law.            (4.5)

#### Proof

Convergence in (4.5) eventually gives (4.2) on the one finite block selected
by Theorem 4.1.  The source disagreement probabilities also converge to
`delta_mu`; the same union-bound proof, with slightly smaller constants,
contradicts this.  QED

Equivalently, compactness of stationary measures would produce an exact
common-channel limit and contradict Corollary 2.2.  Theorem 4.1 identifies
why the compactness contradiction already occurs on one fixed, though not
quantitatively controlled, finite output window.

### Corollary 4.3 (one exact leg gives explicit one-site gaps)

Suppose the full tuple has entropy zero and `Y` is an exact canonical
channel output of `X_i`.

1. In the BEC case, for another role `j`,

   `P(M_0=1,Y_0!=X_(j,0))
    =p P(X_(i,0)!=X_(j,0))`.                              (4.6)

   The one-letter distance from the role-`j` BEC law is at least the right
   side.
2. In the BSC case,

   `E(X_(j,0)Y_0)=a E(X_(i,0)X_(j,0))`.                   (4.7)

   If the roles are product with sign mean `m`, the desired BSC correlation
   is `a` while (4.7) is `am^2`.  Thus the one-letter total-variation
   distance is at least `|a|(1-m^2)/2`.

Both identities use Lemma 1.1 to upgrade the exact leg's iid selector to
independence from the whole tuple.

### Corollary 4.4 (rolewise channel outputs cannot be coupled to coalesce)

Let `(X_i,Y_i)` and `(X_j,Y_j)` each have the exact same canonical
nondegenerate channel law `gamma`, while `(X_i,X_j)` has product source law.
Couple the two channels in an arbitrary way over that source pair.  For the
finite decoder in (4.1),

`P(Y_(i,F)!=Y_(j,F))>=delta_mu-2epsilon`.                    (4.8)

#### Proof

On the event that the two output blocks agree and both decoder applications
are correct, the common deterministic value `d_F(Y_F)` makes
`X_(i,0)=X_(j,0)`.  The complement is contained in the two decoder-error
events together with `{Y_(i,F)!=Y_(j,F)}`.  The source disagreement has
probability `delta_mu`.  QED

Choosing `epsilon<delta_mu/8` gives a fixed block on which every coupling of
the separate canonical channels disagrees with probability at least
`3delta_mu/4`.  Thus independent channel outputs cannot be recoupled into an
approximately common raw process while keeping the proper-independent
sources.

## 5. One-letter visible erasure: exact agreement thinning

The process theorem must not be confused with a one-time coupling problem.
Let `nu` be any law of `(X_1,...,X_r)` on `A^r`, with common marginal `pi`.
Let

`Delta_pi=Law(Z,...,Z)`, `Z~pi`.                              (5.1)

### Theorem 5.1 (one-letter common BEC classification)

There is one random symbol `Y in A union {*} ` such that every `(X_i,Y)` is
a one-letter BEC(`p`) coupling if and only if

`p Delta_pi <= nu` as finite measures.                             (5.2)

Equivalently,

`p<=p_max:=min_(pi(b)>0) nu(b,...,b)/pi(b)`.                     (5.3)

#### Proof

If `Y=b`, every channel relation forces `X_1=...=X_r=b`, and the desired
pair marginal gives

`P(Y=b)=p pi(b)`.                                             (5.4)

This is (5.2).  Conversely, on the diagonal atom `(b,...,b)`, retain with
conditional probability

`p pi(b)/nu(b,...,b)`,                                      (5.5)

using an auxiliary uniform variable, and erase everywhere else.  Equation
(5.4) then makes the mask independent of each individual source letter and
gives every required pair law.  QED

Thus every feasible source law has the exact decomposition

`nu=p Delta_pi+(1-p)nu_*`,                                  (5.6)

where `nu_*` is the erased posterior.  This is **agreement thinning**.  The
mask is independent of each role separately, but it is concentrated on a
joint all-role event and is generally very far from independent of the full
tuple.

### Corollary 5.2 (fair proper-product anti-correlation)

Suppose the signs are fair and every proper marginal is uniform product.
For every nonempty proper `J subset [r]`, (5.6) gives

`E_(nu_*) product_(j in J)X_j
 =0` if `|J|` is odd, and

`E_(nu_*) product_(j in J)X_j=-p/(1-p)` if `|J|` is even.     (5.7)

In particular the erased posterior covariance matrix has diagonal one and
off-diagonal `-p/(1-p)`.  Positivity in the all-ones direction yields

`p<=1/r`.                                                     (5.8)

Hence a reverse model in which the erased roles are conditionally iid is
impossible for `p>0`.  Feasibility is paid for by exact negative dependence
among the roles on the erasure event.

If a common one-letter BEC(`p`) coupling exists, fill its erasure with one
external fair sign `R`, common to all roles.  The resulting sign output has

`E(X_iY)=p` for every `i`,                                      (5.9)

and is therefore a common one-letter BSC(`p`).  Multiplication by an
independent sign of mean `b` gives every BSC parameter `a=bp`.  This
conversion is one-letter; it does not repair a non-iid process mask.

### Corollary 5.3 (noisy-parity formula)

Every fair-sign law with all proper marginals product is

`nu_theta(x)=2^(-r)(1+theta product_i x_i)`, `|theta|<=1`.     (5.10)

For this law,

`p_max=2^(1-r) min(1+theta,1+(-1)^r theta)`.                 (5.11)

At the hard parity endpoint `theta=epsilon in {-1,1}`, positive agreement
thinning exists exactly when `r` is even and `epsilon=+1`; then

`p_max=2^(2-r)`.                                             (5.12)

For odd hard parity, one of the two diagonal atoms is absent and `p_max=0`.

## 6. One-letter BSC: the exact finite linear program

Continue with fair signs.  A one-letter BSC(`a`) pair law is equivalent to

`E(Y)=0`, `E(X_iY)=a`.                                      (6.1)

### Theorem 6.1 (dominated half-measure classification)

For a law `nu` with fair one-coordinate marginals, a common one-letter
BSC(`a`) output exists if and only if there is a submeasure `beta<=nu` with

`beta({-1,1}^r)=1/2`,
`int x_i dbeta(x)=a/2` for every `i`.                        (6.2)

#### Proof

Given a coupling, set

`beta(C)=P(X in C,Y=1)`.                                    (6.3)

Then (6.1) is exactly (6.2).  Conversely, use

`P(Y=1|X=x)=d beta/d nu(x)`.                                (6.4)

The two sign pair tables are then the BSC tables.  QED

Equivalently, there is a probability `nu_+<=2nu` whose every coordinate mean
is `a`.  The feasible interval is a finite linear program, not a process
entropy statement.

If `nu` is exchangeable, put `S_r=sum_iX_i`.  Symmetrization and `L^1`
duality give the sharp endpoint

`|a|<=A(nu):=(1/r) inf_(t in R) E_nu|S_r-t|`.               (6.5)

Indeed, for every feasible `Y`,

`r a=E(S_rY)=E((S_r-t)Y)<=E|S_r-t|`,                       (6.6)

while a median threshold `Y=sign(S_r-t)`, randomized on the median level to
make `EY=0`, attains equality.  Independent output sign noise scales to all
smaller absolute parameters.

For (5.10), the closed form is

`A_r(theta)=binom(r,r/2)/2^r *
 [1+(-1)^(r/2-1) theta/(r-1)]` for even `r`,                  (6.7)

and

`A_r(theta)=binom(r-1,(r-1)/2)/2^(r-1) * (1-|theta|/r)`
for odd `r`.                                                 (6.8)

For completeness, these are direct binomial sums.  If `r=2m`, global sign
flip preserves `nu_theta`, so zero is a median, and under the uniform product
law `nu_0`,

`E_0|S_r|/r=binom(r,r/2)/2^r`,

`E_0(|S_r| product_iX_i)/r
 =(-1)^(m-1)/(r-1) * binom(r,r/2)/2^r`.                    (6.9)

Since `dnu_theta/dnu_0=1+theta product_iX_i`, this is (6.7).
If `r=2m+1`, put

`q_r=binom(r-1,(r-1)/2)/2^(r-1)`.                          (6.10)

Pairing the binomial levels gives

`E_(nu_theta)|S_r|=r q_r`,
`E_(nu_theta)sign(S_r)=theta(-1)^m q_r`.                   (6.11)

Choose the median `t=sign(theta)(-1)^m` when `theta!=0` (either sign works
at zero).  Because `S_r` is never zero,

`|S_r-t|=|S_r|-t sign(S_r)`,                                (6.12)

and (6.8) follows.

Examples at hard parity are

`(r,epsilon) : A_r(epsilon)`

`(3,+/-):1/3`, `(4,+):1/4`, `(4,-):1/2`, `(5,+/-):3/10`.    (6.13)

### Lemma 6.2 (external role selector)

Let `I` be uniform on `[r]`, independent of a fair pairwise-independent
source vector, and let `B` be an independent sign of mean `b`.  Then

`Y=BX_I`                                                      (6.14)

is a common one-letter BSC with

`E(X_iY)=b/r`.                                               (6.15)

Thus every such vector admits every `|a|<=1/r`, including hard or soft
noisy parity for which no positive common BEC exists.

The role noises

`N_i=X_iY`                                                   (6.16)

are necessarily anti-iid:

`E N_i=a`, `N_iN_j=X_iX_j`, `E(N_iN_j)=0` for `i!=j`.        (6.17)

Their covariance matrix is

`I-a^2 1 1^T>=0`,                                           (6.18)

so `a^2<=1/r`.  Two-sign table positivity also gives `|a|<=1/2`.
More generally, for every even nonempty proper role set `J`,

`E product_(j in J)N_j=E product_(j in J)X_j=0`.             (6.19)

Conditionally iid role noises would make the left side `a^|J|`; again any
pair already forces `a=0`.  At a hard parity endpoint
`product_iX_i=epsilon`,

`product_iN_i=epsilon` for even `r`, and
`product_iN_i=epsilon Y` for odd `r`.                        (6.20)

Conditional iid role noises would instead have
`E(N_iN_j)=a^2`, and conditional iid source roles given `Y` would give

`E(X_iX_j)=E[E(X_i|Y)E(X_j|Y)]=a^2`.                        (6.21)

Either assertion forces `a=0`.  A feasible common one-letter BSC therefore
uses negative cross-role posterior dependence; it is not obtained by
identifying independent canonical channel noises.

## 7. Why the one-letter constructions do not extend at zero entropy

### 7.1 Stochastic domination of the agreement process

Let

`A_n=1_(X_(1,n)=...=X_(r,n))`.                              (7.1)

This is a zero-entropy factor of the source tuple.  A common process BEC mask
would be an iid Bernoulli `p` process satisfying

`M_n<=A_n` for every `n`.                                   (7.2)

Lemma 1.1 makes `M` independent of `A`.  Hence

`0=P(M_0=1,A_0=0)=pP(A_0=0)`,                              (7.3)

so for `p>0`, `A` is identically one.  Therefore no nontrivial stationary
zero-entropy agreement process stochastically dominates an iid process of
positive density, even when its one-letter density exceeds `p` and Theorem
5.1 permits one-letter thinning.

For the simplest attempted construction, take external iid `C_n` of mean
`theta` in `{0,1}` and put `M_n=A_nC_n`.  If `d=P(A_0=1)<1`, then

`h(M)<=h(A)+h(M|A)=d H_b(theta)`,                            (7.4)

whereas an iid mask of density `p=dtheta` would have

`H_b(dtheta)>dH_b(theta)`                                   (7.5)

for `0<d<1` and `theta>0`.  Agreement thinning has the right one-site table
but the wrong temporal entropy.

### 7.2 Hidden role selectors inherit temporal memory

Let the role processes be fair, have common autocorrelation

`c(t)=E(X_(i,0)X_(i,t))`,                                   (7.6)

and have product proper process marginals.  Take iid labels `K_n` with
`P(K_n=j)=a` for each `j` and remaining probability `1-ra` assigned to an
external iid fair filler `R_n`.  Define

`Y_n=X_(K_n,n)` if `K_n in [r]`, and `Y_n=R_n` otherwise.    (7.7)

For `0<=a<=1/r`, every one-letter pair `(X_(i,n),Y_n)` is exactly BSC(`a`).
For `t!=0`, however, proper process independence gives

`E(Y_0Y_t)=r a^2 c(t)`,                                    (7.8)

while a canonical BSC(`a`) output has

`E(Y_0Y_t)=a^2 c(t)`.                                      (7.9)

The discrepancy is

`(r-1)a^2 c(t)`.                                           (7.10)

For a singular nonzero coordinate spectral measure, some `c(t)`, `t!=0`,
is nonzero; otherwise the spectral measure would be Haar.  Thus the failure
of the selector construction is already visible on two times in the
singular case.

The conditional role-noise mean displays the deeper problem.  With equal
selector weights,

`E(X_(i,n)Y_n | X_1,...,X_r)
 =a[1+sum_(j!=i)X_(i,n)X_(j,n)]`.                         (7.11)

Its average is `a`, but it usually fluctuates with the full tuple.  If the
noise process were iid, Lemma 1.1 would make it independent of the full
zero-entropy tuple and force (7.11) to be the constant `a`.  When all
two-time correlations vanish, higher source blocks still obstruct the iid
law: an actually iid finite generator would have positive entropy.  The
exact no-go of Section 3 detects that higher-order memory without a spectral
coefficient.

### 7.3 A visible selector multiplexes, but does not identify, the channels

Let `K_n` be iid uniform on `[r]`, independent of the whole tuple, and form
the labeled carrier

`W_n=(K_n,X_(K_n,n))`.                                      (7.12)

For each role define a different projection

`pi_i(W)_n=X_(i,n)` if `K_n=i`, and `*` otherwise.           (7.13)

Then `(X_i,pi_i(W))` is a canonical BEC(`1/r`).  If every `X_i` has zero
entropy, the universal theorem recovers every path from its projection, so
the one carrier `W` contains all source paths.

In fact `K` is visible from `W`, and therefore, after completion,

`sigma(W)=sigma(X_1,...,X_r) join sigma(K)`,

`Pi(sigma(W))=sigma(X_1,...,X_r)`.                            (7.14)

Thus the raw carrier's Pinsker algebra contains the entire source tuple,
not one individual role algebra.  This is the exact algebraic reason it is
not a canonical BEC output of any single role.

This does not contradict Theorem 2.1:

`pi_i(W)!=pi_j(W)` for `i!=j`.                              (7.15)

The label gives role-dependent erasure masks.  If the label is hidden and
only `X_(K_n,n)` is retained, one gets (7.7), a common one-letter BSC table
but not a process-memoryless channel.  A common carrier with role-specific
projections is not a common raw channel output.

## 8. Off-diagonal graph approximants and escaping provenance

Let `(A^Z,mu,T)` now be a nontrivial mixing zero-entropy process with a
finite generator.  For arbitrary signed integer tuples

`n(k)=(n_1(k),...,n_r(k))`,
`D_k=min_(i!=j)|n_i(k)-n_j(k)|->infinity`,                 (8.1)

write the graph joining

`lambda_k=Law_mu(T^(n_1(k))X,...,T^(n_r(k))X)`.             (8.2)

After a subsequence, `lambda_k->lambda`; at a least failed order every proper
process marginal of `lambda` is product.

Each `lambda_k` has zero entropy because it is a factor of one zero-entropy
base path.  Theorems 3.1--3.2 already rule out an exact common nondegenerate
channel at every finite graph stage unless all shifted generator paths are
equal.  For a mixing aperiodic system and distinct offsets, generator
injectivity excludes that equality.

### Theorem 8.1 (graph-stage approximate common-channel no-go)

There do not exist stationary extensions `(lambda_k,Y^k)` such that, for
one fixed `p>0` or `a!=0`, every role-output process law converges to the
same canonical channel law over `mu`.

#### Proof

This is Corollary 4.2.  More concretely, choose once the finite canonical
decoder block `F` from Theorem 4.1.  Mixing and (8.1) give

`P_(lambda_k)(X_(i,0)!=X_(j,0))->delta_mu`.                (8.3)

If all role-output laws were close on `(X_(i,0),Y_F^k)`, the same fixed
decoder `d_F` would recover every graph leg at the origin with total error
strictly below (8.3).  QED

This rules out finite off-diagonal graph approximants, arbitrary graph
automorphism approximants, or auxiliary randomness as soon as their claimed
common-channel approximation includes every fixed process block.  Exact
agreement of one-letter tables alone is not enough.

### 8.2 One ambient channel gives shifted, not common, outputs

Put one canonical channel on the base path, for example

`Z_n=X_nE_n`.                                                   (8.4)

The canonical output corresponding to graph leg `i` is

`Y_i^k=S^(n_i(k))Z`;                                          (8.5)

indeed `Y_(i,n)^k=X_(n+n_i(k))E_(n+n_i(k))`.  All the outputs live in one
ambient channel path, but

`Y_i^k!=Y_j^k`.                                               (8.6)

Setting `Y^k=Z` makes only the unshifted leg canonical.  Setting
`Y^k=Y_i^k` makes leg `i` exact and leaves the explicit one-site gaps
(4.6)--(4.7) for the other escaping legs.

An origin selector can choose one of the symbols
`Z_(n_i(k))` and reproduce the one-letter construction of Section 6.  To
make this choice stationary one must promote it to a selector process
`K_n`; that promotion is precisely (7.7) and loses memorylessness.  A
selector fixed once for the whole path is shift-invariant and produces a
mixture of whole graph legs, not a memoryless channel.

### 8.3 The origin-only selector succeeds at exactly one letter

For a fair binary generator, let `K` be uniform on `[r]` and let `B` be an
independent sign of mean `b`.  At graph stage `k` put only at the selected
origin

`Y_0^k=B X_(K,0)^k`.                                         (8.7)

Then

`E(X_(i,0)^kY_0^k)
 =b/r [1+sum_(j!=i)E(X_(i,0)^kX_(j,0)^k)] ->b/r`.             (8.8)

The limit uses ordinary mixing and the signed separation (8.1).  Thus graph
provenance plus one external `K` really does construct, simultaneously for
all roles, the one-letter BSC table of parameter `b/r` in the limit.  If the
limiting one-letter law has enough diagonal mass, Theorem 5.1 similarly
constructs an origin-only common BEC table by agreement thinning.

These are genuine positive results, but neither contains a finite channel
decoder.  Repeating (8.7) with iid `K_n,B_n` gives the stationary hidden-
selector process of Section 7.2, whose two-time and higher-block laws are not
canonical.  Repeating agreement thinning gives a mask subordinated to the
zero-entropy agreement process, forbidden to be iid by (7.3).  Theorem 4.1
shows that the discrepancy must appear on one fixed finite window before a
canonical decoder can be used.

### Lemma 8.4 (finite graph provenance cannot cross an escaping offset)

Fix a finite radius `L` and a decoder

`q:A^[-L,L]->A`.                                           (8.9)

If `d_k->+/-infinity`, mixing gives

`P(q(X_[-L,L])=X_(d_k))
 ->sum_(b in A)P(q(X_[-L,L])=b)pi(b)
 <=max_b pi(b)<1`.                                         (8.10)

The convergence is uniform over all radius-`L` decoders because there are
only finitely many of them.  The same bound holds if the decoder sees a
finite memoryless-channel block of `X_[-L,L]`: independent channel noise
cannot improve prediction of the asymptotically independent remote symbol.

Thus any finite decoder using the fact that graph leg `j` is a translate of
leg `i` must have radius tending to infinity with
`|n_j(k)-n_i(k)|`.  Individual zero-entropy channel recovery does not supply
a common origin window: decode the ambient path and then shift by the
escaping graph offset.

## 9. Mandatory model tests

### 9.1 Iid XOR and noisy parity

Take vector letters iid over time with one-letter law (5.10).  Apply the
agreement-thinning kernel of Theorem 5.1 or the BSC kernel of Theorem 6.1
independently at every time.  Then each role-output pair is a genuine
canonical process-memoryless channel.  In particular, the external selector
gives a common BSC with `|a|<=1/r`; whenever (5.11) is positive, agreement
thinning gives a common BEC.

This does not challenge Theorems 2.1--3.2 because the vector process has
positive entropy.  It proves that one-letter positivity, every proper
product marginal, iid channel auxiliaries, and even an iid full joining do
not by themselves imply the no-go.  The zero-entropy disjointness step is
essential.

The iid noisy-parity joining is invariant and mixing, but it is not a
separated off-diagonal cluster of the fair Bernoulli generator: disjoint
cylinder supports make every such graph row exactly product for all large
separations.  It tests only arguments that have discarded graph provenance.

For a zero-entropy parity process, applying the same one-letter thinning
sitewise gives a mask correlated through the zero-entropy agreement process;
applying the role selector gives the discrepancies (7.8)--(7.11).  The
one-letter table survives and the process channel does not.

### 9.2 Singular zero-entropy and rank-one sources

For a mixing zero-entropy source with singular generator spectral measure,
each role is individually recovered from every positive BEC and
nondegenerate BSC.  In the singular case this can also be realized in the
first cyclic space by a spectral projection.  Separate channel outputs, or
the labeled multiplexing carrier (7.12), therefore exist.

No common raw channel exists for a nontrivial product pair of such sources.
Moreover a hidden external selector is already detected by (7.10) at some
nonzero lag.  A mixing rank-one tower can make the required finite decoder
window extremely large; neither tower approximation nor the linear
projection makes the distinct shifted channel outputs in (8.5) equal.

This is a stress model for decoder nonuniformity, not a failed
multiple-mixing example.

### 9.3 Horocycle finite generator

A finite generator of a zero-entropy mixing time-one horocycle map has
countable Lebesgue maximal spectral type.  It too is recovered from every
individual positive BEC and nondegenerate BSC, generally by a nonlinear
decoder.  A chosen centered coordinate may have no useful nonzero
two-point coefficient, so the elementary discrepancy (7.10) can be blind.

The posterior/common-noise theorem remains decisive because it uses the
zero entropy of the whole finite-alphabet process, not first spectral
chaos.  Some higher finite block witnesses the selector failure, and Theorem
4.1 selects such a block from the nonlinear decoder.  Hence common-channel
rigidity forces neither singular spectrum nor a compact factor and cannot
be fed into Host's theorem.

### 9.4 Conditional-iid reverse channels

One-letter feasible common BECs have the negative erased-posterior moments
(5.7); one-letter feasible common BSCs have the anti-iid noise moments
(6.17).  Therefore replacing the common-channel problem by conditionally
iid reverse roles destroys its feasible endpoint before any graph-origin
argument starts.  Independent noises give distinct outputs.  Identifying
the outputs forces exactly the cross-role dependence that the reverse-iid
model removes.

## 10. Arbitrary signed separated tuples and finite observables

Nothing above assumes `n_i(k)>=0`.  Translate the whole tuple by one common
integer to place any chosen leg, or the largest ordered time, at zero.
Invariance preserves every graph law and all channel identities.  After a
finite-permutation subsequence the times may be ordered, but all estimates
use only the absolute differences in (8.1).

For a fixed finite source block and output decoder block, the translated
physical supports belonging to distinct graph legs are disjoint for all
large `k`.  Ordinary twofold mixing then proves (8.3) and Lemma 8.4 for
offsets escaping in either direction.  No mixing rate is used, and the
finite decoder is fixed before `k` tends to infinity.

The one-letter selector identities also hold on an arbitrary signed bad
row.  For centered fair signs and `Y=X_K` with `K` uniform,

`E(X_iY)=1/r`.                                             (10.1)

For `theta=E product_(i<=r)X_i`, the complete identity is

`E(Y product_(j in J)X_j)
 =1/r` if `|J|=1`,

`=theta/r` if `|J|=r-1`,

`=0` if `|J|=0`, `2<=|J|<=r-2`, or `|J|=r`.             (10.2)

Indeed, expand over `K`.  If `K in J`, its sign cancels and leaves the
`J\{K}` moment; if `K notin J`, it leaves the `J union {K}` moment.  Proper
product and centering kill every term except the empty reduction at
`|J|=1` and the full-role extension at `|J|=r-1`.

Thus the selector retains `theta/r` only in another `r`-variable
correlation—`Y` plus `r-1` old roles.  It does not descend the defect to a
proper-order correlation.  Adding an independent sign of mean `b` scales
every nonzero value in (10.1)--(10.2) by `b`.

Thus an origin-only common `K` can manufacture the BSC singleton table from
proper independence but retains the top defect only at the same arity.
Making `K` into a stationary Bernoulli field creates (7.8)--(7.11), not a
canonical process channel.  Making it follow one graph offset creates
(8.5), not a common output.  This is the exact origin-versus-stationarity
boundary.

## 11. Exact gain and surviving gap

The route proves the following new package.

1. **Exact common-channel no-go.**  A common nondegenerate canonical BEC or
   BSC output of finitely many zero-entropy sources determines the same
   source path in every role.  Equations (3.3) and (3.6) are the raw-selector
   identities.
2. **Finite robustness at fixed parameter.**  One finite approximation to
   the unique canonical decoder separates every common output coupling from
   a nontrivial proper-product joining by a positive block-law gap.
3. **One-letter classification.**  BEC feasibility is exactly
   `pDelta_pi<=nu`; BSC feasibility is the dominated half-measure program
   (6.2).  Noisy parity and external selectors attain nontrivial parameters.
4. **Process obstruction.**  Positive-density iid stochastic domination of
   a nontrivial zero-entropy agreement process is impossible.  Hidden role
   selectors have the exact temporal discrepancy (7.10).
5. **Graph audit.**  One ambient channel produces shifted role outputs.
   Escaping graph provenance requires decoder radii tending to infinity and
   cannot be turned into a common finite origin decoder.

What is not proved is the existence of a common channel from a least-order
off-diagonal cluster.  R-202/R-231 give, for each role separately, canonical
noisy observations and recovery.  Conditional independence gives many
separate outputs.  The graph row gives one common base path with different
escaping reindexings.  None supplies one `Y` with the same raw channel law
relative to every role.

The first assertion that would close the route is therefore:

> From the one-orbit provenance of the separated graph approximants, build
> one origin-specific but shift-covariant Bernoulli selector and one common
> raw output whose fixed finite blocks approach the same nondegenerate
> canonical channel law relative to every role.

Theorem 4.1 shows that this assertion is already incompatible with the
proper-product cluster limit.  Consequently it cannot follow from weak graph
convergence, external selectors, agreement thinning, stochastic domination,
or finite decoder approximation.  A proposed construction must violate one
of their audited premises before reaching the limit.  Restating individual
recoverability, or placing role-specific channels inside one labeled
carrier, does not address the missing common-output identity.

## 12. Quantifier and completion audit

1. Posterior kernels and their Dirac atom maps are chosen on uncompleted
   standard-Borel path spaces; completed factor inclusions are taken only
   afterward.
2. The full tuple has zero entropy by the actual finite-block inequality
   (1.4), not by an informal claim about joinings.
3. Bernoulli disjointness is applied to an iid **process** selector and the
   full zero-entropy tuple.  One-letter independence from every role is not
   substituted for this hypothesis.
4. The same-law proof uses one canonical decoder because all pair laws are
   literally equal.  Isomorphic or role-projected channel laws need not have
   the same raw decoder input.
5. The finite witness `F` is selected after the channel parameter is fixed.
   No radius uniform as `p->0` or `a->0` is claimed.
6. In graph approximation, `F` is fixed before the separated-row limit.
   Decoder windows depending on `k` do not pass to Theorem 4.1.
7. Common external labels and channel noises are distinguished.  Independent
   role noises create distinct outputs; one common output creates the
   anti-iid identities (5.7) and (6.17).
8. Iid noisy parity is a positive-entropy invariant joining, not an
   off-diagonal cluster of its Bernoulli marginal.
9. Rank-one and horocycle systems test respectively linear/singular and
   nonlinear/Lebesgue decoder behavior.  Neither is asserted to fail
   multiple mixing.
10. Common translation handles arbitrary signed tuples.  No positivity or
    monotone ordering of the graph offsets is assumed.

R-238 is completed as a common-channel rigidity and construction no-go
audit.  It does not prove the unrestricted Rokhlin multiple-mixing
conjecture.
