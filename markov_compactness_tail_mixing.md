# R-144: compactness of cyclic Markov models and the escaping mixing modulus

## 0. Scope and verdict

R-134 proves that every fixed finite affine diagram of the binary simplex
field can be realized, up to arbitrary accuracy, inside an invertible
mixing finite-state Markov shift.  Both the register length and the sampling
homomorphism change with the diagram.  This note asks whether weak
compactness or a Baire diagonal can turn those finite models into one fixed
strongly mixing finite-alphabet process retaining a nonzero top correlation
on infinitely many pairwise-separated `r`-shapes.

There are two exact obstructions to the direct compactness argument.

1. In the canonical noisy-recurrence models the stationary register is
   uniform.  Every interval shorter than the register is therefore exactly
   iid fair.  As the register length tends to infinity, the processes
   converge weakly to the fair Bernoulli process, while their nonzero
   simplex coefficient remains on a cylinder whose diameter tends to
   infinity.  The defect literally escapes every fixed weak neighborhood.
2. More quantitatively, an `r`-shape with all proper sign marginals product
   and top coefficient `rho` forces the Rosenblatt past--future coefficient

   ```text
   alpha(gap)>=|rho|/4                                  (0.1)
   ```

   at every cut gap of the shape.  Thus the finite-state chains realizing
   increasingly separated shapes have mixing times tending to infinity.
   No common tail modulus can be retained through compactness, even when the
   innovation bias and hence `rho` are fixed independently of the register
   length.

For the faithful R-134 embeddings, there is also a sharp complementary
fact: every pair of fixed-radius cylinder functions decorrelates uniformly
over all separating lags as the register grows.  A bounded-weight Laurent
certificate joining two fixed blocks would lift to a binomial multiple of
the multivariate simplex polynomial, which is impossible; the required
certificate weight diverges and iid innovations attenuate it exponentially.
Thus the moving alpha dependence cannot be compressed to a fixed cylinder.

Finally, summable stationary `L1`/`L2` modifications cannot insert a fresh
coefficient of fixed size: changing one `r`-point coefficient by `Delta`
costs disagreement density at least `Delta/(2r)`.  An adaptive sequence of
finite-range Gibbs prefixes does give a genuinely nested, weakly convergent
stationary candidate retaining all earlier triple defects with one fixed
observable, but consecutive stages stay a fixed positive distance apart in
Ornstein's `d_bar`.  In the high-bias regime its compact limit is rigorously
nonmixing: the two-check identity
`(1+u^N)(1+u^N+u^(2N))=1+u^(3N)` transfers bias `a>1/2` to the fixed
two-point lower bound `2a-1` along escaping lags.

There is a stronger obstruction for every centered/common-kernel,
equal-positive-coupling Gibbs hierarchy, independent of certificate length
and of the initial bias.
The variational estimate makes the limiting selected-check deficits
summable, hence their biases tend to one.  Along those same separated
triples this creates a homogeneous norm-one off-diagonal cluster, which is
excluded by the exact R-099 norm-one theorem if the limiting process were
mixing.  More generally, positive weights with divergent total mass always
have a subsequence of selected biases tending to one and are excluded in
the same way.  A genuinely soft weighted hierarchy must therefore have
summable coupling strengths.  Summability of the strengths alone does not
give summable `d_bar` perturbations; Section 8.8 records an explicit
finite-range Ising stress test for that invalid inference.

This does not prove that an ordinary mixing counterexample cannot be made by
some different construction.  Ordinary transformation mixing quantifies
over each **fixed** pair of events separately; (0.1) uses a future event
which changes with the shape.  The precise sufficient compactness
hypothesis for ordinary mixing is eventual uniformity across approximants
for each fixed cylinder pair.  R-134 supplies no such tail estimate: it
controls finitely many cylinder laws and says only that each individual
approximant has some mixing threshold, which may depend on the register.

Accordingly the proposed compactness/Baire promotion is blocked at a
strictly identified quantifier.  Any future version must construct a nested
family which simultaneously preserves previously fixed bad shapes and
uniformizes every previously named fixed cylinder pair over its entire
infinite time tail.  Finite-window Markov realizability supplies neither
condition.

---

## 1. The topology and the exact mixing quantifiers

Let `A` be a finite alphabet, let `Omega=A^Z`, and let `M_sigma(Omega)` be
the compact metrizable space of shift-invariant Borel probability measures
with the weak topology.  One compatible metric is

```text
d(mu,nu)=sum_(L>=1) 2^(-L)
  max_(w in A^[-L,L]) |mu[w]-nu[w]|.                    (1.1)
```

For fixed cylinders `C,D` and fixed `n`, the functional

```text
c_(C,D,n)(mu)=|mu(C intersect sigma^(-n)D)-mu(C)mu(D)| (1.2)
```

is continuous.  The word **fixed** is essential; the family is not
equicontinuous when the supports or `n` escape.

Let `C_0` be the countable clopen cylinder algebra.  A stationary measure
`mu` is strongly mixing in the ordinary ergodic-theoretic sense exactly
when

```text
for all C,D in C_0, for all k>=1, there exists N such that
for all |n|>=N,             c_(C,D,n)(mu)<1/k.          (1.3)
```

Equivalently, as a subset of `M_sigma(Omega)`,

```text
Mix= intersection_(C,D,k) union_N intersection_(|n|>=N)
       {mu:c_(C,D,n)(mu)<1/k}.                          (1.4)
```

The cylinder criterion implies the full Borel criterion: approximate two
fixed Borel events in measure by fixed cylinders; invariance makes the
symmetric-difference error uniform in `n`.

Formula (1.4) displays why verifying that each approximant is mixing is not
a compactness hypothesis.  If `mu_j` is mixing, one only knows

```text
for all C,D,k, for all j, there exists N=N(C,D,k,j)
  for all |n|>=N, c_(C,D,n)(mu_j)<1/k.                  (1.5)
```

Weak convergence does not interchange `for all j there exists N_j` with
one tail bound that survives `j->infinity`.

### Proposition 1.1 (the precise sufficient compactness condition)

Suppose `mu_j->mu` weakly and, for every fixed `C,D in C_0` and
`epsilon>0`, there exist `N,J` such that

```text
c_(C,D,n)(mu_j)<epsilon
       for every j>=J and every |n|>=N.                 (1.6)
```

Then `mu` is strongly mixing.

#### Proof

Fix `C,D,epsilon` and take `N,J` from (1.6).  For any fixed `|n|>=N`, let
`j->infinity`.  Continuity of (1.2) gives

```text
c_(C,D,n)(mu)<=epsilon.                                 (1.7)
```

This holds simultaneously as a mathematical statement for every integer
in the tail.  Replacing `epsilon` by `epsilon/2` gives the strict version
of (1.3).  The cylinder criterion completes the proof.  QED.

Condition (1.6) is only fixed-test uniformity; it is weaker than a uniform
past--future mixing coefficient.  It is nevertheless absent from the
finite-diagram theorem.

### Two elementary topology warnings

Strong mixing is neither closed nor open in this topology.

* Let `mu_epsilon` be the stationary two-state Markov chain which flips its
  sign with probability `epsilon`, `0<epsilon<1`.  It is mixing.  As
  `epsilon->0`, it converges to
  `1/2 delta_(all +)+1/2 delta_(all -)`, which is not ergodic and hence not
  mixing.
* If `mu` is mixing and `nu` is any distinct invariant measure, then
  `(1-delta)mu+delta nu` is arbitrarily close to `mu` for small `delta` and
  is nonergodic whenever the two components are mutually singular ergodic
  measures.  Thus a finite weak neighborhood cannot certify the infinite
  tail in (1.3).

These facts do not themselves rule out a specialized Baire argument, but
they rule out treating mixing as a closed conclusion or as a finite list of
open requirements.

---

## 2. A separated top coefficient forces a slow alpha tail

For a stationary finite-alphabet process define the Rosenblatt coefficient

```text
alpha_mu(n)=sup{|mu(E intersect F)-mu(E)mu(F)|:
 E in sigma(X_t:t<=0), F in sigma(X_t:t>=n)}.           (2.1)
```

It is nonincreasing in `n`.  The condition `alpha_mu(n)->0` is stronger
than ordinary transformation mixing because the two events in (2.1) may
change with `n`.

### Lemma 2.1 (parity cut lower bound)

Let `t_0<...<t_(r-1)` and let `X_(t_i)` be sign variables.  Suppose every
proper subtuple is a product of fair signs and

```text
E product_(i=0)^(r-1) X_(t_i)=rho.                     (2.2)
```

Then, for every `0<=k<r-1`, with `g_k=t_(k+1)-t_k`,

```text
alpha_mu(g_k)>=|rho|/4.                                (2.3)
```

More generally, if the two proper block products below have means of
absolute value at most `epsilon`, the right side may be replaced by
`(|rho|-epsilon^2)/4`.

#### Proof

Put

```text
F_k=product_(i<=k)X_(t_i),
G_k=product_(i>k)X_(t_i).                              (2.4)
```

Both are fair signs by the proper-product hypothesis, and
`E(F_kG_k)=rho`.  After translating `t_k` to zero, the event
`{F_k=1}` is in the past sigma-field and `{G_k=sign(rho)}` is in the future
sigma-field starting at `g_k`.  Directly,

```text
|P(F_k=1,G_k=sign(rho))-P(F_k=1)P(G_k=sign(rho))|
 =|Cov(F_k,G_k)|/4=|rho|/4.                            (2.5)
```

If the means are not zero, the covariance is
`E(F_kG_k)-E(F_k)E(G_k)`, giving the final bound.  QED.

### Corollary 2.2 (no common alpha modulus)

Let `mu_m` contain such a shape with coefficient
`|rho_m|>=rho_0>0`, and suppose every cut gap tends to infinity.  Then no
function `a(n)->0` can satisfy

```text
alpha_(mu_m)(n)<=a(n)             for all m,n.          (2.6)
```

For every `epsilon<rho_0/4`, the alpha-mixing time

```text
tau_m(epsilon)=inf{N:alpha_(mu_m)(n)<epsilon for all n>=N}
                                                               (2.7)
```

is larger than every cut gap of the displayed shape, and in particular
tends to infinity.

#### Proof

Lemma 2.1 gives `alpha_(mu_m)(g_(m,k))>=rho_0/4` at each
cut.  This proves the mixing-time statement.  If (2.6) held, evaluating it
at any escaping cut gap would contradict `a(n)->0`.  QED.

This is a concrete obstruction to the strongest natural compactness
scheme: no uniform absolute-regularity, phi-mixing, or past--future alpha
bound can accompany a persistent separated simplex coefficient.  It does
not contradict ordinary mixing, because `G_k` in (2.4) changes with `m`.

---

## 3. Application to the R-134 noisy recurrence

Put `d=r-1>=2`, choose

```text
0<A_1<...<A_(d-1)<B,
z_(t+B)=z_t+sum_(i=1)^(d-1)z_(t+A_i)+xi_t    in F_2,   (3.1)
```

and let the innovations be iid with

```text
E(-1)^xi_t=rho,                  0<|rho|<1.             (3.2)
```

Equivalently, `P(xi_t=1)=(1-rho)/2`, fixed independently of `A_i,B`.
The `B`-bit companion register has uniform stationary law.  Both innovation
values have positive probability, the input is controllable, and the zero
state has a self-loop; hence the finite state chain is irreducible and
aperiodic, and its two-sided stationary shift is invertible and mixing.

Let `X_t=(-1)^(z_t)`.  At the recurrence simplex,

```text
E[X_0 product_(i<d)X_(A_i) X_B]=rho.                   (3.3)
```

Every proper subtuple of these `r` signs is exactly product fair.  Indeed,
the input sites lie among the independent coordinates of the uniform
register.  If a proper subtuple includes `X_B`, it omits at least one fair
input bit, which makes `X_B` uniform independent of the retained inputs.

### Proposition 3.1 (register mixing-time lower bound)

Let `g_k` be any gap after ordering
`0,A_1,...,A_(d-1),B`.  The observed binary process satisfies

```text
alpha_X(g_k)>=|rho|/4.                                  (3.4)
```

The full finite-state register chain has past--future coefficient at least
as large, and its worst-state total-variation distance from stationarity at
time `g_k` is at least `|rho|/4`.  Consequently its total-variation mixing
time at every tolerance below `|rho|/4` exceeds the largest cut gap.

#### Proof

Equation (3.4) is Lemma 2.1.  The observed process is a factor of the state
chain, so its event supremum cannot exceed the state-chain supremum.  For a
stationary Markov chain, conditioning on the state at time zero and using
the Markov property bounds its past--future alpha coefficient at time `n`
by

```text
sup_x ||P^n(x,.)-pi||_TV.                               (3.5)
```

Thus (3.4) supplies the same lower bound for (3.5).  QED.

The lower bound is independent of register dimension and remains positive
when the innovation probability is fixed.  Therefore the slow tail is not
an artifact of taking the noise to zero in order to approximate an exact
Haar constraint.

---

## 4. The canonical compact limit is Bernoulli

Let `mu_m` be recurrence processes (3.1) with `B_m->infinity`, arbitrary
allowed intermediate taps, and fixed innovation bias (3.2).

### Proposition 4.1 (all fixed windows are eventually iid)

For every interval `I subset Z` of length at most `B_m`, the word
`(z_t)_(t in I)` is uniform on `F_2^I`.  Hence

```text
mu_m -> beta_(1/2)                       weakly,        (4.1)
```

the fair Bernoulli measure.  At the same time the moving recurrence
simplex retains the fixed coefficient (3.3).

#### Proof

At every time the register

```text
(z_t,z_(t+1),...,z_(t+B_m-1))                           (4.2)
```

has uniform law on `F_2^(B_m)`, because each innovation-conditioned state
map is a permutation and the uniform law is stationary.  Thus every
subword of (4.2), in particular every interval of length at most `B_m`, is
iid fair.  Every fixed cylinder is supported in such an interval for all
large `m`, proving (4.1).  Equation (3.3) is an exact recurrence identity
and is unchanged.  QED.

This gives an explicit failure of equicontinuity for the moving cylinder
functionals

```text
Phi_m(nu)=E_nu[X_0 product_(i<d)X_(A_i(m))X_(B_m)].     (4.3)
```

Although `mu_m->beta_(1/2)`, one has

```text
Phi_m(mu_m)=rho,             Phi_m(beta_(1/2))=0.       (4.4)
```

Continuity of each fixed `Phi_m` does not give uniform continuity in `m`
for the weak metric (1.1).  Therefore choosing a compact cluster point of
the R-134 models loses exactly the desired coefficient.

---

## 5. Fixed-radius two-block correlations vanish uniformly

The alpha lower bound in Section 2 uses a future event whose support grows
with the simplex.  For the faithful affine embeddings used by R-134, that
dependence cannot be compressed into a cylinder of one fixed radius.  The
reason is an exact certificate-weight divergence.

Write

```text
P(u)=1+u_1+...+u_d in F_2[u_1^(+-1),...,u_d^(+-1)],
alpha_m(v)=sum_i A_i(m)v_i,
p_m(z)=1+sum_i z^(A_i(m)).                              (5.1)
```

Assume the pointwise-faithful escape condition

```text
|alpha_m(v)|->infinity       for every fixed v!=0.      (5.2)
```

This is exactly the no-fixed-kernel condition of the R-134 affine
embedding.  The superincreasing choices in its finite-diagram theorem have
(5.2).

### Proposition 5.1 (Fourier law of the noisy recurrence)

For a finite Laurent polynomial `f in F_2[z^(+-1)]`, let `chi_f` be the
corresponding sign character of the binary process (3.1).  Then

```text
E_(mu_m) chi_f = 0,                         if p_m does not divide f,
E_(mu_m) chi_f = rho^(wt(q)),               if f=p_m q. (5.3)
```

The quotient `q` is unique.

#### Proof

Multiplying the recurrence characters at the shifts in `supp(q)` cancels
every state bit in pairs and leaves the product of the corresponding
innovation signs.  Independence gives `rho^(wt(q))`.

Conversely, shift `f` so that it is an ordinary polynomial and divide by
the monic degree-`B_m` polynomial `p_m`.  If the remainder is nonzero, the
character contains a nontrivial linear form of the uniform `B_m`-bit
register, independently of whatever innovation character also occurs.
Its conditional expectation over the register is zero.  A zero remainder
is exactly divisibility by `p_m`.  Since the Laurent ring is a domain, the
quotient is unique.  QED.

### Lemma 5.2 (finite two-cluster forcing)

Fix integers `L,K>=1`.  For all sufficiently large `m`, there is no
nonzero Laurent polynomial `q` with `wt(q)<=K` for which

```text
supp(p_mq) subset I union J,                             (5.4)
```

where `I,J` are arbitrary integer intervals, each of diameter at most
`2L`.  The intervals and their separation may depend on `m` and `q`.

A sufficient finite hypothesis at one stage is

```text
|alpha_m(v)|>2L
 for every 0!=v in Z^d with ||v||_1<=4K+4.              (5.5)
```

#### Proof

Let `S=supp(q)`.  Regard `p_mq` as the mod-two boundary of the family of
translated simplices

```text
t+{0,A_1(m),...,A_d(m)},              t in S.           (5.6)
```

Make a graph on `S`: join `t,t'` if an occurrence in the simplex based at
`t` equals an occurrence in the simplex based at `t'`.  Thus an edge gives

```text
t'-t=alpha_m(e_i-e_j)                                  (5.7)
```

for two roles `i,j`, where `e_0=0`.  Boundaries belonging to different
connected components cannot cancel each other.

Fix one component and a root `t_*`.  Along paths of at most `K-1` edges,
every base point has a representation

```text
t=t_*+alpha_m(v_t),             ||v_t||_1<=2K.          (5.8)
```

Condition (5.5) makes these vector labels consistent and makes `alpha_m`
injective on every difference of labels occurring after one further
simplex role is added.  Consequently all cancellations in this physical
component lift exactly to cancellations in the formal Laurent product

```text
P(u) Q_*(u),          Q_*(u)=sum_(t in component)u^(v_t). (5.9)
```

Every surviving physical boundary point in the component is
`t_*+alpha_m(w)` for a formal exponent `w` in (5.9).  If two distinct
surviving points lay in the same interval `I` or `J`, their difference
would be `alpha_m(w-w')`, of absolute value at most `2L`, while
`||w-w'||_1<=4K+4`.  Condition (5.5) forces `w=w'`, a contradiction.
Therefore this component has at most one surviving term in each interval,
so `P Q_*` has at most two monomials.

It cannot have zero terms because the Laurent ring is a domain.  It cannot
have one term because the nonunit `P` does not divide a monomial.  It cannot
have two terms either: if

```text
P Q_*=u^a+u^b,                                         (5.10)
```

then the quotient by `(P)` would identify two distinct monomials.  But
eliminating `u_d=1+u_1+...+u_(d-1)` embeds that quotient into

```text
F_2[u_1^(+-1),...,u_(d-1)^(+-1),
    (1+u_1+...+u_(d-1))^(-1)],                          (5.11)
```

where prime valuations show that distinct group monomials remain distinct
for `d>=2`.  This contradiction proves the finite assertion.  Condition
(5.2), applied to the finite ball in (5.5), proves the eventual assertion.
QED.

### Theorem 5.3 (uniform fixed-cylinder decorrelation)

Fix `L` and let `F,G` be functions bounded by one, each depending only on
the coordinates in `[-L,L]`.  For every `K`, all sufficiently large `m`
satisfy

```text
sup_(|n|>2L)
 |E_(mu_m)[F (G o sigma^n)]-E_(mu_m)F E_(mu_m)G|
 <=2^(2L+1)|rho|^K.                                    (5.12)
```

In particular,

```text
lim_(m->infinity) sup_(|n|>2L)
 |Cov_(mu_m)(F,G o sigma^n)|=0.                         (5.13)
```

#### Proof

For large `m`, each individual `[-L,L]` block has the fair product law by
Proposition 4.1.  Expand `F` and `G` in their normalized Walsh bases.  In
the covariance, constant terms cancel, and each remaining term is a
character

```text
chi_(a+z^n b),                                         (5.14)
```

where `a,b` are nonzero and supported in two intervals of diameter `2L`.
By Proposition 5.1 it vanishes unless `a+z^n b=p_mq`.  Lemma 5.2 then gives
`wt(q)>K`, so every nonzero term has magnitude at most `|rho|^K`.

For a function bounded by one on a binary cube of size `M=2L+1`, Parseval
and Cauchy--Schwarz give Walsh coefficient `l1` norm at most `2^(M/2)`.
The product of the two coefficient sums is at most `2^M`, proving (5.12).
Since `K` is arbitrary and `|rho|<1`, (5.13) follows.  Negative `n` is the
same after interchanging the blocks.  QED.

Theorem 5.3 is the requested fixed-cylinder verdict.  The moving register
cut has covariance `rho`, but every fixed-radius attempt to encode that cut
requires a quotient/certificate `q` whose weight tends to infinity.  The
iid innovation channel attenuates it by `|rho|^(wt(q))`.  Thus the alpha
obstruction cannot be strengthened to a fixed-cylinder obstruction for
these faithful recurrence models; on the contrary, their fixed cylinders
are uniformly decorrelated over the whole separated tail.

This also verifies the sufficient limit condition (1.6) directly for this
family.  Its compact limit is mixing for the uninteresting reason already
identified in Proposition 4.1: it is Bernoulli and none of the moving bad
shapes becomes a fixed cylinder of the limit.

---

## 6. Coupled modifications cannot insert infinitely many fixed defects

Weak topology is therefore the only remaining compactness regime.  Any
convergence based on summable coordinate modifications is too strong.  The
following uniform triangle inequality makes this exact.

### Lemma 6.1 (stationary modification bound)

Let `(X,Y)` be a stationary coupling of two sign processes and put

```text
delta=P(X_0!=Y_0).                                     (6.1)
```

For every integer tuple `(t_1,...,t_r)`, with repetitions allowed,

```text
|E product_i X_(t_i)-E product_i Y_(t_i)|
 <=2r delta
 =r E|X_0-Y_0|
 =(r/2)||X_0-Y_0||_2^2.                               (6.2)
```

Consequently, in Ornstein's stationary joining distance

```text
d_bar(mu,nu)=inf P(X_0!=Y_0),                          (6.3)
```

the difference of every `r`-point sign coefficient is at most
`2r d_bar(mu,nu)`, uniformly over the time tuple.

#### Proof

The telescoping identity for two products of signs gives the pointwise
bound

```text
|product_iX_(t_i)-product_iY_(t_i)|
 <=sum_i |X_(t_i)-Y_(t_i)|.                            (6.4)
```

Take expectations and use stationarity.  For signs,
`E|X_0-Y_0|=2delta` and
`||X_0-Y_0||_2^2=4delta`.  Infimizing over stationary couplings gives the
last assertion.  QED.

### Corollary 6.2 (fixed cost of a fresh shape)

Suppose an old process has coefficient of absolute value at most
`epsilon` on a shape and a new process has coefficient at least `rho_0` in
the same chosen sign orientation, where `rho_0>epsilon`.  Then every
stationary coupling obeys

```text
P(X_0!=Y_0)>=(rho_0-epsilon)/(2r),                     (6.5)
||X_0-Y_0||_1>=(rho_0-epsilon)/r,
||X_0-Y_0||_2>=sqrt(2(rho_0-epsilon)/r).               (6.6)
```

Thus neither summable `L1`/`L2` coordinate changes nor a `d_bar`-Cauchy
sequence can insert a fixed positive defect at infinitely many genuinely
fresh shapes.  If the modification is confined to a stationary marker set
`M` (the two names agree off `M`), its density must be at least the right
side of (6.5).  Pairwise disjoint correction layers can therefore insert at
most

```text
floor(2r/(rho_0-epsilon))                              (6.7)
```

such defects.

This bound is independent of the diameter of the new shape.  Sparse tower
or marker corrections cannot evade it while their total modified density
is summable.

### A capacity version

For an exact proper-product binary `r`-row with top coefficient `rho`, put

```text
U=X_(t_0),       V=product_(i=1)^(r-1)X_(t_i).         (6.8)
```

Then `U,V` are fair signs with correlation `rho`, and the entire dependence
between the anchor and the remote row is its parity.  Hence

```text
I(U;X_(t_1),...,X_(t_(r-1)))=I(U;V)=c(rho),            (6.9)
c(rho)=1/2[(1+rho)log(1+rho)+(1-rho)log(1-rho)].       (6.10)
```

If a proposed layered construction makes remote parity decoders
`V_1,...,V_N` centered and mutually orthogonal in `L2`, while
`E(UV_j)=rho`, Bessel's inequality gives

```text
N rho^2<=1.                                            (6.11)
```

Thus infinitely many independent or orthogonal fresh reservoirs cannot all
carry a fixed bias.  This is only a capacity audit, not a general
obstruction: a hierarchical construction may reuse one highly redundant
selector, in which case neither the mutual informations nor the Bessel
costs add.  Any viable nonsummable hierarchy must use precisely such reuse.

---

## 7. A genuinely nested weak compactness candidate

There is an exact construction showing that weak convergence, unlike
`d_bar` convergence, can retain a fixed observable and every previously
inserted bad shape.  It produces a common stationary limit but does not
prove that this limit is mixing.

Let

```text
d_0=1+u+u^2,
p_k=d_0^(2^k)=1+u^(2^k)+u^(2^(k+1)).                   (7.1)
```

Fix `lambda>2log(2)` and put

```text
a=1-log(2)/lambda>1/2.                                 (7.2)
```

Choose indices `k_1<k_2<...` recursively.  Given the finite-prefix law
`mu_(j-1)` below, choose `k_j` so large that its threefold coefficient on
`p_(k_j)` has absolute value below `a/4`.  This is possible because
`mu_(j-1)` is a finite-state mixing Markov shift and hence mixing of all
orders, while the three sites in (7.1) become pairwise separated.

For the selected prefix define the finite-range potential

```text
Phi_j(x)=lambda sum_(l=1)^j chi_(p_(k_l))(x).           (7.3)
```

Its positive transfer matrix has a unique primitive finite-state Gibbs/
Markov law `mu_j`, so `mu_j` is mixing of all orders.  If

```text
b_(j,l)=E_(mu_j)chi_(p_(k_l)),                         (7.4)
```

the variational principle tested on the all-plus configuration gives

```text
h(mu_j)+lambda sum_(l<=j)b_(j,l)>=lambda j.            (7.5)
```

Since `h(mu_j)<=log2` and every `b_(j,l)<=1`,

```text
b_(j,l)>=a                    for every l<=j.           (7.6)
```

The potential is invariant under addition of the four-element kernel of
the cellular map `Phi_(d_0)`.  Uniqueness of the one-dimensional DLR law
therefore makes `mu_j` invariant under this kernel.  Fourier coefficients
outside the ideal `(d_0)` vanish.  Every nonempty proper subpolynomial of
`p_(k_l)` lies outside `(d_0)` because `d_0` divides `1+u^n` exactly when
`3|n`, whereas neither `2^k` nor the difference of the two nonzero
exponents is divisible by three.  Thus every selected proper row is exactly
product fair at every later stage.

Compactness supplies a subsequence `mu_(j_s)->mu_infinity`.  For every fixed
`l`, (7.6) and cylinder continuity give

```text
E_(mu_infinity)chi_(p_(k_l))>=a,                       (7.7)
```

and all its proper submoments are zero.  Hence `mu_infinity` is one
stationary binary process, with one fixed coordinate observable, retaining
an infinite pairwise-separated family of proper-product triple defects.

### Proposition 7.1 (the hierarchy is necessarily non-Cauchy in name)

At the newly chosen shape `p_(k_j)`, the old law has coefficient below
`a/4` while the new law has coefficient at least `a`.  Therefore

```text
d_bar(mu_(j-1),mu_j)>=3a/(8r),             r=3.        (7.8)
```

More generally the coordinate `L1` and `L2` costs obey (6.6) with
`rho_0-epsilon=3a/4`.  Thus the compact subsequence converges only weakly;
there is no summable stationary name coupling behind it.

#### Proof

The recursive choice of `k_j`, (7.6), and Corollary 6.2 give (7.8).  QED.

This is the exact nonsummable-but-weakly-convergent candidate requested by
the compactness audit.  In its high-bias form it can be eliminated by a
fixed-cylinder identity which is invisible at each finite stage's eventual
tail.

### Proposition 7.2 (the nested Gibbs limit has a fixed pair obstruction)

For every selected `p_(k_l)`, put `N_l=2^(k_l)`.  Every weak cluster
`mu_infinity` constructed above satisfies

```text
E_(mu_infinity) X_0 X_(3N_l)>=2a-1>0.                 (7.9)
```

Since `N_l->infinity`, `mu_infinity` is not mixing.

#### Proof

In `F_2[u,u^(-1)]` one has the two-check certificate

```text
(1+u^N)(1+u^N+u^(2N))=1+u^(3N).                       (7.10)
```

Let `Z=chi_(p_(k_l))`.  Stationarity and (7.7) give
`E Z>=a` and `E(U^N Z)>=a`.  For arbitrary signs `A,B`,

```text
E(AB)>=E A+E B-1,                                     (7.11)
```

because `{AB=-1}` is contained in `{A=-1} union {B=-1}`.
Apply this to `Z,U^N Z`.  Their product is the endpoint character in
(7.10), proving (7.9).  Ordinary twofold mixing would send (7.9) to zero,
so the cluster is not mixing.  QED.

More generally, if a binomial endpoint is the product of `C` translated
check signs, each of mean at least `b`, the union bound gives

```text
E(endpoint)>=1-C(1-b)=Cb-(C-1).                       (7.12)
```

Thus every bounded-certificate nested Gibbs scheme is nonmixing once its
common check bias exceeds `1-1/C`.  A small fixed bias can avoid this
particular triangle threshold, and a faithful hierarchy has certificate
weight tending to infinity by Lemma 5.2.  Such a hierarchy would require a
different nested finite-intersection construction; it is not supplied by
the Frobenius Gibbs prefixes above.

---

## 8. Arbitrary-bias audits: tensorization and long certificates

The high-bias threshold in Proposition 7.2 cannot be removed by formal
replication or by a positive-definite inequality depending only on the
individual check bias.  There are exact counterformulas for both ideas.

### Theorem 8.1 (independent-copy no-distillation)

Let one `r`-party sign row have the pure parity law

```text
P(x_1,...,x_r)=2^(-r)(1+rho product_i x_i),
                         |rho|<=1.                    (8.1)
```

Take `N` independent copies.  For each role let
`h_i:{+-1}^N->[-1,1]` be balanced under the uniform measure, and write its
Walsh expansion as

```text
h_i(x)=sum_(S subset [N]) hhat_i(S) product_(a in S)x_a. (8.2)
```

Then

```text
E product_(i=1)^r h_i(X_i^1,...,X_i^N)
 =sum_(empty!=S subset[N]) rho^(|S|) product_i hhat_i(S), (8.3)
```

and consequently

```text
|E product_i h_i|<=|rho|.                              (8.4)
```

#### Proof

After expanding the product, independence over copy labels makes a term
nonzero only when, at each label `a`, either no role or every role uses
that label.  Hence all role supports must equal one common `S`, and the
copy expectation is `rho^(|S|)`, proving (8.3).  Balance removes
`S=empty`.

Since `|rho|^(|S|)<=|rho|` on nonempty `S`, generalized Holder and Parseval
give

```text
sum_S product_i |hhat_i(S)|
 <=product_i (sum_S |hhat_i(S)|^r)^(1/r)
 <=product_i ||h_i||_2<=1.                             (8.5)
```

This proves (8.4).  Dictators on one common copy show that the bound is
sharp.  QED.

Thus independent tensor layers and arbitrary balanced local Boolean
processing cannot turn a small `rho` into the high-bias regime of
Proposition 7.2.

### Proposition 8.2 (no certificate-length-free endpoint bound)

Let `p` be a finite binary Laurent filter with nonzero constant and leading
terms, and let `0<|rho|<1`.  There is a stationary mixing finite-state sign
process for which the syndrome signs

```text
Y_t=chi_(u^t p)(X)                                     (8.6)
```

are iid with mean `rho`.  Consequently, whenever

```text
p q=1+u^L,                 wt(q)=C,                    (8.7)
```

one has the exact endpoint coefficient

```text
E X_0X_L=rho^C.                                        (8.8)
```

#### Proof

Use the noisy companion recurrence with innovation sign mean `rho`, as in
Proposition 5.1.  The syndrome is exactly the iid innovation process, and
the uniform register makes the finite-state chain stationary, irreducible,
and aperiodic.  Multiplying the `C` syndrome signs indexed by `supp(q)`
gives (8.8).  QED.

Therefore stationarity, positivity, all overlap identities, and the
binomial certificate alone admit endpoint size `|rho|^C`.  Along faithful
filters the minimal `C` tends to infinity by Lemma 5.2, so no positive
lower bound depending only on `rho` and independent of certificate length
can be valid.  The union-bound estimate (7.12) is useful only above its
explicit threshold; an `L2` or Gram argument cannot universally replace it
by a length-free positive function.

### Proposition 8.3 (entropy/energy cost of a nonsummable weak hierarchy)

Let `p_1,...,p_N` be linearly independent binary characters supported in a
finite window `W`, and suppose a law `nu_W` satisfies

```text
E_(nu_W)chi_(p_j)>=rho_0>0             for all j.       (8.9)
```

Relative to fair product measure `beta_W`,

```text
D(nu_W||beta_W)>=N c(rho_0),                          (8.10)
||dnu_W/dbeta_W||_2^2>=1+N rho_0^2,                   (8.11)
```

where `c` is (6.10), whenever the density in (8.11) exists.

#### Proof

Linear independence makes the vector
`(chi_(p_1),...,chi_(p_N))` uniform on `{+-1}^N` under `beta_W`.  Data
processing and the maximum-entropy bound for biased signs give

```text
D(nu_W||beta_W)
 >=N log2-H_(nu_W)(chi_(p_1),...,chi_(p_N))
 >=sum_j [log2-H_2((1+E chi_(p_j))/2)]
 >=N c(rho_0).                                         (8.12)
```

For (8.11), Parseval says that the squared `L2(beta_W)` norm of the density
is the sum of squares of all its Fourier coefficients; retain the constant
and the `N` displayed coefficients.  QED.

For the Frobenius trinomials the highest exponents are distinct, so the
characters are linearly independent and Proposition 8.3 applies.  The
cost is linear in the number of inserted scales, confirming that their
weak hierarchy is genuinely nonsummable.  It is not an entropy-rate
contradiction: the containing window grows exponentially faster than `N`,
so `N c(rho_0)/|W|` may tend to zero.  A successful small-bias hierarchy
would have to absorb exactly this unbounded but zero-density information
cost while retaining ordinary fixed-cylinder mixing.

### Proposition 8.4 (graphical Fourier formula for a finite Gibbs prefix)

Fix filters `p_1,...,p_J`, coupling `lambda>0`, and put
`tau=tanh(lambda)`.  On the cyclic group `Z/NZ`, label every translated
check by `(l,t)`, and for a subset `S` of check labels put

```text
partial S=sum_((l,t) in S) u^t p_l
                  in F_2[u,u^(-1)]/(u^N-1).            (8.13)
```

For the periodic finite-volume Gibbs law,

```text
muhat_(J,N)(f)=
 [sum_(S:partial S=f) tau^(|S|)]
 /[sum_(S:partial S=0) tau^(|S|)].                     (8.14)
```

Let `mu_J` be its unique infinite-volume one-dimensional Gibbs law and let
`g_J=gcd(p_1,...,p_J)`.  Then

```text
muhat_J(f)=0                    if f notin (g_J),       (8.15)
muhat_J(f)>0                    if 0!=f in (g_J).       (8.16)
```

If `f` has a translated-check certificate of total weight `C`, then

```text
muhat_J(f)>=tau^C.                                    (8.17)
```

#### Proof

Use

```text
exp(lambda chi_h)=cosh(lambda)(1+tau chi_h)             (8.18)
```

for every check in the finite-volume density.  After expanding, uniform
Haar expectation kills every character except the zero character, giving
the denominator in (8.14); inserting `chi_f` gives its numerator.

If `R` is a certificate with `partial R=f`, toggling
`S |-> S symmetric_difference R` is a bijection from the zero-boundary
families to the `f`-boundary families, and

```text
tau^(|S symmetric_difference R|)>=tau^C tau^(|S|).    (8.19)
```

This proves (8.17) in every sufficiently large cyclic volume and hence in
the unique thermodynamic limit.  The potential is invariant under adding
any configuration in `ker Phi_(g_J)`.  Uniqueness of the DLR law makes
`mu_J` invariant under that finite-kernel translation, so Haar duality
gives (8.15).  Conversely Bezout in the Laurent PID represents every
`f in (g_J)` by finitely many translated selected checks; (8.17) gives
(8.16).  QED.

For character cylinders `chi_a,chi_b`, the exact covariance is therefore

```text
Cov_(mu_J)(chi_a,U^n chi_b)
 =muhat_J(a+u^n b)-muhat_J(a)muhat_J(b).               (8.20)
```

In the common-`d_0` construction, individual signs are centered and
`muhat_J(1+u^n)` is positive exactly when `3|n`; its quantitative size is
controlled from below by the minimum selected-check certificate.  Formula
(8.14) supplies no corresponding uniform upper bound when `J tau` grows:
the number of long certificates can compensate their individual weights.
This is the precise transfer/Fourier form of the remaining tail problem.

### Proposition 8.5 (equal-coupling energy and weighted endpoint descent)

For the equal-coupling prefix laws of Section 7,

```text
sum_(l<=J)(1-b_(J,l))<=log2/lambda.                    (8.21)
```

Hence any weak cluster with limiting selected biases `b_l` satisfies

```text
sum_(l>=1)(1-b_l)<=log2/lambda,                         (8.22)
```

so `b_l->1` and the selected-check failure probabilities are summable.  If
a finite binomial certificate uses `c_l` translated checks of scale `l`,
then its endpoint sign `E` obeys

```text
E_(mu_infinity)E>=1-sum_l c_l(1-b_l).                  (8.23)
```

#### Proof

Rearrange the variational estimate (7.5) and use
`h(mu_J)<=log2` to get (8.21).  For each fixed initial segment, pass to the
weak cluster and then use monotone convergence to obtain (8.22).  A
certificate product is negative only if at least one of its check signs is
negative.  The union bound, with
`P(check_l=-1)=(1-b_l)/2`, gives (8.23).  QED.

Thus equal nondecaying couplings do much more than retain a fixed lower
bias: their defects from exact checks are summable across scales.  Any
cross-scale Bezout family for which the weighted sum in (8.23) tends below
one produces a fixed nondecaying two-point coefficient.  The only escape is
for every endpoint certificate to repeat the rare inaccurate scales so
many times that its multiplicities outrun the summable deficit tail.

### Proposition 8.6 (positive-weight dichotomy and norm-one exclusion)

Let `p_l=1+u^(A_l)+u^(B_l)` be any triple shapes with

```text
min(A_l,B_l-A_l)->infinity.                            (8.24)
```

For positive weights `lambda_l`, let `mu_J` be the equilibrium law of the
finite-range potential

```text
Phi_J=sum_(l<=J)lambda_l chi_(p_l),                    (8.25)
```

and let a subsequence converge weakly to `mu_infinity`.  Assume that the
coordinate sign is centered under `mu_infinity` (as it is in the
common-`d_0` kernel constructions below), and write

```text
b_l=E_(mu_infinity)chi_(p_l).                          (8.26)
```

Then

```text
sum_l lambda_l(1-b_l)<=log2.                          (8.27)
```

Consequently:

1. if `sum_l lambda_l=infinity`, then `mu_infinity` is not mixing;
2. if `b_l<=1-delta` eventually for some `delta>0`, then
   `sum_l lambda_l<infinity`.

In particular every centered/common-kernel equal-positive-coupling weak
cluster is nonmixing, even when all binomial certificate lengths tend to
infinity.

#### Proof

The variational principle, tested on the all-plus fixed point, gives

```text
h(mu_J)+sum_(l<=J)lambda_l b_(J,l)
    >=sum_(l<=J)lambda_l.                              (8.28)
```

Since `h(mu_J)<=log2`, for every fixed `L<=J`,

```text
sum_(l<=L)lambda_l(1-b_(J,l))<=log2.                  (8.29)
```

Pass first to the chosen weak cluster with `L` fixed and then let
`L->infinity`.  This proves (8.27).

Suppose the total weight is infinite.  For every `k`, the set

```text
{l:b_l<=1-1/k}                                        (8.30)
```

has finite `lambda`-mass by (8.27), whereas the full index set has
infinite mass.  We may therefore choose increasing `l_k` such that

```text
b_(l_k)>1-1/k.                                        (8.31)
```

If `mu_infinity` were mixing, take the off-diagonal joining laws of

```text
(X,T^(A_(l_k))X,T^(B_(l_k))X).                        (8.32)
```

Condition (8.24) and twofold mixing make every pair marginal converge to
the product.  Compactness gives a cluster joining `lambda`, and (8.31)
makes

```text
x_0 x_1 x_2=1                         lambda-a.s.      (8.33)
```

for the centered coordinate sign.  This is exactly the same-observable
norm-one sector of R-099, Theorem 5.1: its hypotheses are a separated
off-diagonal cluster, a product marginal on the two input roles, and the
deterministic sign product (8.33).  That theorem proves such a cluster is
impossible for a mixing `Z`-automorphism.  Hence `mu_infinity` is not
mixing.  Finally, if `b_l<=1-delta` eventually, (8.27) gives
`delta sum_(l large)lambda_l<=log2`; adding the finite initial segment
proves summability.  QED.

The reference to R-099 is not an induction or a multiple-mixing
assumption.  Its proof codes the single centered sign process, derives the
convolution-power equation from (8.33), and uses the one-variable Laurent
PID to show that a mixing factor would have to be the full Bernoulli shift,
where the displayed separated triple moment is zero.

### 8.7 Unbounded-certificate geometry (equal weights still fail)

The short identity (7.10) is avoidable while retaining exact proper-row
centering.  This leaves a sharper algebraic stress test for endpoint-
certificate arguments.  It is not, with equal positive couplings, a mixing
candidate after Proposition 8.6.

Choose integers

```text
p_j=1+u^(A_j)+u^(B_j),
A_j=1 (mod 3),             B_j=2 (mod 3),              (8.34)
```

recursively, with `0<A_j<B_j`, all three gaps tending to infinity, and so
that for a prescribed `K_j->infinity`,

```text
|v_1A_j+v_2B_j|>j
 for every 0!=(v_1,v_2) with |v_1|+|v_2|<=4K_j+4.      (8.35)
```

Such a choice is elementary: after choosing a sufficiently large
`A_j=1 mod 3`, only finitely many intervals and residue-compatible values
of `B_j` are forbidden by (8.14), so choose a much larger
`B_j=2 mod 3`.  Additional finite separation thresholds can be imposed at
the same time.

The congruences in (8.34) give

```text
d_0=1+u+u^2 divides p_j,                               (8.36)
```

while no monomial or proper binomial subcheck lies in `(d_0)`.  Lemma 5.2
with `L=0` and (8.35) gives the growing endpoint-certificate bound

```text
p_j q=monomial+monomial       => wt(q)>K_j.             (8.37)
```

For the multi-filter problem the relevant quantity is

```text
C_J(n)=min{sum_(l<=J)wt(q_l):
             sum_(l<=J)p_lq_l=1+u^n}.                  (8.38)
```

The recursion can be strengthened so that

```text
for every K there is R_K with
C_J(n)>K for every J and every |n|>R_K.                (8.39)
```

Here is the finite forcing argument.  With the old filters fixed, a network
of at most `K` translated checks whose boundary is a binomial has one
connected cancellation-incidence component; otherwise each nonzero
component has at least two boundary points.  In that component every
translation base differs from a root by a sum of at most `K` old role
differences and the two new differences `A_j,B_j`.  There are only finitely
many labeled incidence patterns.  Treat the two new differences as formal
variables `U,V`.  Modulo `1+U+V`, elimination `V=1+U` embeds the formal
quotient into a Laurent localization, so no pattern involving the new
simplex can have a two-monomial boundary identically.  Each accidental
physical binomial therefore imposes one of finitely many nonzero integer
linear equations in `A_j,B_j`, with constants determined by the old
filters.  Choose the new values superincreasing, in the residue classes
(8.34), outside those finitely many equations.  The remaining patterns use
old filters only, and their endpoint differences form a finite set for the
fixed weight cap `K`.  Imposing this for caps `K_j->infinity` proves (8.39)
by induction.

Now repeat the adaptive Gibbs-prefix construction of Section 7 with these
`p_j`: before choosing `(A_j,B_j)`, put its three sites beyond the
threefold-mixing threshold of the preceding finite-state prefix; then add
`lambda chi_(p_j)` to the finite-range potential.  Every prefix is a
primitive mixing Markov law, every old and new selected bias is at least
`a=1-log2/lambda`, and invariance under `ker Phi_(d_0)` makes every proper
selected row exactly product.  Any weak cluster measure retains all these
fixed shapes and one fixed coordinate observable.  Lemma 6.1 again makes
successive prefixes a fixed positive distance apart in `d_bar`.

All prefix laws live on the same coordinate shift, but they are not
projectively consistent and no stationary coupling between consecutive
prefixes is asserted.  Adding a new interaction may change every old
finite-dimensional distribution and may lower an old check bias.  What
survives exactly is the uniform inequality (7.6), and after extraction the
individual fixed-cylinder limits.  The stronger energy ledger (8.21)--
(8.22) also survives and makes the final check deficits summable.

Unlike the Frobenius choice, (8.37) prevents every bounded-check triangle
promotion for one scale, and (8.39) prevents a bounded cross-scale network
from reaching escaping endpoints.  Proposition 8.2 shows why using a long
certificate gives no uniform lower bound: independent syndrome noise would
attenuate it like `a^(wt(q))`.  Proposition 8.3 supplies only an unbounded
zero-density information cost.  No fixed-cylinder mixing estimate is known
for the **multi-filter Gibbs prefixes**, because adding one far but
translation-invariant interaction changes the specification at every site.

Thus (8.34)--(8.39) show that no bounded translated-check network need
produce a two-point endpoint.  Nevertheless the equal-coupling cluster is
nonmixing for a different, origin-sensitive reason: (8.22) gives
`b_l->1`, and Proposition 8.6 invokes the exact homogeneous norm-one
off-diagonal exclusion.  Certificate escape therefore does not rescue any
positive nonsummable-weight version.

To keep a genuinely soft profile, for example

```text
0<rho_0<=b_l<=1-delta,                                (8.40)
```

one must replace the common coupling by positive summable weights
`lambda_l`, by Proposition 8.6.  No construction in this note proves that
such vanishing direct couplings can retain the lower bound in (8.40) after
all later interactions are added.

### 8.8 Summable strengths do not automatically give `d_bar` stability

It would be circular to combine `sum lambda_l<infinity` with Lemma 6.1
without first constructing stationary couplings whose disagreement costs
are summable.  There is no modulus of this kind for finite-range Gibbs laws
which is uniform over the background interaction.

Indeed, let `nu_(J,h)` be the unique one-dimensional nearest-neighbor Ising
law with potential

```text
J x_0x_1+h x_0.                                       (8.41)
```

It is a primitive two-state Markov law for every finite `J,h`.  Transfer-
matrix diagonalization gives

```text
E_(nu_(J,h))X_0
 =sinh(h)/sqrt(sinh(h)^2+exp(-4J)).                    (8.42)
```

At `h=0` the mean is zero.  Taking `J_k=k` and `h_k=exp(-k)` makes the
potential perturbation `||h_kx_0||_infinity` tend to zero while the mean in
(8.42) tends to one.  Every stationary coupling therefore satisfies

```text
d_bar(nu_(J_k,0),nu_(J_k,h_k))
 >=(1/2)|E X_0-E Y_0| ->1/2.                          (8.43)
```

Thus even the summable perturbation sequence `sum_k h_k<infinity` can have
order-one `d_bar` effect when the
background mixing time degenerates.  This example does not have the
special ternary kernel symmetry of (8.34); it proves only the logically
needed warning that summability of coefficients by itself does not activate
the capacity bound of Section 6.

For an adaptive soft hierarchy the exact remaining requirement is much
stronger.  The old finite prefix is chosen to have negligible correlation
on the new remote shape, whereas the new prefix would need correlation at
least `rho_0`.  Corollary 6.2 then forces every stage jump to have

```text
d_bar(mu_(J-1),mu_J)>=(rho_0-o(1))/6,                 (8.44)
```

even though `lambda_J->0`.  A viable construction must therefore exhibit
infinitely repeated divergent susceptibility while also proving eventual
uniform mixing for every fixed cylinder pair.  Alternatively, a
filter-specific stability theorem excluding (8.44) for positive summable
weights would close this residual Gibbs route.  Neither statement follows
from the scalar energy estimate (8.27).

### 8.9 Matroid random-cluster dichotomy for the residual soft route

The small-field Ising example in Section 8.8 selects a one-point
magnetization by explicitly breaking spin-flip symmetry.  The parity
hierarchy is different: the common kernel keeps every one-site and proper
selected-row marginal exactly fair.  A persistent response to summable
couplings must instead be carried by an infinite certificate geometry.

The following statement makes this exact.  Keep

```text
p_l=1+u^(A_l)+u^(B_l),       0<A_l<B_l,               (8.45)
```

assume every `p_l` lies in the ideal `I=(d_0)`, and assume no nonempty
proper subpolynomial of any `p_l` lies in `I`.  Let

```text
sum_l lambda_l<infinity,       lambda_l>0,
a_l=1-exp(-2lambda_l).                                 (8.46)
```

Let `mu_J` be the unique Gibbs law for the first `J` translated
interactions, and suppose `mu_(J_s)->mu_infinity`.  Put

```text
b_l=E_(mu_infinity)chi_(p_l).                          (8.47)
```

#### Proposition 8.7 (soft bias forces certificate percolation)

If `B_l->infinity` and

```text
inf_l b_l>=rho>0,                                     (8.48)
```

then there is a stationary random-cluster limit `phi` on the translated
checks such that

```text
phi(the open incidence component of 0 is infinite)>=rho.  (8.49)
```

This cluster law is stochastically dominated by independent hyperedge
percolation with opening probabilities `a_l`.  Consequently that
independent model also percolates and necessarily

```text
sum_l B_l lambda_l=infinity.                          (8.50)
```

In particular, if the diameter-weighted couplings are summable, then
`b_l->0`; no soft hierarchy exists in that regime.

#### Proof

First work in a finite cyclic volume `V`.  Write spins additively as
`x in F_2^V`.  For a translated check `e=(l,t)`, let `p_e` be its incidence
vector.  The elementary identity

```text
exp(lambda_l chi_(p_e)(x))
 =exp(lambda_l)[(1-a_l)+a_l 1_(<p_e,x>=0)]            (8.51)
```

introduces a bond `eta_e in {0,1}`.  After the spins are summed out, the
bond law is

```text
phi_(J,V)(eta) proportional to
  2^(-rank W_eta)
  product_e a_e^(eta_e)(1-a_e)^(1-eta_e),             (8.52)
W_eta=span_F2{p_e:eta_e=1}.
```

Conditioned on the bonds, `x` is uniform on `W_eta^perp`.  Fourier
orthogonality therefore gives the exact character formula

```text
E(chi_f|eta)=1_{f in W_eta}.                          (8.53)
```

The one-edge conditional opening probability in (8.52) is `a_l` if
`p_e` is already in the span of the other open rows, and
`a_l/(2-a_l)` otherwise.  Hence every finite-volume bond law, and every
weak limit of them, is stochastically dominated by independent bonds of
parameters `a_l`.

For fixed `J` the interaction range is finite.  The dominating
one-dimensional bounded-range percolation has almost surely only finite
components.  Taking cyclic volumes to infinity in (8.53), with no wrapping
certificate surviving, gives a stationary bond law `phi_J` satisfying

```text
E_(mu_J)chi_f
 =phi_J(f is in the finite span of the open rows).     (8.54)
```

Now set `f=p_j`.  In any certificate whose row sum is `p_j`, split the
chosen open rows into incidence-connected components.  The boundary of
each component lies in `I`.  Distinct components have disjoint vertex
sets, so every nonzero component boundary is supported on a subset of
`supp(p_j)`.  The minimum-distance assumption on `I` says that no proper
nonempty subset is possible.  Thus one component has boundary exactly
`p_j` and contains all three vertices `0,A_j,B_j`.  From (8.54), for every
`J>=j`,

```text
E_(mu_J)chi_(p_j)
 <=phi_J(the component of 0 reaches distance B_j).    (8.55)
```

Extend `phi_J` to the countable edge set by declaring all types above `J`
closed, and take a weak cluster `phi` along `J_s`.  For each fixed radius
`R`, the event that the component of zero exits `[-R,R]` is uniformly
approximable by a cylinder event using only the first `L` edge types.  The
error is at most

```text
3(2R+1) sum_(l>L)a_l,                                 (8.56)
```

because before its first exit a path using a type above `L` must use such
an edge incident to a vertex of `[-R,R]`, and stochastic domination gives
the union bound.  The right side tends to zero by (8.46).  Thus the exit
probabilities, not only finite edge cylinders, pass to `phi`.  Letting
`s->infinity` in (8.55) gives

```text
phi(0 reaches outside [-B_j,B_j])>=b_j>=rho.           (8.57)
```

The exit events decrease to the event that the root component is infinite.
Since `B_j->infinity`, (8.49) follows.

It remains to prove (8.50).  In the independent dominating model, the
number of translates of a type-`l` edge crossing any fixed cut is exactly
`B_l`.  Hence the probability that a cut is crossed by no open edge is

```text
product_l(1-a_l)^(B_l)
 =exp(-2 sum_l B_l lambda_l).                          (8.58)
```

If the sum in (8.50) were finite, (8.58) would be positive.  The
independent edge process is stationary and ergodic, so such closed cuts
would have positive spatial density almost surely.  They separate every
incidence component into a finite interval, contradicting percolation.
This proves (8.50).  QED.

There is also an intrinsic spin-tail consequence, independent of the bond
representation.  Let

```text
F_N^+=sigma(X_n:n>=N),
T_+ =intersection_N F_N^+.                            (8.59)
```

The remote pair `V_j=X_(A_j)X_(B_j)` belongs to `F_(A_j)^+`.  Along a
subsequence it converges weakly in `L^2(mu_infinity)` to some
`V in L^2(T_+)`.  If `mu_infinity` were twofold mixing, then
`E V_j->0`; hence `E V=0`, while (8.48) gives

```text
E(X_0 V)>=rho,          ||E(X_0|T_+)||_2>=rho.         (8.60)
```

Thus the response cannot be an Ising-style one-site phase selection: the
one-site mean remains zero, while a fixed nonzero predictor lives in the
future tail (equivalently, in the Pinsker tail of the coordinate process),
and the auxiliary certificate geometry percolates.  Equations
(8.49)--(8.60) are necessary conditions, not yet a contradiction to
ordinary mixing: a mixing transformation may have a nontrivial mixing
zero-entropy factor.  The unresolved parity-specific step is to show that
this matroid-percolative tail either has a nondecaying binomial character
or decomposes the kernel-symmetric Gibbs state into nonmixing phases.

### 8.10 Finite circuits, wired end charges, and the one-ended audit

Percolation by itself is not yet the needed binomial closure.  The exact
extra information in (8.53) is that `p_j` lies in the **linear span** of
open rows.  This subsection records what that rules out and the precise
end-charge alternative which remains.

Call a ternary hypergraph linear if two distinct hyperedges meet in at most
one vertex.  The Diophantine separation in (8.35) can be strengthened, at
each finite stage, to make all relevant bounded certificate patterns
linear unless they already contain a binomial subcertificate.

#### Lemma 8.8 (a ternary hyperforest cannot carry a soft row)

Let `H` be a finite connected linear `3`-uniform hypergraph whose incidence
graph is a tree, and let `k` be its number of hyperedges.  Then

```text
wt(sum_(e in H)p_e)>=k+2.                             (8.61)
```

Consequently, a connected certificate with boundary of weight three is
either one hyperedge or contains an incidence cycle.  In the random-cluster
law, the direct type-`j` hyperedge is open with probability at most
`a_j->0`.  Thus (8.48), together with unbounded certificate length, forces
macroscopic **circuit closure** with probability at least `rho-o(1)`; a
one-ended acyclic carrier cannot account for the bias.

#### Proof

The incidence tree has `k` hyperedge-nodes, each of degree three.  If `v`
is the number of ordinary vertex-nodes, the tree identity gives

```text
3k=k+v-1,        hence v=2k+1.                        (8.62)
```

If `L` is the number of ordinary vertex-nodes of degree one, then

```text
L=k+2+sum_(deg(z)>=3)(deg(z)-2)>=k+2.                 (8.63)
```

Every such leaf occurs with odd multiplicity in the row sum, so it belongs
to its boundary.  This proves (8.61).  The final assertion uses the
one-edge conditional upper bound `a_j` from (8.52).  QED.

There is a useful deterministic language for the circuits which escape to
infinity.  For one locally finite open configuration `eta`, let

```text
W_fin(eta)=span_F2{p_e:e open},                       (8.64)
```

where only finite sums are allowed, and define its wired local closure by

```text
W_w(eta)={f in F_2^(Z): for every R there is w in W_fin(eta)
                         with w=f on [-R,R]}.         (8.65)
```

If `f in W_w`, write `w_R=f+q_R`, where `q_R` is supported outside
`[-R,R]`.  Every spin satisfying the open equations then obeys

```text
chi_f=chi_(q_R).                                      (8.66)
```

Thus `chi_f` is determined from arbitrarily remote coordinates.  The
quotient

```text
E_eta=W_w(eta)/W_fin(eta)                             (8.67)
```

is the exact space of charges at infinity.  If two monomials have the same
class in `E_eta`, their difference is a finite binomial certificate.  If
they have distinct classes, their difference is a genuine tail phase.  In
particular the desired circuit-versus-phase dichotomy is valid **inside one
fixed open configuration once coherent wired currents have been produced**:

```text
same end charge       => finite binomial in W_fin;
different end charges => nonzero element of E_eta.    (8.68)
```

The probabilistic promotion to (8.68) is the remaining issue.  Weak limits
of the events `p_j in W_fin(eta_J)` can lose their witnessing circuits at
infinity.  Proposition 8.7 retains their incidence component, but does not
by itself put future- and past-rerooted currents in the same limiting
`W_w(eta)`.  Moreover `E_eta` is a random group bundle: shift sends it to
`E_(T eta)`.  A nonzero random end charge is not automatically a fixed
compact factor of the spin process.  One must prove either equality of two
coherent charges, giving the first line of (8.68), or a measurable Haar
phase in a fixed compact group.  In the latter case Pinsker localization
would put that compact phase in a zero-entropy factor; if its induced
automorphism were mixing, the compact-group entropy theorem used in R-105
would give a contradiction.

The pure one-ended-hyperforest objection is therefore both real and
limited.  Stationary one-ended trees with finite expected degree exist; for
example record trees of suitable iid mean-zero increments are mixing
factors of the increment process.  Replacing every graph edge `{v,w}` by a
ternary check `{v,w,z_e}` with a fresh leaf and taking iid fair spins on the
old vertices, with `X_(z_e)=X_vX_w`, gives a stationary marked
one-ended ternary hyperforest in which every check has exact parity and all
its proper marginals are product.  Lemma 8.8 gives no binomial row-space
element, and the infinitely many free old-vertex spins leave no finite
phase variable.  Hence stationarity, local finiteness, one-ended
percolation, and minimum row-space distance three do **not** imply either a
binomial coefficient or a compact phase.

This adversary is not the actual Gibbs candidate: its hyperedges and fresh
leaves are random rather than all translates of fixed Laurent filters, and
uniform bias at prescribed deterministic escaping shapes is absent.  It
pinpoints why Burton--Keane cannot finish the proof.  Even where its
hypotheses give uniqueness of the infinite cluster, uniqueness does not
exclude one end, and one end alone does not control the linear rank of the
cluster.  The missing input must use positive closure probability for every
translate of the deterministic `p_j`, not merely incidence percolation.

Finally, rerooting the same triple gives exact past and future shadows.  If
`P` is the Pinsker algebra of the coordinate process, then after passing to
subsequences

```text
V_j^+=X_(A_j)X_(B_j)              weakly ->V^+ in P,
V_j^-=X_(-B_j)X_(A_j-B_j)         weakly ->V^- in P,  (8.69)
E(X_0V^+)=E(X_0V^-)>=rho.                             (8.70)
```

Both one-sided tails equal `P` by Rokhlin--Sinai.  Hence for
`h=E(X_0|P)`,

```text
<h,V^+>=<h,V^->>=rho,       ||h||_2>=rho.             (8.71)
```

This is a genuine fixed common tail component, but it is not yet a fixed
two-point obstruction: a mixing transformation can have a nontrivial
mixing zero-entropy Pinsker factor.  If the common component of `h,V^+,V^-`
in any finite-dimensional, or more generally almost-periodic
(precompact-orbit), `U`-invariant subspace is nonzero, then that component
is a fixed compact factor and
ordinary mixing immediately rules it out.  Without such precompactness,
deducing a pair coefficient from (8.71) is exactly the unresolved
future--past charge-alignment step, not a consequence of Hilbert-space
projection alone.

### 8.11 Escaping certificates produce monomial currents, and mixing forces an infinite charge bundle

The reach conclusion in Proposition 8.7 can be sharpened without assuming
that a finite certificate survives in the bond limit.  The correct object
to retain is the certificate itself as a marked current.  This also gives a
precise answer to the finite-phase alternative in (8.68): under a mixing
spin limit the resulting random end-charge bundle cannot have any fixed
finite dimension.

Let

```text
Ecal={(l,t):l>=1,t in Z},       r_(l,t)=u^t p_l,       (8.72)
```

and give `Ecal` its countable product topology.  A current is a subset of
`Ecal`, identified with its indicator.  Its boundary is the mod-two sum of
its rows whenever only finitely many selected rows meet each vertex.

#### Proposition 8.9 (wired monomial-current extraction)

Suppose `sum_l a_l<infinity`, and let `phi_s` be random-cluster laws of
finite Gibbs prefixes, extended by closing the unused edge types, such that

```text
phi_s -> phi.                                          (8.73)
```

Suppose there are indices `j_s` tending to infinity, with

```text
min(A_(j_s),B_(j_s)-A_(j_s))->infinity,
phi_s(p_(j_s) in W_fin)>=rho-o(1).                    (8.74)
```

Then, for every finite `F subset Z`,

```text
phi(u^t in W_w for every t in F)>=rho^|F|.            (8.75)
```

In particular, with probability at least `rho`, `W_w/W_fin` contains the
nonzero class of a monomial.

#### Proof

Fix `F`.  For each `t in F` let

```text
D_(s,t)={u^t p_(j_s) in W_fin}.                       (8.76)
```

The finite random-cluster density (8.52) is log-supermodular.  Indeed,
matroid rank is submodular, while the Bernoulli part of its logarithm is
modular.  Hence the FKG inequality applies.  Each `D_(s,t)` is increasing,
and stationarity and (8.74) give

```text
phi_s(intersection_(t in F)D_(s,t))
  >=product_(t in F)phi_s(D_(s,t))>=rho^|F|-o(1).     (8.77)
```

On the intersection in (8.77), choose, by the first element in a fixed
enumeration, a finite open certificate `C_(s,t)` with boundary
`u^t p_(j_s)` for every `t in F`.  Off that intersection put all these
currents equal to the empty current, and retain a flag `Z_s` recording
whether the intersection occurred.  Pass to a weak limit of the joint
laws of

```text
(eta_s,Z_s,(C_(s,t))_(t in F)).                       (8.78)
```

Its bond marginal is `phi`, and `P(Z=1)>=rho^|F|`.

There is one point which ordinary product compactness does not by itself
settle: an edge type could escape to infinity while continuing to meet a
fixed vertex.  Stochastic domination supplies exactly the required
tightness.  There are three translates of every type `l` incident to a
given vertex, and every selected-current edge is open.  Thus, uniformly in
`s` and for every finite vertex set `K`,

```text
P(some C_(s,t) uses at a vertex of K an edge of type l>L)
 <=3|F||K| sum_(l>L)a_l ->0.                          (8.79)
```

After first restricting to the finitely many types at most `L`, boundary
parity at every vertex of `K` is a cylinder condition and passes to the
limit.  Now let `L` tend to infinity in (8.79).  Since the two remote
vertices of `u^t p_(j_s)` leave every fixed `K`, on `{Z=1}` the limiting
current `C_t` has boundary exactly `u^t`.

The limiting currents are locally finite: they are contained in `eta`,
and the expected open degree is at most `3 sum_l a_l`.  Given `R`, collect
all edges of `C_t` incident to `[-R,R]`.  This is a finite set of open
rows, and its boundary agrees with `u^t` throughout `[-R,R]`.  Therefore
`u^t in W_w(eta)`.  This holds simultaneously for all `t in F` on
`{Z=1}`, and proves (8.75).  Finally `W_fin subset I=(d_0)`, whereas no
monomial belongs to `I`, so the displayed monomial class is nonzero.  QED.

The same marking argument permits moving reroots, not only the fixed
translations in (8.75).  For a fixed target site `t`, simultaneously close
the three rows based at

```text
t,                  t-A_(j_s),             t-B_(j_s). (8.75a)
```

Their boundaries are respectively

```text
{t,t+A,t+B},   {t-A,t,t+B-A},   {t-B,t+A-B,t}.        (8.75b)
```

FKG gives the joint event probability at least `rho^3-o(1)`.  Marking the
three certificates and repeating (8.79) yields, in one and the same bond
configuration, three locally finite currents of boundary `u^t`: one
obtained from two endpoints escaping to the right, one from endpoints
escaping in opposite directions, and one from two endpoints escaping to
the left.  Thus the basic future/past **current** alignment left open in
Section 8.10 is genuinely resolved.  What remains unaligned is their class
inside the infinite random space of boundary-zero currents; their pairwise
symmetric differences can be nonfinitary cycles at the unique end.

The hypothesis (8.74) is available in the residual Gibbs hierarchy.  If a
fixed weak cluster has limiting biases `b_j>=rho`, choose the prefix index
of the `s`-th term far enough along the cluster that the fixed `j_s=s`
coefficient is at least `rho-o(1)`.  Formula (8.54) then gives (8.74).
This diagonal choice is legitimate because the filter is fixed before the
prefix index is sent to infinity.

The bond limit also remembers whether the hypothetical spin limit is
mixing.  In the Edwards--Sokal joint law, conditionally on the spin
configuration and independently over edges,

```text
eta_(l,t)=1 iff chi_(r_(l,t))=1 and U_(l,t)<a_l,       (8.80)
```

where the `U_(l,t)` are iid uniform marks.  This finite-edge conditional
formula passes to the weak limit.  Consequently the joint law is a factor
of the product of the spin law with a Bernoulli shift.  If the spin law is
mixing, the joint law and its bond marginal `phi` are mixing and hence
ergodic.

#### Proposition 8.10 (a mixing limit forces infinite-dimensional end charge)

Under the hypotheses of Proposition 8.9, assume in addition that the spin
limit `mu_infinity` is mixing and centered, and that `phi` is the bond
marginal in (8.80).  Then

```text
dim_F2 E_eta=infinity                    phi-a.s.      (8.81)
```

In fact the proof gives the stronger statement that the subspace

```text
M_eta=span{[u^t]:t in S(eta)}                         (8.81a)
```

is infinite-dimensional almost surely.

#### Proof

Put

```text
S(eta)={t in Z:u^t in W_w(eta)}.                      (8.82)
```

For `s!=t`, equality of the two end charges on `{s,t subset S}` means

```text
u^s+u^t in W_fin(eta).                                (8.83)
```

The event in (8.83) is the union over finite certificates and is therefore
open in the bond product topology.  At every finite prefix, (8.54) gives
its probability as the nonnegative Fourier coefficient
`muhat_s(u^s+u^t)`.  Portmanteau and weak convergence therefore give

```text
phi(u^s+u^t in W_fin)
 <=muhat_infinity(u^s+u^t)
 =E_(mu_infinity)X_sX_t.                              (8.84)
```

The last quantity is nonnegative as a limit of the graphical Fourier
coefficients, and it tends to zero as `|s-t|->infinity` by centered
twofold mixing.

Fix `k`.  Choose `t_1,...,t_k` recursively so far apart that every
right-hand side in (8.84) is smaller than

```text
epsilon=rho^k/(2 binom(k,2)).                         (8.85)
```

(For `k=1` there is nothing to choose.)  Proposition 8.9 and a union bound
now show that with probability at least `rho^k/2`, all `t_i` lie in `S`
and their nonzero classes in `E_eta` are pairwise distinct.  A
`d`-dimensional binary vector space has only `2^d-1` nonzero elements, so

```text
phi(dim M_eta>=ceil(log_2(k+1)))>0.                   (8.86)
```

The map `eta -> dim M_eta` is measurable: for every finite `d` the event
that the dimension is at least `d` is a countable union over finite-support
test vectors, using the Borel definitions (8.64)--(8.65).  It is also
shift invariant, since multiplication by `u` gives an isomorphism from
`M_eta` to `M_(T eta)`.  Ergodicity of `phi` therefore makes the dimension
an almost-sure constant.  Since `k` in (8.86) is arbitrary, that constant
is infinite.  Since `M_eta subset E_eta`, (8.81) follows as well.  QED.

Propositions 8.9--8.10 use exactly the deterministic translate-filter
structure absent from the record-tree adversary: all translated moving
rows can be closed simultaneously by FKG, and their escaping endpoints
become prescribed monomial currents in one common bond environment.  They
also rule out a tempting but incorrect completion of (8.68).  Under the
hypothesis that the spin limit is mixing, the alternative to a finite
binomial obstruction is not automatically a fixed finite compact phase;
the forced object is an **infinite-dimensional random** charge bundle.

This is still not a contradiction.  To finish this route one would have to
prove, from the Laurent-translate origin and the equilibrium coupling,
either positive linear rank growth of the monomial charges (which would
give positive entropy inside the spin tail) or a measurable reduction of
the random bundle to a fixed nontrivial compact algebraic factor.  Pairwise
mixing alone controls only the equality events (8.83); it does not rule out
sublinear unbounded charge rank.  Treating (8.81) as finite-dimensional or
silently trivializing the bundle would therefore be circular.

### 8.12 Amenable mass transport: the forced charge bundle lives in an at-most-two-ended cluster

There is one further geometric consequence of the summable edge
intensities.  Although `sum B_l a_l` may diverge, the open hypergraph still
has a Følner boundary in expectation.  This permits the full
Burton--Keane encounter-point count; long edges do not invalidate it.

Let `G_eta` be the ordinary graph on `Z` obtained by replacing every open
ternary hyperedge by a triangle.  It has the same vertex components as the
incidence hypergraph.  Assume, as may be imposed in (8.34), that the
integer offsets `A_l,B_l` generate `Z`; otherwise apply the statement in
each of the finitely many deterministic residue classes.

#### Proposition 8.11 (uniqueness and at most two ends)

Let `phi` be an ergodic stationary random-cluster limit with
`sum_l a_l<infinity`.  Then `G_eta` has almost surely at most one infinite
component.  If it has one, that component has at most two ends.  Under the
hypotheses of Proposition 8.9 it exists almost surely and has vertex
density at least `rho`.

#### Proof

First note that `G_eta` is locally finite.  Its expected degree is at most
`6 sum_l a_l`.  The one-edge conditional probabilities from (8.52) give,
for every edge type,

```text
a_l/(2-a_l)<=phi(eta_e=1 | all other edges)<=a_l.     (8.87)
```

Thus opening or closing any prescribed finite family of potential
hyperedges has positive conditional probability.  This is the exact
finite-energy input used below.

Let `I_n=[1,n]`.  For a type with diameter `B_l`, the number of its
translates which meet both `I_n` and its complement is at most

```text
3 min(B_l,n).                                         (8.88)
```

For `B_l<=n`, count the translates crossing either endpoint; for
`B_l>n`, charge a crossing translate to one of its at most three vertices
in `I_n`.  Stochastic domination and (8.88) give

```text
(1/n) E number of open hyperedges crossing I_n
 <=3 sum_l a_l min(B_l/n,1) ->0,                      (8.89)
```

by dominated convergence and `sum_l a_l<infinity`.

We include the standard encounter-point argument because (8.89), rather
than finite interaction range, is the relevant hypothesis here.  Call a
vertex an encounter point if deleting it from its infinite component
leaves at least three infinite components.  In any finite interval, choose
a forest which connects all encounter points in the interval to the open
hyperedges crossing its boundary and then suppress degree-two vertices.
Every encounter point has degree at least three in this finite forest.
The elementary tree inequality `number of branch vertices <= number of
leaves-2` yields

```text
number of encounter points in I_n
 <=3 number of open hyperedges crossing I_n.          (8.90)
```

The harmless factor three accounts for replacing a hyperedge by its
triangle.  Therefore encounter points cannot have positive density, by
(8.89).

Ergodicity makes the number of infinite components constant.  A finite
number greater than one is impossible: deterministic connectivity supplies
a finite potential path between two of them with positive probability, and
opening that path would lower the almost-sure constant.  If there were
infinitely many infinite components, some finite interval would meet three
of them with positive probability.  By opening a finite tree of potential
edges, and if necessary closing finitely many edges, finite energy would
turn a vertex into an encounter point with positive probability.  Its
translates would then have positive density, contradicting (8.90).  Hence
there is at most one infinite component.

If that unique component had at least three ends, with positive probability
some finite interval would separate three infinite branches.  The same
finite modification inside the interval creates an encounter point, again
contradicting (8.90).  Thus it has at most two ends.

Finally, on `{t in S(eta)}` Proposition 8.9 supplies a locally finite open
current of boundary `u^t`.  The current component containing `t` cannot be
finite, since it would be a finite certificate for a monomial, whereas
`W_fin subset(d_0)`.  Thus `t` belongs to an infinite open component.
Equation (8.75) with `F={t}` gives density at least `rho`; ergodicity gives
existence almost surely.  QED.

Combining Propositions 8.10 and 8.11 sharply localizes the remaining
possibility.  A hypothetical mixing soft Gibbs limit must carry an
infinite-dimensional binary end-charge space inside one positive-density
open component having only one or two graph-theoretic ends.  Hence neither
multiple infinite clusters nor a many-ended tree can hide the charge.
The only remaining geometry is unbounded **linear width through one or two
ends**: finite separators may support more and more independent parity
channels even though their number of vertices is sublinear along Følner
intervals.  Graph-theoretic end count alone does not bound this width, so
using Proposition 8.11 as if it made `E_eta` finite-dimensional would be an
invalid final step.

There is an exact rank bound which shows that this last warning is
substantive, not merely cautious.  For a finite interval `I`, let
`Cross_eta(I)` be the finite set of open hyperedges meeting both `I` and
its complement, and put

```text
E_eta(I)=span{[u^t] in E_eta:t in I intersect S(eta)}. (8.91)
```

#### Proposition 8.12 (boundary-channel rank bound)

For every locally finite open configuration,

```text
dim E_eta(I)<=|Cross_eta(I)|.                          (8.92)
```

Consequently, for the random-cluster law,

```text
E dim E_eta(I_n)
 <=3 sum_l a_l min(B_l,n)=o(n).                       (8.93)
```

#### Proof

For each `t in I intersect S`, choose a locally finite open current `C_t`
of boundary `u^t`.  Record the indicator vector

```text
q_t=C_t intersect Cross_eta(I)
       in F_2^Cross_eta(I).                           (8.94)
```

The boundary-channel vectors surject linearly onto the charge span.  Indeed,
if `sum_t epsilon_t q_t=0`, the symmetric sum of the corresponding
currents uses no edge crossing `I`.  Its portion meeting `I` is therefore
a finite collection of open edges contained wholly in `I`, and its
boundary is exactly `sum_t epsilon_t u^t`.  Hence that sum lies in
`W_fin`, so the corresponding sum of classes in `E_eta` is zero.  Thus the
linear map `q_t ->[u^t]` is well defined from `span{q_t}` onto
`E_eta(I)`.  This proves (8.92).  Estimate (8.93) is
(8.88)--(8.89).  QED.

Thus the first proposed completion after Proposition 8.10 is actually
excluded by the same summability which made the bond limit locally finite:
the forced infinite-dimensional bundle has zero rank density along the
ambient Følner intervals.  It can carry arbitrarily many distinguishable
charges only through a sublinear number of boundary channels.  Any entropy
argument must therefore obtain information not measured by this linear
rank; asserting positive tail entropy from infinite dimension alone is
false in the present model.

The two-ended case can nevertheless be removed.  We spell out the
stationary minimum-cut input, since an appeal to ``two ends'' alone would
not control the width.

#### Lemma 8.12a (cofinal minimum cuts)

Let `C` be the unique infinite component of an ergodic stationary locally
finite random hypergraph on `Z`, and suppose `C` has two ends.  Let `k` be
the minimum number of hyperedges in a finite cut separating those ends.
Almost surely, for every finite `F subset C` there is a finite vertex set
`K` containing `F` such that

```text
|Cross_eta(K)|<=2k.                                  (8.94a)
```

#### Proof

Fix one of the two orientations temporarily.  Replace an end cut by the
full hyperedge boundary `delta A` of its shore containing the negative
end; this cannot increase its size.  Let `Acal` be the family of shores of
minimum cuts.  The hypergraph cut function is submodular:

```text
|delta(A intersect B)|+|delta(A union B)|
 <=|delta A|+|delta B|.                              (8.94b)
```

Both the intersection and union still separate the oriented ends.  Their
boundaries have size at least `k`, so equality holds in (8.94b), and
`Acal` is closed under finite intersections and unions.  We may saturate a
shore by adjoining all finite components on its negative side; this does
not affect the end cut and removes irrelevant finite holes.

It follows that the minimum shores are cofinal toward both ends unless
there is a terminal minimum cut.  Here are the details.  For an increasing
sequence of finite unions of shores, membership of each vertex, and hence
of each incident hyperedge, eventually stabilizes.  If the union does not
run out the positive end, its boundary is the pointwise limit of boundaries
of size `k`; Fatou gives size at most `k`, and minimality gives size exactly
`k`.  It is therefore a last minimum cut.  The decreasing-intersection
argument gives a first minimum cut at the other end.  Reversing the
orientation shows that every failure of cofinality produces one of at most
two terminal cuts.  The union of all vertices incident to those cuts is a
nonempty finite random vertex set, defined covariantly from the unoriented
graph.

No such set exists in an ergodic stationary graph on `Z`.  If `D(eta)` is
finite and shift covariant, then the stationary process
`1_{n in D(eta)}` has intensity either zero, in which case countability
makes `D` empty almost surely, or positive, in which case the ergodic
theorem gives positive density and makes `D` infinite.  Thus the minimum
cuts are cofinal in both directions.

Choose nested minimum shores `A subset B` with `F subset B\A`, the first
cut before `F` and the second after it.  The saturated middle `K=B\A` is
finite: if it were infinite, local finiteness and Konig's lemma would give
an additional ray separated from both prescribed ends, hence a third end.
Every hyperedge crossing `K` belongs to `delta A union delta B`, proving
(8.94a).  QED.

#### Proposition 8.13 (mixing excludes two ends)

Under the hypotheses of Propositions 8.9--8.11, if the spin limit is
mixing, the unique infinite open component has exactly one end.

#### Proof

It has at most two ends by Proposition 8.11.  Suppose it has two, and let
`k` be the minimum end-cut size.  Every vertex of `S(eta)` lies in this
component.  Given a finite `F subset S(eta)`, choose two minimum end cuts
beyond `F` in the two end directions, and let `K` be the finite middle
region between them.  The proof of Proposition 8.12 works for an arbitrary
finite vertex set, not just an interval.  Hence

```text
dim span{[u^t]:t in F}<=|Cross_eta(K)|<=2k.            (8.95)
```

Since `F` was arbitrary, `dim M_eta<=2k`.  This contradicts (8.81a).
Therefore the component is one-ended.  QED.

The surviving geometry is consequently very narrow: one stationary
one-ended component of positive density, with finite expected degree but
unbounded separator-channel width, carries an infinite yet zero-density
space of monomial end charges.  Any further mass-transport argument must
use the linear relations among those channels; ordinary uniqueness and end
count have now been exhausted.

### 8.14 A one-ended linear-width adversary: the triangular Laurent complex

The residual one-ended geometry is realizable in a completely explicit
linear model.  This prevents a further conclusion based only on one end,
local finiteness, and monomial currents.

Let the vertices be `Z^2`, write its Laurent ring as

```text
R_2=F_2[x,x^(-1),y,y^(-1)],
```

and open every translated ternary row of

```text
p=1+x+y.                                               (8.96)
```

The resulting triangular graph is locally finite and one-ended.  Its
finite row space is the principal ideal `(p)`.  On the other hand, put

```text
Q_N=sum_(n=0)^N (x+y)^n.
```

Then, in characteristic two,

```text
(1+x+y)Q_N=1+(x+y)^(N+1).                             (8.97)
```

The second term leaves every fixed box as `N->infinity`.  Hence the
monomial `1`, and by translation every monomial, belongs to the wired
local closure.  Finite sums show that `W_w=R_2`, and therefore

```text
W_w/W_fin=R_2/(1+x+y),                                (8.98)
```

an infinite-dimensional binary vector space.  For example, eliminating
`y=1+x` identifies it with a Laurent localization containing infinitely
many linearly independent powers of `x`.  The span of charges in an
`N`-box has order only its boundary width, consistently with Proposition
8.12, while the box has quadratic volume.

This is the algebra behind the classical three-dot `Z^2` example: its
proper marginals can be product while the triangular top relation remains
exact.  If a stationary `Z`-indexed graph stress test is desired, pull the
finite triangular graphing back through an orbit equivalence between a
free Bernoulli `Z`-action and a free ergodic `Z^2`-action.  The pulled-back
random ternary hypergraph on `Z` is stationary and can be based on a mixing
Bernoulli environment; it remains locally finite and one-ended and retains
the current calculation fiberwise.

The pullback is not an actual Gibbs candidate here: its row shapes are
random cocycles, not the deterministic orbits
`{t,t+A_l,t+B_l}` with a constant weight on each orbit.  It proves exactly
that the next step must use that remaining deterministic Laurent input.
Neither one-endedness, FKG-free stationary geometry, nor zero boundary-rank
density can rule out the bundle in (8.81a).

### 8.15 The three rerooted spin tails have a uniformly positive Gram matrix

The aligned marked currents have a spin-only counterpart stronger than
(8.69)--(8.71).  For `r=0,1,2`, put

```text
c_(j,0)=0,             c_(j,1)=A_j,       c_(j,2)=B_j,
Y_(j,r)=X_0 chi_(u^(-c_(j,r))p_j).                    (8.99)
```

Explicitly these are

```text
Y_(j,0)=X_(A_j)X_(B_j),
Y_(j,1)=X_(-A_j)X_(B_j-A_j),
Y_(j,2)=X_(-B_j)X_(A_j-B_j).                         (8.100)
```

Every shifted check in (8.99) has mean `b_j`.  The graphical representation
also gives the GKS character inequality

```text
muhat(f+g)>=muhat(f)muhat(g).                         (8.101)
```

For a finite prefix, the event `{f in W}` and `{g in W}` are increasing;
FKG and `f,g in W => f+g in W` prove (8.101), and weak convergence proves it
for the limiting spin law.  Since the two factors `X_0` cancel, (8.101)
implies, for all indices and roles,

```text
<Y_(j,r),Y_(k,s)>
 =muhat(u^(-c_(j,r))p_j+u^(-c_(k,s))p_k)
 >=b_j b_k>=rho^2.                                   (8.102)
```

Pass to one subsequence on which all three sequences converge weakly:

```text
Y_(j,r) weakly ->Y^r.                                (8.103)
```

The first limit lies in the future tail, the third in the past tail, and
the middle one in the bilateral remote tail; all three belong to the
Pinsker algebra `P`.  Their means are zero by twofold mixing, because the
two sites in every expression (8.100) separate.  Taking first `k` and then
`j` to infinity in (8.102) gives the fixed Gram bounds

```text
<Y^r,Y^s>>=rho^2             for every r,s,
||Y^r||_2>=rho,              <X_0,Y^r>>=rho.          (8.104)
```

This closes another possible weak-limit loss: the future, split, and past
spin shadows cannot become mutually orthogonal, and their norms cannot
escape.  It still does not supply an almost-periodic vector.  A mixing
zero-entropy system may contain several centered vectors with an arbitrary
strictly positive finite Gram matrix.  Moreover (8.102) holds only for
the same physical anchor; translating one family moves that anchor and
destroys the cancellation of the two `X_0` factors.  Hence the closed convex
hull is not known to be `U`-invariant, and its minimum-norm vector cannot be
declared invariant.

### 8.16 The soft limit is Gibbs, but necessarily nonextremal

The summability forced by Proposition 8.6 has one consequence stronger
than weak compactness.  The limiting measure is a DLR state for the full
long-range potential.  Thus the predictor in (8.60) is an actual Gibbs
phase-boundary variable, rather than an artifact of the chosen prefix
subsequence.

Let

```text
Phi=sum_(l>=1)lambda_l chi_(p_l),       sum_l lambda_l<infinity. (8.105)
```

All translated interactions are understood.  Let `gamma_Lambda` be its
finite-volume specification, and write `Phi^(J)` and
`gamma_Lambda^(J)` for the first `J` types.

#### Proposition 8.14 (uniform DLR passage and phase-boundary forcing)

Suppose `mu_J` is the unique Gibbs law for `Phi^(J)` and, along a sequence
`J_s->infinity`,

```text
mu_(J_s) -> mu_infinity.                              (8.106)
```

Then `mu_infinity` is a DLR state for `Phi`.  More precisely, for every
finite `Lambda`,

```text
sup_x ||gamma_Lambda^(J)(. | x)-gamma_Lambda(. | x)||_TV ->0. (8.107)
```

If additionally the coordinate is centered, the gaps in `p_j` tend to
infinity, and

```text
inf_j E_(mu_infinity)chi_(p_j)>=rho>0,                (8.108)
```

then `mu_infinity` is not an extremal DLR state.  In fact, if

```text
T_DLR=intersection_(Lambda finite) sigma(X_(Lambda^c)) (8.109)
```

is the Gibbs tail, then

```text
||E(X_0 | T_DLR)||_2>=rho.                            (8.110)
```

#### Proof

For fixed finite `Lambda`, a type-`l` translated row which meets `Lambda`
can be charged to one of its at most three vertices in `Lambda`; each
vertex belongs to exactly three translates of that type.  Hence the tail
of the conditional Hamiltonian has the boundary-uniform oscillation bound

```text
osc_Lambda(H^Phi-H^(Phi^(J)))
 <=6|Lambda| sum_(l>J)lambda_l ->0.                  (8.111)
```

The inessential factor six allows both competing inside configurations.
Normalized finite-volume Boltzmann weights whose log ratios differ by at
most (8.111) converge uniformly.  This proves (8.107).  It also shows that
`gamma_Lambda f` is a uniform limit of cylinder functions for every local
bounded `f`.  The prefix DLR equations give

```text
int f dmu_(J_s)=int gamma_Lambda^(J_s)f dmu_(J_s).    (8.112)
```

Use (8.107) on the right and then weak convergence against the uniformly
approximating cylinder functions.  The limit of (8.112) is the DLR
equation for `mu_infinity`.

Put `V_j=X_(A_j)X_(B_j)`.  Every `V_j` belongs to
`sigma(X_n:n>=A_j)`, so a weakly convergent subsequence has a limit

```text
V in intersection_N sigma(X_n:n>=N) subset T_DLR.    (8.113)
```

The standard reverse-martingale argument for the first inclusion tests the
weak limit against each fixed orthogonal complement of the remote
sigma-field.  Equation (8.108) gives

```text
<X_0,V>>=rho.                                        (8.114)
```

Therefore, with `H=E(X_0|T_DLR)`,

```text
rho<=<H,V><=||H||_2 ||V||_2<=||H||_2,                (8.115)
```

which proves (8.110).  An extremal Gibbs state has trivial Gibbs tail by
the standard DLR extremality criterion.  Triviality would make `H` the
constant `E X_0=0`, contradicting (8.110).  QED.

If `mu_infinity` were mixing, its factor on the DLR phase boundary would
therefore have to be a nontrivial mixing factor.  Mixing rules out a finite
or compact periodic permutation of the extremal Gibbs components, but not
an a priori infinite phase boundary.  The kernel symmetry gives a little
more bookkeeping.  The four-element group `ker Phi_(d_0)` preserves the
specification, and the conditional mean in (8.110) transforms under its
nontrivial coordinate character; the shift cyclically permutes the three
nontrivial characters.  This gives only three isotypic labels, not a
three-dimensional invariant space--each isotypic subspace may be
infinite-dimensional.  Declaring the phase action finite from the kernel
size would therefore be invalid.  A Gibbs-theoretic completion must use
the deterministic interval/Laurent form to make this particular phase
boundary compact or finite-dimensional.

### 8.17 Exact three-track integration, and why it does not lower the width

The congruence classes in (8.34) do give a rigid interval formula, but its
most obvious cumulative-parity lift is exactly the original cellular
covering in disguise.  This rules out treating the three tracks as a new
bounded-width pair model.

Write

```text
A=3a+1,                 B=3b+2,              v=u^3,
p=1+u^A+u^B=d_0 q.                                  (8.116)
```

Direct division gives

```text
q= sum_(k=0)^b v^k
  +u sum_(k=0)^(a-1)v^k
  +u^2 sum_(k=a)^(b-1)v^k.                          (8.117)
```

Thus `q` is the union of one interval on each of three residue tracks.
In additive binary notation, split a configuration `y` as `y_(r,k)`, and
choose cumulative variables

```text
y_(r,k)=z_(r,k)+z_(r,k+1),             r=0,1,2.      (8.118)
```

Define one interleaved configuration `w` by

```text
w_(3k)   =z_(0,k)+z_(1,k),
w_(3k+1) =z_(1,k)+z_(2,k),
w_(3k+2) =z_(2,k)+z_(0,k+1).                         (8.119)
```

#### Lemma 8.15 (the interval lift is the original ternary lift)

For every `y,z,w` satisfying (8.118)--(8.119),

```text
y=d_0 w,
<q,y>=w_0+w_A+w_B=<p,w>.                             (8.120)
```

Every `y` has exactly four possible `w`'s, differing by
`ker Phi_(d_0)`.  Consequently the Gibbs model with the `q_j` interval
interactions on `y` lifts through the same four-to-one cellular map to the
original `p_j` ternary model; no new finite-state boundary coordinate has
been produced.

#### Proof

Summing the three lines of (8.119) in consecutive triples gives

```text
w_n+w_(n+1)+w_(n+2)=y_n,                             (8.121)
```

in each of the three residue cases, which is the first identity in
(8.120).  By (8.117), telescoping (8.118) gives

```text
<q,y>
 =z_(0,0)+z_(0,b+1)+z_(1,0)+z_(1,a)
  +z_(2,a)+z_(2,b)
 =w_0+w_(3a+1)+w_(3b+2).                            (8.122)
```

This is the second identity.  The cellular map `Phi_(d_0)` is onto on the
binary full shift and has the four-element kernel of three-periodic
solutions, proving the last assertion.  QED.

There is also an exact endpoint record for the three rerooted marked
currents.  As `a,b-a->infinity`, coefficientwise on `F_2^Z`,

```text
q ->G^0=sum_(k>=0)(u^(3k)+u^(3k+1)),
u^(-A)q ->G^1=sum_(k in Z)u^(3k+2)
                  +sum_(k<0)u^(3k)+sum_(k>=0)u^(3k+1),
u^(-B)q ->G^2=sum_(k<0)(u^(3k)+u^(3k+1)).            (8.123)
```

All three solve `d_0G^r=1`; their pairwise differences are precisely the
three nonzero three-periodic elements of `ker Phi_(d_0)`.  Thus the
future/split/past current compactification retains a deterministic
four-valued flux label.  It does not identify the currents modulo finite
open rows: two currents with the same label may differ by a nonfinitary
boundary-zero circuit, while two monomial sources in the same residue
class can differ by a finite `q`-potential which need not lie in the span
of the *open* `q`-rows.  These are precisely the two losses not recorded by
the four flux labels.  Hence (8.117) isolates a null-flux/open-span
classification problem, but does not solve it; a claim that three tracks
alone bound its rank would repeat the invalid one-ended-width step excluded
by (8.98).

There is nevertheless no subsequence ambiguity in the soft Gibbs limit.
The GKS inequality makes the entire prefix sequence monotone in Fourier
order.

#### Proposition 8.16 (Fourier-monotone free limit)

For every finite Laurent polynomial `f`,

```text
0<=muhat_J(f)<=muhat_(J+1)(f)<=1.                    (8.124)
```

Consequently `mu_J` converges weakly, without extraction, to a single
measure `mu^free`, and

```text
muhat^free(f)=sup_J muhat_J(f).                      (8.125)
```

When `sum_l lambda_l<infinity`, this is the DLR state of Proposition 8.14.

#### Proof

In a finite cyclic volume, interpolate the coupling of every translate of
the new type from zero to `lambda_(J+1)`.  Differentiation gives a sum of
covariances

```text
d/ds E_s chi_f
 =sum_t Cov_s(chi_f,chi_(u^t p_(J+1)))>=0,           (8.126)
```

where the last inequality is GKS, equivalently the FKG argument in
(8.101).  The graphical Fourier formula also gives nonnegativity.  Pass
first to the unique one-dimensional thermodynamic limits for the two
finite-range endpoints of the interpolation; this proves (8.124).

Every coefficient therefore has a limit.  Characters span a uniformly
dense algebra of continuous functions on the binary full shift.  Any two
weak cluster points of `mu_J` agree on all characters and hence on every
continuous function, so they coincide.  Compactness now gives convergence
of the full sequence and (8.125).  Proposition 8.14 identifies the limit
as a DLR state when the couplings are summable.  QED.

This monotonicity makes the nontrivial phase boundary canonical for the
chosen positive interaction, but does not make its shift action compact.
The one-stage Walsh stresses in R-176 satisfy the same nonnegative/GKS
coefficient inequalities with an infinite-dimensional response channel.
Any use of (8.124) must therefore couple different spatial boundaries or
different prefix scales; coefficientwise positivity alone cannot supply
the missing classification.

### 8.18 A mixing infinite phase boundary with the exact four-element symmetry

The finite kernel and a mixing zero-entropy phase action do not, by
themselves, force a compact or finite phase.  The following fully
quantified stress has the same semidirect four-element symmetry and a
nonzero local phase predictor.  It is even mixing of all orders.  What it
fails is one precise hypothesis of the soft Gibbs model: uniform
finite-energy DLR conditionals on the full local alphabet.

Let `(Y_0,nu_0,S)` be a nonatomic mixing zero-entropy automorphism which is
mixing of all orders.  Such standard examples may be taken among mixing
rank-one transformations.  Put

```text
K=F_2^2,
alpha in GL(2,F_2),       alpha^3=1, alpha!=1,        (8.127)
Y=Y_0^K,                  nu=nu_0^K.
```

Define

```text
(R y)_k=S(y_(alpha^(-1)k)),
(L_g y)_k=y_(k+g).                                    (8.128)
```

Then

```text
R L_g=L_(alpha g)R,              R^3=(S^3)^K.        (8.129)
```

In particular `R` is zero entropy and mixing of all orders.  Choose a
nonconstant binary generating partition of `S`, write its sign name as
`b:Y_0->{+-1}`, and set

```text
Z(y)=(b(y_k))_(k in K) in {+-1}^K.                   (8.130)
```

The finite partition `Z` generates `R`.  Since its entropy rate is zero,

```text
sigma(Z(R^n y):n>=N)=B(Y)       modulo nu, every N.   (8.131)
```

Indeed `H(Z | join_(n>=1)R^(-n)Z)=h(R,Z)=0`, so the
present name is measurable from its strict future; shifting and iterating
recovers every coordinate of the two-sided generating name.

Fix a nonzero character `chi in K^`, write its values as signs
`epsilon_chi(k)=(-1)^(chi(k))`, and define

```text
H_chi(y)=(1/4)sum_(k in K)epsilon_chi(k)b(y_k).       (8.132)
```

If `m=int b dnu_0`, independence of the four coordinates gives

```text
E H_chi=0,              ||H_chi||_2^2=(1-m^2)/4>0,   (8.133)
H_chi(L_g y)=epsilon_chi(g)H_chi(y).                 (8.134)
```

Take `0<theta<1`.  Conditional on `y`, independently over `n in Z`, sample
a sign `X_n` with

```text
E(X_n | y)=theta H_chi(R^n y),                       (8.135)
```

and let the observed finite-alphabet process be

```text
W_n=(Z(R^n y),X_n).                                  (8.136)
```

#### Proposition 8.17 (semidirect mixing phase stress)

The process `W` is mixing of all orders.  Its future tail contains the
whole nonatomic zero-entropy system `(Y,R)`, and

```text
E(X_0 | intersection_N sigma(W_n:n>=N))
   =theta H_chi(y),
||E(X_0|tail)||_2=theta sqrt(1-m^2)/2>0.              (8.137)
```

It is invariant under a four-element symmetry whose action on time `n`
uses `alpha^n g`; the three nontrivial character labels are therefore
cycled with period three, exactly as shift conjugation acts on
`ker Phi_(1+u+u^2)`.  Nevertheless the law of `W` is not a DLR state for
any bounded absolutely summable interaction on its full local alphabet.

#### Proof

First, `R^3=(S^3)^K` is mixing of all orders.  Given any pairwise-separated
tuple for `R`, pass to one of the finitely many subsequences on which all
time residues modulo three are fixed; division by three preserves pairwise
separation, and the fixed residues may be absorbed into the test sets.
Every such subsequence has the product limit, so `R` itself is mixing of
all orders.  The product of `(Y,R)` with the iid uniforms used in (8.135)
is therefore mixing of all orders, and `W` is its factor.

Equation (8.131) and the first coordinate of `W_n` put `y` in every future
sigma-field.  On the other hand the future tail is contained in the
sigma-field generated by `y` and the auxiliary uniforms with indices
different from zero.  The uniform at zero is independent of this
sigma-field, so conditional independence in (8.135) proves (8.137).

For `g in K`, act on the hidden point by `L_g`.  At time `n`, (8.129)
permutes the four entries of `Z(R^n y)` by `alpha^n g`, while (8.134)
multiplies the conditional mean in (8.135) by
`epsilon_chi(alpha^n g)`.  Permute the observed `Z` entries accordingly
and multiply `X_n` by the same sign.  This preserves the joint law and
gives the asserted four-element action; shifting conjugates it by `alpha`.

Finally, (8.131) makes the nonconstant symbol `Z(y)` measurable from
`{W_n:n!=0}`.  Hence the conditional law of `W_0` given all other sites
assigns probability zero to every local symbol having the wrong `Z`
coordinate.  In contrast, if `Psi` is a bounded absolutely summable
interaction on the full finite alphabet, then with

```text
C=sum_(A containing 0)||Psi_A||_infinity<infinity,   (8.138)
```

every one-site DLR conditional is bounded below by a positive constant
depending only on `C` and the alphabet size: if the alphabet has size `M`,
comparison of the finitely many Boltzmann weights, whose log ratios are at
most `2C`, gives the lower bound `exp(-2C)/M`.  Thus `W` violates the
uniform finite-energy condition and cannot be such a DLR state.  QED.

This stress makes the remaining Gibbs input exact.  Neither a nonatomic
mixing phase boundary, a nonzero local predictor, nor the period-three
action on the three kernel characters is contradictory--they coexist even
with all-order mixing.  A successful phase-classification theorem for
Proposition 8.14 must use the strictly positive quasilocal DLR kernels (and
the positive Laurent/random-cluster compatibility), not merely the finite
kernel representation.  Conversely this stress cannot model the desired
off-diagonal defect: being mixing of all orders, every fixed observable has
the required limit along every pairwise-separated tuple.

---

## 9. Why the Baire/nested-open repair is not supplied by R-134

For one fixed integer shape `q=(q_0,...,q_(r-1))`, a strict correlation
condition

```text
|E_mu product_i f_i(X_(q_i))-rho|<epsilon              (8.1)
```

is an open finite-cylinder condition.  To retain infinitely many fixed
shapes in a compact limit one would need a nested finite-intersection
construction: after the `j`-th shape is fixed, every later measure must
remain in its open constraint set.

R-134 proves a different statement.  Given a finite affine diagram, it
chooses a new homomorphism

```text
ell_j(v)=sum_i A_i(j)v_i                                (8.2)
```

and a new register.  Enlarging the diagram changes `A_i(j)`, so the
previous one-dimensional times `ell_j(v)` are not kept fixed.  The theorem
therefore does not establish the finite-intersection property for a
preassigned growing family of one-dimensional shapes.

Even if a new construction supplied that nesting, mixing would require an
additional tail ledger.  Enumerate the cylinder pairs and accuracies.  A
valid diagonal would have to ensure, for each named triple `(C,D,k)`, fixed
numbers `N,J` such that every **later** model obeys

```text
c_(C,D,n)(mu_j)<1/k       for all j>=J and all |n|>=N.  (8.3)
```

This is the eventual uniformity of Proposition 1.1.  Checking only finitely
many lags at stage `j` does not prove (5.3), while checking that `mu_j` is a
mixing Markov measure gives a threshold `N_j` which Proposition 3.1 forces
to diverge for the all-events alpha modulus.

The two requirements have different logical forms:

```text
finite realizability:  for every finite diagram F
                       there exists a mixing model mu_F;

nested bad shapes:     there exist fixed q^1,q^2,... and mu_j
                       such that every mu_j, j>=l, retains q^l;

mixing limit:          for every fixed C,D,epsilon there exist N,J
                       controlling every n>=N and every j>=J.  (8.4)
```

Only the first line is proved by R-134.  Section 7 supplies the second line
for an adaptive Frobenius-trinomial family by a different finite-range
Gibbs construction, and compactness then extracts a common stationary law,
but Proposition 8.6 now proves that every such centered equal-coupling
cluster is nonmixing.  Compactness can preserve the fixed open constraints
after nesting has been built; it cannot create their required uniform
mixing tails.

Likewise, the sets in (1.4) are not finite-window open requirements to
which Baire may be applied without further work.  Any Baire route must prove
density inside the closed/nested constraint space of sets which impose an
entire correlation tail, not merely density of mixing Markov measures in
unconstrained finite-cylinder neighborhoods.

---

## 10. Frontier and strength classification

The compactness branch leaves one sharply delimited possibility.  Uniform
past--future mixing is impossible by Corollary 2.2, but ordinary mixing
would require only the fixed-test uniformity (1.6).  A construction would
therefore have to hide each top defect in events whose complexity and
location escape, while simultaneously preserving one fixed copy of every
earlier bad shape and keeping every fixed cylinder pair uniformly mixed in
all later models.

Proving that this weaker schedule is impossible from twofold mixing alone
would amount to a new origin-sensitive uniformity theorem and is not proved
here.  Constructing the schedule and its compact limit would give one
strongly mixing process with a persistent separated `r`-correlation, hence
a genuine negative resolution at that order.  Neither conclusion follows
from finite-state local realizability.

The concrete result of this branch is the rate obstruction:

> Any finite-state Markov realization of a proper-product `r`-simplex with
> top coefficient bounded away from zero has past--future and state mixing
> time beyond every cut gap of that simplex.  In the canonical R-134 family
> those gaps and the register length diverge, the weak limit is Bernoulli,
> and the defect escapes to moving cylinders.

For faithful embeddings, Theorem 5.3 adds the complementary fixed-test
statement: every fixed-radius two-block covariance vanishes uniformly over
the entire separated tail.  Lemma 6.1 then rules out every summable-name
repair.  Proposition 7.2 eliminates the explicit high-bias Frobenius
hierarchy by a fixed two-point coefficient, and Proposition 8.6 eliminates
every centered positive-weight hierarchy with divergent total coupling by
a norm-one subsequence, whether or not bounded endpoint certificates exist.
Thus a residual weighted-Gibbs route would have to use summable positive
couplings, retain biases bounded away from both zero and one through
cross-scale susceptibility, and still prove the fixed-test uniformity
(1.6).  Section 8.8 shows why coupling summability alone does not yield the
needed `d_bar` stability; the required stability would have to exploit the
special filter/kernel structure.

## 11. Quantifier audit

* The order of the shape is fixed, while every pairwise gap may grow with
  the model.
* The top coefficient `rho` is fixed in `(-1,0) union (0,1)`; no vanishing
  noise limit is used in the mixing-time obstruction.
* All weak-continuity claims concern fixed cylinders and fixed shifts.
* Proposition 1.1 uses ordinary limits and an explicit tail uniformity; no
  Cesaro or subsequential mixing assertion is substituted.
* Alpha mixing is used only as a sufficient uniform-tail condition and a
  quantitative diagnostic.  It is not silently identified with ordinary
  transformation mixing.
* The canonical weak limit is proved from exact uniform register windows,
  not inferred from finite-window experiments.
* Section 7 constructs one stationary compact limit jointly retaining a
  fixed infinite sequence of bad shapes.  Proposition 8.6 proves that its
  centered equal-coupling form is nonmixing at every coupling strength, not
  only above the elementary two-check threshold.  No
  primitivity-to-limit inference is made.
* The norm-one contradiction uses an actual subsequence of the original
  pairwise-separated shapes and ordinary twofold mixing for its pair
  marginals.  It does not replace ordinary convergence by Cesaro or
  density-one convergence and does not assume threefold mixing.
