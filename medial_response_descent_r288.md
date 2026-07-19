# R-288 — Medial response descent, the noise-channel/line-channel separation, and the missing cube axiom

## 0. Outcome

Fix a least possibly failed order

```text
r=s+1>=3.
```

Let `lambda` be a nonproduct separated off-diagonal cluster joining with
all proper marginals equal to the corresponding products.  Let
`(eta_d,S_d)` be the genuine ordered same-sequence hierarchy, and let

```text
C_(d,i):L2_0(eta_d)->L2_0(eta_d)^(tensor s)
```

be the target-to-complement cochannel in orientation `i`.  This note asks
whether the exact recovery theorem of R-272, the all-orientation endpoint
of R-273, the Bayesian/DLR identities of R-240, and the commuting Hamming
diagrams force a fixed product-law medial quasigroup operation on a
nontrivial response factor.

The answer supplied by the identities currently proved is the following.

1. There is a complete endpoint theorem.  If a nontrivial invariant
   response factor `Z` is deterministically recoverable from one remote
   coalition in every target orientation, then the depth-two Hamming
   square makes the resulting operation full Latin and medial on iid
   inputs.  R-128 rectifies it to an affine operation on a compact
   metrizable abelian group.  Equivariance makes the factor transformation
   affine.  Since R-272 puts `Z` in the Pinsker factor, Rokhlin's compact
   group entropy theorem gives a contradiction.  Thus a finite one-line
   multiplicative-domain descent would close the least-order argument.
2. The same endpoint has an exact dual-module form.  Every nontrivial
   character would give, at all sufficiently late graph stages, a finite
   Laurent relation

   ```text
   sum_(i=0)^s (beta^*)^(p_i(m)) gamma_i=0.
   ```

   The relation follows from Haar orthogonality, not from an exchange of
   limits.  The compact-group entropy contradiction already excludes the
   factor, so no unproved algebraic classification is needed after this
   point.
3. R-272 produces a multiplicative domain for an entirely different
   channel: the memoryless-noise observation of one whole source process.
   It does not put the response in the multiplicative domain of the
   one-line target-to-coalition channel.  A strict Lancaster model on an
   arbitrary zero-entropy process satisfies exact all-noise recovery of
   the response while its one-line channel has scalar multiplicative
   domain in every orientation.  It fails diagonal invariance of the
   joining, and therefore identifies precisely the cyclic-origin datum
   which any transfer theorem would have to use.
4. Infinite conditional replicas do give a deterministic decoder, but its
   domain has the actual role-colour law `zeta`, which is singular to the
   independent role-product law `pi`.  A product-a.e. extension is
   arbitrary.  Row-first and column-first tail decoders agree only on the
   compatible Hamming carrier, not on an iid matrix.  The first invalid
   step in the proposed medial descent is the replacement `zeta -> pi`,
   equivalently the exchange of the replica limit with the nested graph
   limits.
5. The countable-axis model of R-137 is an exact all-orientation stress. It
   has every finite face, all proper slabs, literal shared Hamming cells,
   iid open cores, simultaneous private tail recovery at every cell, and
   all pointwise plane circuits.  Its visible line has strictly positive
   density, no nontrivial deterministic quotient, and an explicitly
   nonmedial Markov kernel.  It fails exactly the same-sequence graph
   recursion.  Consequently the all-depth static Hamming, support, and
   tail package by itself cannot supply the operation; the full DLR-star
   package is audited separately below.
6. The hierarchy is not presently an ergodic cubic coupling.  Arbitrary
   axis/face symmetry would exchange ordered weak limits, and the required
   conditional independence of adjacent complete faces is not supplied by
   R-240 or R-273.  R-273 gives a reducing square for one response corner,
   not the full face-algebra commuting-square axiom.  Therefore a
   cubic-coupling or nilspace structure theorem cannot be invoked.

The surviving gap is exact and finite: prove that some nonconstant part of
the R-272 response factor is a deterministic common factor of one target
slab and its one complementary coalition, compatibly in every orientation.
The all-noise multiplicative domain, the face-parity directing tail, and
the zero/unitary graph-overlap decomposition do not prove this statement.

No claim is made that one presently known soft stress model satisfies, at
one fixed nonzero parameter and through every depth, both the complete
conditional-iid star axioms and all Hamming-loop/proper-slab axioms.  R-240
supplies the former on an incidence hypertree, R-137 supplies the latter in
one countable-axis field, and R-260 combines them at every prescribed
finite depth.  Their failure to combine at all depths is itself the
compatibility point at which the genuine graph recursion may still act.

---

## 1. Dynamic setup and three different channels

Normalize the bad row by

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.
```

After passage to a subsequence on a countable determining algebra, write

```text
lambda=lim_m Law_mu((T^(p_i(m))x)_(i=0)^s).
```

Minimality of `r` gives

```text
(pi_I)_*lambda=mu^I                 (I proper [r]).       (1.1)
```

For a target role `i`, disintegrate

```text
lambda(dx_i,dx_hat(i))
 =mu(dx_i) kappa_i(x_i,dx_hat(i)).                       (1.2)
```

The line cochannel and its adjoint are

```text
C_i f=E_lambda(f(X_i)|X_hat(i)),
A_i=C_i^*.
```

The pure-top property from (1.1) identifies the range of `C_i` with the
Hoeffding top sector of `L2(mu^s)`.  A typical response is

```text
q=A_0(G_1 tensor ... tensor G_s),
```

with every `G_j` centered.  The response algebra is

```text
R_i=sigma(A_i(h_1 tensor ... tensor h_s):h_j bounded centered).
                                                               (1.3)
```

There are three channels which must not be identified.

* `C_i` is the one-line target-to-coalition channel in (1.2).
* `C_(d,i)` is the analogous complete-slab channel at hierarchy level
  `d`; R-151 gives its reducing face identities.
* `Q_a` is the output-to-source Markov operator for an externally adjoined
  full-rank memoryless observation channel, such as a BSC with attenuation
  `a!=0`.

R-272 and R-279 prove, for every response `q` under consideration,

```text
q(X)=D_a q(Y^[a]) almost surely,
D_a L-infinity(sigma(T^n q:n in Z)) subset MD(Q_a),  (1.4)
```

and the orbit factor generated by `q` has entropy zero.  Formula (1.4)
contains no factorization through `C_i` and no comparison of the positive
operators `Q_aQ_a^*` and `C_i^*C_i`.

At depth `d`, R-151 gives, for every literal face embedding `J_(d,a)`,

```text
C_(d,i)J_(d,a)=J_(d,a)^(tensor s)C_(d-1,i),
C_(d,i)^*J_(d,a)^(tensor s)=J_(d,a)C_(d-1,i)^*.      (1.5)
```

R-273 adds, for a graph-overlap operator `R_ab^[d]`,

```text
C_(d,i)R_ab^[d]=(R_ab^[d])^(tensor s)C_(d,i).        (1.6)
```

Using all target orientations, a pure-top defect is supported only on the
joint zero or joint unitary spectral sectors of `|R_ab^[d]|`.  The
persistent base response lies in the joint zero sector, because
twofold mixing gives `R_ab^[0]=0` on `L2_0(mu)` and interlevel coherence
preserves this equality.  Thus (1.6) supplies no norm-one vector for the
line operator `C_i`.

---

## 2. What a finite deterministic descent would give

Let `pi:X->Z` be a nontrivial invariant standard factor, let
`nu=pi_*mu`, and let `R` be its factor transformation.  Push `lambda` to a
joining `bar lambda` on `Z^r`.  Assume for this section that every target
is determined by its complementary coalition: there are Borel maps

```text
F_i:Z^s->Z,                 i in [r],                 (2.1)
```

such that

```text
z_i=F_i(z_hat(i))             bar lambda-almost surely. (2.2)
```

No symmetry of `lambda` is assumed.

### Lemma 2.1 (all-orientation deterministic privacy is full Latin)

Put `F=F_0`, with its inputs ordered as roles `1,...,s`.  Then every
coordinate section of `F` is an invertible measure-preserving
transformation of `(Z,nu)` modulo null sets.  Its inverse is the
corresponding parastrophe supplied by (2.1).  All divisions can be chosen
jointly measurable.

#### Proof

The remote marginal in orientation zero is `nu^s`, so `F` is defined
`nu^s`-almost everywhere and `F_*nu^s=nu`.  Fix an input coordinate `j`.
Consider the triangular map

```text
L_j(z_1,...,z_s)
 =(F(z_1,...,z_s),z_1,...,z_(j-1),z_(j+1),...,z_s).  (2.3)
```

Its pushforward is the marginal of `bar lambda` on every role except
`j`.  By (1.1), this marginal is `nu^s`.  Hence `L_j` preserves product
measure.  Equation (2.2) in orientation `j` gives a measurable inverse to
`L_j` almost everywhere.  Disintegrating (2.3) over the other `s-1`
parameters shows that almost every `j`-section preserves `nu`; the
inverse-section statement follows from the inverse triangular map.
There are finitely many coordinates, so common conull domains and jointly
measurable divisions may be selected.  QED.

### Lemma 2.2 (the deterministic depth-two square is iid medial)

Assume that the pushed depth-two Hamming law has the usual iid open
`s by s` core and the same ordered line law `bar lambda` on every row and
column.  Then, on an iid matrix `(z_ij)_(1<=i,j<=s)`,

```text
F(F(z_11,...,z_1s),...,F(z_s1,...,z_ss))
 =F(F(z_11,...,z_s1),...,F(z_1s,...,z_ss))           (2.4)
```

for `nu^(s^2)`-almost every matrix.

#### Proof

Every boundary cell of the Hamming square is uniquely determined by its
`s` remote cells because the line relation is the graph of `F`.  Completing
the rows first therefore gives the left side of (2.4) at the remaining
corner.  Completing the columns first gives the right side.  They are the
same literal cell of one probability space.  The open core has law
`nu^(s^2)`, so the equality holds on the required product-a.e. domain.
No constant is substituted into an almost-everywhere identity.  QED.

Diagonal invariance of `bar lambda`, uniqueness in (2.2), and its product
remote marginal also give

```text
R F(z_1,...,z_s)=F(Rz_1,...,Rz_s)                    (2.5)
```

for `nu^s`-almost every input.

### Theorem 2.3 (zero-entropy medial response factors are trivial)

Assume (2.1)--(2.5), assume `R` is mixing, and assume `h(R)=0`.  Then
`Z` is the one-point probability space.

#### Proof

Lemmas 2.1--2.2 are exactly the hypotheses of the measured
Evans--Toyoda theorem proved in R-128.  Hence there are a compact
metrizable abelian group `G`, Haar measure `m_G`, a mod-zero isomorphism
`theta:(Z,nu)->(G,m_G)`, commuting continuous automorphisms
`alpha_1,...,alpha_s`, and `c in G` such that

```text
theta F(z_1,...,z_s)=sum_i alpha_i theta(z_i)+c       (2.6)
```

almost everywhere.

There is no hidden equivariance gap here.  Equation (2.5) says that `R`
conjugates an `F`-section with parameter `a` to the corresponding section
with parameter `Ra`.  It therefore normalizes the compact translation
group constructed in R-128 from all parastrophic section displacements.
In the Haar realization, every measurable normalizer of the translation
action is affine.  Thus

```text
theta R theta^(-1)(g)=beta(g)+d                       (2.7)
```

for a continuous group automorphism `beta` and `d in G`.  One may also
derive (2.7) directly from (2.5): compare two independent parameter
vectors in one coordinate section; the increment of the left side under
a Haar translation is independent of the base point, and the measurable
Cauchy equation gives `beta`.

The affine map (2.7) is mixing because `R` is a factor of the mixing
transformation `T`.  On characters,

```text
chi o R=chi(d) (beta^*chi),                           (2.8)
```

so mixing implies that `beta^*` has no nontrivial finite orbit; in
particular `beta` is ergodic.  An affine automorphism has the same
Kolmogorov--Sinai entropy as its linear part.  Rokhlin's compact-group
entropy theorem, valid without a Noetherian or finite-dimensional
hypothesis, says that every ergodic automorphism of a nontrivial compact
abelian group has strictly positive entropy.  Hence a nontrivial `G`
would give

```text
h(R)=h(beta)>0,
```

contrary to the hypothesis.  Therefore `G`, and hence `Z`, is trivial.
QED.

In the genuine hierarchy, every separable response factor generated by
R-272 responses lies in the Pinsker algebra: choose countably many
responses generating it and use the maximality of the Pinsker factor.
Its factor action is mixing.  Theorem 2.3 therefore proves that (2.2) on
any nontrivial such factor is impossible.

### 2.1 Exact Laurent relation at the forbidden endpoint

The affine endpoint also yields the promised one-generator algebraic
identity.  Let `gamma` be a nontrivial character of `G`.  Applying
`gamma` to the graph relation corresponding to (2.6) gives characters
`gamma_i` (obtained from `gamma` and the `alpha_i`) and a phase `omega`
such that, under the cluster joining,

```text
product_(i=0)^s gamma_i(z_i)=omega.                  (2.9)
```

At graph stage `m`, the left side is a constant phase times the character
whose dual element is

```text
delta_m=sum_(i=0)^s (beta^*)^(p_i(m)) gamma_i.        (2.10)
```

Weak convergence to (2.9) makes the `L2(m_G)` distance of that character
from a constant tend to zero.  A nontrivial Haar character is orthogonal
to constants and has fixed distance `sqrt(2)` from every unit constant.
Consequently

```text
delta_m=0                                             (2.11)
```

for every sufficiently late `m` in the chosen cluster subsequence.  This
is a genuine finite Laurent relation.  It is obtained only after the
product-a.e. Latin/medial bridge; it cannot be read backwards as a proof of
that bridge.  The entropy argument in Theorem 2.3 excludes the whole
endpoint without any finite-generation assumption on the dual module.

---

## 3. Exact separation of noise recovery from one-line recovery

The distinction between `Q_a` and `C_i` is not terminological.  The next
model satisfies the recovery conclusion exactly while the line channel is
strictly soft.

Let `(X,mu,T)` be any nontrivial stationary binary zero-entropy process;
it may be chosen mixing.  Fix a nonconstant real
`psi in L-infinity(mu)` with

```text
int psi dmu=0,                  ||psi||_infinity<=1.
```

For `0<|rho|<1`, define a probability on `X^r` by

```text
d lambda_rho/d mu^r
 =1+rho product_(i=0)^s psi(x_i).                    (3.1)
```

### Proposition 3.1 (all-noise hard, one-line soft)

The joining (3.1) has the following properties.

1. Every proper marginal is product, and (3.1) is equivalent to `mu^r`.
2. In every target orientation, with

   ```text
   Psi_hat(i)=product_(j!=i)psi(x_j),
   ```

   the response is

   ```text
   A_i Psi_hat(i)
     =rho ||psi||_2^(2s) psi.                        (3.2)
   ```

3. The entire source process, hence the response in (3.2), is recovered
   from every nondegenerate BSC output by R-279.
4. The target algebra and complementary-coalition algebra have only
   constants in common under `lambda_rho`.  Equivalently, the one-line
   channel has scalar multiplicative domain.  No nontrivial factor of the
   target is a measurable function of one remote coalition.

#### Proof

Integrating (3.1) in any omitted coordinate kills the top term, proving
the proper-product claim.  The density lies between `1-|rho|` and
`1+|rho|`, proving equivalence.  Conditional integration of
`Psi_hat(i)` gives (3.2).  Item 3 is the posterior-square recovery theorem
for zero-entropy processes.

If `f(x_i)=g(x_hat(i))` almost surely under `lambda_rho`, equivalence makes
the same equality hold under `mu tensor mu^s`.  Independence then gives
`f=E f=E g=g` almost surely.  This proves item 4.  QED.

The model is deliberately not called an off-diagonal counterexample.  If
`psi` is nonconstant and `T` is weakly mixing, (3.1) is not invariant under
the diagonal action unless its density is constant: an invariant
absolutely continuous density for the ergodic product action must be
constant.  Thus Proposition 3.1 proves the exact logical statement

```text
all-noise MD + all target Bayesian kernels
        does not imply one-line MD,                            (3.3)
```

and records that any valid transfer must use the singular cyclic graph
origin.  The reducing identities (1.5), rather than generic Markov-kernel
algebra, are the remaining possible source of such a theorem.

R-290 gives a complementary, dynamically covariant stress.  Inside one
fixed all-orders-mixing Bernoulli host it realizes a fixed diagonal soft
response, every proper role product, all standard-shift identities, and
countably many conditional replicas.  After each remote role is pulled
back by its own hyperpower, however, its source algebra is independent of
the designated diagonal source algebra and a fair source event has metric
distance exactly `1/2` from every diagonal event.  Genuine graph origin
has zero such returned-source defect.  Thus even a diagonal response does
not transfer `MD(Q_a)` to `MD(C_i)` unless the proof retains the literal
fixed-source embeddings before the ultralimit.

---

## 4. The replica decoder lives on the wrong measure class

Return to the genuine line kernel (1.2), in orientation zero.  Its
countable conditional-replica star is

```text
P_star(dx,d(y^a)_(a>=1))
 =mu(dx) product_(a>=1) kappa_0(x,dy^a).             (4.1)
```

After response-minimal compression, the empirical conditional law of the
arms determines the center response.  Hence there is a Borel decoder

```text
D((y^a)_(a>=1))=pi(x)                 P_star-a.s.     (4.2)
```

Group the coordinates by remote role.  On

```text
Y=(X^N)^s
```

let `zeta` be the actual role-colour law induced by (4.1), and let

```text
pi_prod=(mu^N)^s.                                    (4.3)
```

Every proper colour family has its product law.  If the response is
nontrivial, the empirical conditional-law event separating response
parameters has `zeta`-measure one and `pi_prod`-measure zero; in the
response-minimal setting R-255 proves

```text
zeta perpendicular pi_prod.                          (4.4)
```

Therefore (4.2) defines a deterministic `s`-input operation only on a
`pi_prod`-null carrier.  If `B` is that carrier and `H` is any Borel map
on its complement, then

```text
D_H=D on B,                 D_H=H off B               (4.5)
```

is the same decoder under the genuine star law and has arbitrary behavior
under the independent product law.  In particular none of the following
is determined by (4.2):

```text
(D_H)_*pi_prod,
invertibility of a coordinate section of D_H,
or the iid medial matrix identity for D_H.            (4.6)
```

All target orientations merely give several product-null carriers and
Bayesian parastrophes on their genuine laws.  Countably many such carriers
remain product-null in the simultaneous Hamming examples below.

At finite replica number `N`, physical graph realization chooses scales

```text
m_1(N),...,m_N(N)
```

after fixing `N` and the desired decoder error.  The decoder arity and all
its graph scales therefore move with `N`.  Taking `N->infinity` first
produces (4.2) but loses a finite graph row; taking graph stages first for
each `N` produces only moving observables.  Replacing either family by one
fixed product-law map is exactly an exchange of these two limiting
procedures.

### Proposition 4.1 (the first unlicensed medial step)

The actual Hamming field can imply equality of row-first and column-first
tail reconstructions only on its own compatible carrier.  It does not
imply (2.4) under `pi_prod^(tensor s)`.  Such an implication requires one
of the following additional statements, none of which is presently
proved:

1. a finite one-line multiplicative-domain factor;
2. absolute continuity of the tail carrier with respect to the role
   product;
3. a product-measure-preserving standardization of the tail decoder;
4. interchange of the ordered graph-scale limits which makes the same
   decoder act in rows and columns.

#### Proof

Equality on the genuine carrier is unchanged by every modification in
(4.5), whereas an iid medial identity is a statement about the values of
the modification on a product-conull set.  Hence the former cannot imply
the latter without a theorem connecting the two measure classes.  The
finite physical quantifiers above show that no such connection is hidden
in the conditional-replica diagonalization.  QED.

---

## 5. Plane circuits and the hard-tail misidentification

In a binary Hamming plane, if `R_0,...,R_(r-1)` and
`C_0,...,C_(r-1)` are its row and column syndromes, then pointwise

```text
product_i R_i=product_j C_j.                          (5.1)
```

Thus any one syndrome is determined by the other `2r-1` syndromes.  Over
infinitely many fresh planes this produces a hard directing tail for the
syndrome algebra.  It does not prove that a response

```text
q=A_0(G^(tensor s))                                   (5.2)
```

is measurable in that tail.

The distinction is already quantified in R-270.  If `F` is the parity of
a central face, `H_j` the parity of a fresh extension, and

```text
Q=E(H_j|central face),
```

then only

```text
E(Q|F)=c+[b^(r-1)-bc](F-b)/(1-b^2)                  (5.3)
```

is forced.  Excess conditional variance may make the laws of `Q` given
`F=1` and `F=-1` overlap; `Q` need not determine `F`, and `F` need not
determine the full response.  Equation (5.1) lives in the syndrome
sigma-algebra, while (5.2) lives in the full target response algebra.
Identifying them is an additional factor-inclusion assertion.

The all-orientation endpoint of R-273 does not supply that inclusion.  It
says that the pure-top functional is supported in the joint zero/unitary
sectors of a graph-overlap operator.  The persistent response (5.2) lies
in the zero sector.  A hard unitary syndrome tail may therefore coexist
with a response which has zero projection to it.

---

## 6. Exact all-orientation Hamming stress

R-137 supplies a single countable-axis probability field for `r=3` which
tests precisely the proposed support-to-operation promotion.  Its cell
alphabet is

```text
A={-1,1} x {0,1,2}.
```

The first coordinate is a noisy Haar tensor-parity field; the second is a
strictly positive coarse factor of a hidden addition field on `Z/12Z`.
Let `P_infinity` be the resulting law on the finite-support Hamming index
set `{0,1,2}^(N)`.

### Theorem 6.1 (static Hamming compatibility without an operation)

The field `P_infinity` has all of the following exact properties.

1. Every finite Hamming cube is projectively consistent under all face
   maps, and all intersecting lines share their cells literally.
2. Every proper family of complete parallel slabs is a product of the
   lower-dimensional laws; every open `{0,1}^d` core is iid.
3. Every line has one fixed proper-product law with strictly positive
   density on `A^3`.  Its rerooted kernels satisfy all Bayesian
   parastrophe identities of R-240.
4. At every cell, in every fresh-axis orientation, the two remote role
   families recover a nontrivial directing bit from their empirical law;
   either one-role family, even over all fresh axes, is iid and private.
   These events hold simultaneously for all cells and all finite used-axis
   sets.
5. Every plane syndrome identity such as (5.1) holds pointwise.
6. The visible line has no nontrivial deterministic quotient relation.
   Its fresh row-first and column-first Markov compositions differ by

   ```text
   15/2048                                               (6.1)
   ```

   on one explicit input, so even stochastic mediality fails.

#### Proof

Items 1--5 are the inverse-limit tensor-code and strong-law calculations
of R-137.  For item 6, strict positivity makes the line law equivalent to
the product law on the finite alphabet.  If a nonconstant quotient of one
role were determined by the other two, the same equality would hold under
three independent quotient variables, which is impossible.  The coarse
hidden-addition kernel has row-first probability `671/2048` and
column-first probability `41/128` on the input recorded in R-137; their
difference is (6.1).  Projecting any proposed medial operation to this
coordinate would preserve mediality and contradict the computation.  QED.

The theorem does not satisfy the cyclic graph recursion.  Its iid-time
lift is Bernoulli, so separated powers of a finite cube converge to three
independent cubes, whereas the prescribed next-axis cube is nonproduct.
Thus it fails exactly

```text
eta_(d+1)=lim_m
 Law_eta_d((S_d^(p_i(m))z)_(i=0)^2).                 (6.2)
```

This is why Theorem 6.1 is a stress, not a counterexample.  It proves that
all static Hamming orientations, DLR rerooting, plane circuits, proper
slabs, and simultaneous tail supports still do not define a product-law
operation.  Any completion must use (6.2) before taking the tail limit.

### 6.1 The three exact stress levels must not be conflated

There are three different compatibility packages in the existing ledger.

1. Applying the R-240 incidence-hypertree construction to the strict
   Lancaster kernel (3.1) gives conditional independence of every family
   of incident arms over its center, in every anchor orientation and at
   every tree depth.  The first Hamming loop is absent.
2. For every prescribed finite Hamming depth, R-260 gives a strictly
   positive binary law with all conditional-iid cell stars, all proper
   slabs, all faces, and all axis symmetries.  Its allowed soft parameter
   is not uniform in depth; the sparse table's radius in fact tends to
   zero by R-261.
3. Theorem 6.1 gives one fixed-parameter all-depth Hamming field with all
   slab and loop compatibilities and simultaneous tail recovery.  It does
   not assert that its visible complete arms are conditionally iid over
   the visible center.

Thus no one of these models is silently promoted to an adversary satisfying
the full genuine R-109 package.  Conversely, a proposed proof must identify
the exact use of the joint star/loop compatibility; citing either half of
the package separately cannot yield (8.1).

---

## 7. Cubic-coupling audit

It is tempting to restrict the Hamming arrays to binary faces and invoke
an ergodic cubic-coupling or nilspace structure theorem.  Two required
axioms are not available.

### 7.1 Face symmetry

The law `eta_d` is built by an ordered nested sequence of weak limits.
Permuting axes permutes the order of those limits.  R-281 constructs a
coherent average over orders, but insertion of the next graph axis at one
extremal rank does not preserve that average.  Hence the genuine hierarchy
has face projectivity but no proved invariance under all cube morphisms.

### 7.2 Adjacent-face conditional independence

A cubic coupling requires the sigma-algebras of suitable adjacent complete
faces to be conditionally independent over their intersection, equivalently
an identity of full conditional-expectation projections.  R-240 proves
conditional independence of complete arms through one cell over that cell.
Two adjacent stars share one line; the coupling of all their remaining
arms is an undetermined two-dimensional face datum.  Bayesian consistency
only makes the two descriptions of the shared line agree.

R-273 does not fill this gap.  Its identity

```text
Qhat_a C_(d,i)=C_(d,i)Q_a                             (7.1)
```

is a reducing square for the target-to-complement response corner.  It is
not the statement

```text
E_(face a) E_(face b)=E_(face a intersection face b) (7.2)
```

on arbitrary functions of the two complete face algebras.  The positive
Schur complement in R-273 explicitly leaves a free face Gram component.
Accordingly neither the face-symmetry axiom nor the adjacent-face
conditional-independence axiom of a cubic coupling has been proved.
Invoking a nilspace structure theorem at this point would assume the
missing compatibility rather than derive it.

---

## 8. Exact endpoint and unresolved statement

The preceding results isolate a short conditional closure.

### Theorem 8.1 (finite MD closure theorem)

Suppose a nontrivial invariant subfactor `Z` of the R-272 response factor
has the following property in the base line joining: for every target
orientation, the `Z`-coordinate of the target is measurable from the
`s` remote `Z`-coordinates.  Then the least-order bad cluster cannot exist.

#### Proof

Lemma 2.1 gives a full-Latin operation and its divisions.  The genuine
depth-two sum grid gives iid mediality by Lemma 2.2.  R-272 puts `Z` in the
Pinsker factor, while mixing passes to factors.  Theorem 2.3 makes `Z`
trivial, contradicting the hypothesis.  QED.

The hypothesis of Theorem 8.1 is exactly a nontrivial multiplicative
domain for the one-line channel, aligned through all target orientations.
The strongest currently proved inputs stop strictly before it:

* R-272 places the response in `MD(Q_a)`, not in `MD(C_i)`;
* the replica tail decoder is defined on a singular role-colour law;
* R-273 puts the persistent response in the joint zero overlap sector;
* plane circuits harden only their syndrome algebra;
* R-240 does not determine the coupling of adjacent complete stars;
* ordered graph recursion does not license an exchange of axis-limit
  orders.

R-290 sharpens the last item: abstractly isomorphic role sources and a
fixed diagonal response are insufficient; the returned role algebras must
equal, not merely be isomorphic to, the diagonal standard source algebra.

Thus the first unresolved implication is

```text
same-sequence recursion (1.5)--(1.6)
 + all-depth compatible conditional replicas
 + q in MD(Q_a) for every a!=0
       => a nonzero aligned factor in MD(C_i) for every i.   (8.1)
```

Once (8.1) is proved, no additional entropy, algebraic, or compactness
lemma is missing.  Proposition 3.1 and Theorem 6.1 show that deleting the
same-sequence tag, or applying it only after the replica limit, makes
(8.1) false.

## 9. Quantifier and circularity audit

1. All times are normalized only by a common translation.  Negative and
   interlaced times are allowed; only pairwise differences escape.
2. The Latin statement is invoked only after deterministic recovery in
   every orientation.  Pairwise independence, response minimality, and
   tail recovery are never called Latin.
3. The medial identity is evaluated on the iid open square only after the
   one-line relation is a product-a.e. deterministic graph.  No decoder
   defined on a singular carrier is inserted into R-128.
4. The entropy contradiction uses Rokhlin's theorem for arbitrary compact
   metrizable abelian groups; no Noetherian, finite-dimensional, or finite-
   entropy assumption is imposed.
5. The Laurent identity (2.11) is derived from an already obtained compact
   group factor.  It is not used circularly to construct that factor.
6. Proposition 3.1 is an abstract channel stress and is explicitly not
   diagonally invariant.  Theorem 6.1 is an all-depth static stress and is
   explicitly not a same-sequence graph hierarchy.
7. R-273's zero/unitary theorem is not strengthened to a one-line
   multiplicative-domain theorem.  The base response is tracked in its
   actual zero sector.
8. Cubic-coupling structure is not cited, because face symmetry and full
   adjacent-face conditional independence have not been established.

**Status.**  The medial/Latin endpoint is completely closed and the first
illegitimate limit/carrier replacement is identified.  The remaining
finite one-line multiplicative-domain descent (8.1) is an origin-sensitive
least-order induction step and is not proved here.
