# R-092: one common stationary soft-parity Fourier law

This branch starts strictly after the homogeneous sign reduction.  There is
one fixed stationary sign process `X`, not a different process for every
filter, and an infinite sequence

```text
p_m=sum_(a in A_m)u^a,          |A_m|=r,
gap(p_m):=min_(a!=b in A_m)|a-b| -> infinity,          (0.1)
muhat(p_m)->rho!=0.                                   (0.2)
```

Every nonempty proper subcheck has coefficient tending to zero.  Stationarity
already gives the same coefficient to every translate `u^t p_m`; the issue is
whether the coefficients for **all** translates and **all** `m` can belong to
one positive-definite Fourier transform whose shift is mixing.

The conclusions are as follows.

1. Literal exact translated parity is impossible in a nontrivial centered
   mixing process.  The constraints generate a principal Laurent ideal and
   put the process in a finite affine LFSR fiber.  This does **not** extend to
   merely asymptotically exact moving filters.
2. The uncorrected residue construction behind R-059 does compactify to one
   honest probability measure on `{-1,1}^Z`.  Averaging its finitely many
   phases makes it stationary, and it realizes every translated filter in
   the residue-homogeneous tail simultaneously.  It also has the explicit
   obstruction

   ```text
   muhat(1+u^(q ell))=theta^2       for every ell!=0.  (0.3)
   ```

   Thus positive definiteness and projective consistency alone do not destroy
   all the soft checks; in this common-measure completion they retain a
   visible two-point phase.
3. The endpoint correction in R-059 cannot be imposed simultaneously on an
   arbitrarily large same-residue clique.  A one-line positive-definiteness
   inequality gives `N theta^2<=1`.  Separate laws for separate endpoint
   pairs therefore do not have the finite-intersection property needed for a
   pairwise-independent compactification.
4. Closing the prescribed coefficients under the whole gcd ideal also forces
   a two-point coefficient.  The unique flat ideal spectrum is a Haar/finite-
   LFSR mixture, has entropy `(1-a)log 2` at plateau magnitude `a`, and is
   nonergodic.  Soft
   expectations themselves, however, do not form an ideal; assuming that
   closure would be the missing theorem.
5. A new entropy rigidity statement uses the fact that the measure is common.
   If the entropy bound for any one nonzero check is attained and the source
   is mixing, then the entire source is the canonical one-filter law.  It
   cannot also carry a persistent increasingly separated filter sequence.
   Hence every row of a genuine common soft obstruction has strict entropy
   slack.  The slack need not be uniform, so this does not settle the limit.
6. A simultaneous all-scale Riesz/Gibbs product with nondecaying couplings is
   outside every summable-influence/high-temperature regime.  In the latter
   regime quantitative mixing gives mixing of all orders and forces (0.2) to
   vanish.  Infinite nondecaying interactions can instead select precisely
   the kind of global phase displayed in (0.3).

The unrestricted soft case `0<|rho|<1` remains exactly the global
compatibility problem, not a compactness formality.  Constructing a mixing
law with (0.1)--(0.2) would give a counterexample to the corresponding
multiple-mixing assertion; proving that every such common law has a nonzero
two-point coefficient would close that assertion after the homogeneous
reduction.  The results below exclude several natural projective completions
without claiming either theorem-strength conclusion.

All logarithms are natural.  Put

```text
H_2(t)=-t log t-(1-t)log(1-t).                         (0.4)
```

## 1. Fourier and positivity ledger

Write `X_n=(-1)^(xi_n)` with `xi in F_2^Z`, and let

```text
R=F_2[u,u^(-1)],
chi_q(X)=product_(a in supp(q))X_a,
muhat(q)=int chi_q dmu.                               (1.1)
```

The compact group `Omega=F_2^Z` has discrete dual `R`.  A function
`F:R->R` is the Fourier transform of a probability measure exactly when
`F(0)=1` and it is positive definite:

```text
sum_(i,j) z_i conjugate(z_j) F(q_i+q_j)>=0             (1.2)
```

for every finite list.  Shift invariance is

```text
F(u^t q)=F(q).                                        (1.3)
```

Thus the all-translation part of the problem is not a new list of one-point
constraints.  Its content lies in the coefficients of sums of translated
rows.

The elementary Gram inequality records exactly what positivity supplies.

**Lemma 1.1 (biased-character Gram bound).**  For arbitrary characters
`Z_i=chi_(q_i)`,

```text
(1/N^2) sum_(i,j) muhat(q_i+q_j)
   =E |(1/N)sum_i Z_i|^2
   >= |(1/N)sum_i muhat(q_i)|^2.                       (1.4)
```

In particular, if every `muhat(q_i)>=a>0`, then the average off-diagonal
coefficient is at least

```text
(N a^2-1)/(N-1).                                     (1.5)
```

This forces large coefficients of some `q_i+q_j`, but it does not say that
one of those sums is a binomial.  With `q_i` equal to translated `r`-rows,
the sum normally has up to `2r` terms.  For far translations of one fixed
row, ordinary mixing of the two fixed row observables makes the coefficient
tend to the square of the row bias, so (1.4) is sharp and harmless.

There are two different compactness questions which should not be conflated.

* Prescribed Fourier equalities and stationarity are closed conditions on
  the compact space of probability measures.  A measure satisfying a
  countable list exists if every **joint finite sublist** has one common
  completion.
* Measure-theoretic mixing is not a closed finite-dimensional condition.
  Even the weaker requirement `muhat(1+u^n)=0` for every `n!=0` requires the
  finite-intersection property for arbitrarily many pair constraints at
  once.

R-059 constructs a completion after choosing one endpoint pair.  Different
choices give different cell laws.  That is not the finite-intersection
property for all pairs, and Section 4 below gives a quantitative obstruction
inside that construction.

## 2. Exact translated parity: the affine PID collapse

The exact and soft regimes have genuinely different algebra.

**Theorem 2.1 (literal exact family is a finite affine LFSR phase).**  Let
`{p_m}` be any nonempty countable family of nonzero Laurent polynomials.
Suppose that for every `m`

```text
muhat(p_m)=epsilon_m in {+1,-1}.                       (2.1)
```

Then, on one common conull set, every translated check is deterministic:

```text
chi_(u^t p_m)(X)=epsilon_m       for all m,t.          (2.2)
```

If these affine equations are consistent, their solution set is contained
in one fiber of `Phi_d`, where `d` is the gcd of the family.  That fiber is
finite.  Consequently a stationary mixing measure satisfying (2.1) is a
point mass; in particular it cannot have a fair or centered coordinate.

**Proof.**  A sign with expectation `+1` or `-1` is almost surely constant.
Stationarity and countability give (2.2) simultaneously.  In bit notation,

```text
Phi_(p_m)xi=b_m 1,       (-1)^(b_m)=epsilon_m.         (2.3)
```

The Laurent ring is a PID and Noetherian, so the gcd is attained by a finite
subfamily.  Choose Bezout coefficients

```text
d=sum_(j=1)^J a_j p_(m_j).                            (2.4)
```

Applying the corresponding cellular maps to (2.3) gives

```text
Phi_d xi=c 1,
c=sum_j b_(m_j) a_j(1) in F_2.                        (2.5)
```

After multiplying by a monomial, normalize `d` to have nonzero constant and
leading coefficients and span `D`.  The recurrence (2.5) is determined by
`D` initial bits, so its fiber has exactly `2^D` elements.  The full solution
set is a shift-invariant subset of that finite fiber.  A mixing invariant
measure on a finite permutation is supported on a fixed point.  A shift-fixed
sign sequence is constant, hence is not centered.  QED.

The signs in (2.1) can themselves be inconsistent; then the solution set is
empty before any mixing argument.  This is the affine-sign issue hidden by a
pure ideal notation.

The theorem does **not** apply merely because

```text
muhat(p_m)->+1 or -1                                  (2.6)
```

while `p_m` moves.  In that case the violation density of the `m`th
recurrence tends to zero, but no fixed recurrence is exact.  The entropy
calculation in Section 6 gives `h(mu)=0`, and no more: a binomial multiple of
`p_m` may require a quotient whose weight grows faster than the reciprocal
violation probability.  Turning (2.6) into (2.5) without a quantitative
complexity bound would silently replace asymptotic parity by exact parity.
There is one important qualified exception from R-084: if the moving filters
admit binomial certificates using a uniformly bounded number of translated
rows, then a union bound survives the approximation and gives a genuine
soft exclusion.  The obstruction above concerns families whose shortest
certificate length is unbounded.

## 3. A single stationary all-filter residue law

There is a useful global completion hidden inside the finite-network
construction.  It applies to the residue-homogeneous tail extracted in
R-056/R-059.  Put

```text
q=r+1.                                                (3.1)
```

Assume, after deleting a finite prefix, that

1. every gap within `supp(p_m)` is greater than `q`; and
2. modulo `q`, the support of every `p_m` contains every residue except one.

Translations rotate the missing residue.  These are the only geometric
properties used here.

Choose signs `A_0,...,A_(q-1)` with density relative to the fair law

```text
f_A(A)=1+gamma sum_(j=0)^(q-1) product_(a!=j)A_a,
|gamma|<=1/(2q).                                      (3.2)
```

Then

```text
E product_(a in I)A_a = gamma
    if I=[q]\{j} for some j,
=0  for every nonempty |I|<=q-2.                     (3.3)
```

Let `(B_k)_(k in Z)` be iid signs, independent of `A`, with

```text
E B_k=theta,              0<theta<1.                  (3.4)
```

For the moment use the fixed cell decomposition `n=qk+a` and define

```text
X_(qk+a)=A_a B_k.                                     (3.5)
```

Denote this law by `mu_0`.  It is invariant under the `q`th power of the
shift.  Make it fully stationary by the finite phase average

```text
bar(mu)=q^(-1) sum_(j=0)^(q-1) (S^j)_*mu_0.           (3.6)
```

**Theorem 3.1 (one common projectively consistent soft-parity law).**  The
single stationary law `bar(mu)` satisfies, for every tail index `m`, every
translation `t`, and every nonempty subpolynomial `v` of `u^t p_m`,

```text
bar(muhat)(v)=
   gamma theta^r,   if v=u^t p_m,
   0,               if v is proper.                  (3.7)
```

It has fair one-site marginals and entropy

```text
h(bar(mu))=q^(-1)H_2((1+theta)/2).                    (3.8)
```

But for every nonzero integer `ell`,

```text
bar(muhat)(1+u^(q ell))=theta^2.                       (3.9)
```

In particular it is neither coordinate-pair mixing nor measure-theoretically
mixing.

**Proof.**  A row uses `q-1=r` distinct residue colors.  The gap hypothesis
also puts its sites in distinct cells.  Its color moment is `gamma` by
(3.3), and its cell moment is `theta^r`, giving the first line of (3.7).
A proper row subset uses at most `q-2` colors, so its color moment is zero
regardless of the cell variables.  These statements hold for every
translation already under `mu_0`; phase averaging preserves them.  Singleton
color moments vanish, so every `X_n` is fair.

The finite color vector and finite phase have zero entropy rate.  Given them,
there is one iid `B` innovation per `q`-site cell, up to a finite-to-one
ambiguity, which gives (3.8).

Finally, under every phase in (3.6), two sites a distance `q ell` apart have
the same color and distinct cells.  The color square is one and the two iid
cell means multiply, proving (3.9).  QED.

This is not the endpoint-corrected law of R-059 and does not depend on a
chosen finite network.  It is one measure on all integer sites, so all of its
finite marginals are automatically projectively consistent.  Its purpose is
to locate the missing condition sharply: simultaneous row compatibility is
possible, but this completion stores it in a global residue phase detected
by a fixed arithmetic progression of two-point coefficients.

Both signs of the row coefficient occur by choosing the sign of `gamma`.
The construction gives all sufficiently small coefficients.  This is enough
for the homogeneous obstruction audit: multiplying any candidate sign
process by an independent iid sign of mean `alpha` replaces an `r`-row
coefficient `rho` by `alpha^r rho` and leaves every vanishing proper
coefficient vanishing.

## 4. Why the endpoint corrections do not compactify

R-059 changes the cell law for one chosen same-color endpoint pair so that
its product moment is zero while preserving each row moment.  A global
pairwise-independent completion would have to do this jointly for
arbitrarily many same-color cells.

**Lemma 4.1 (same-color clique obstruction).**  Let `B_1,...,B_N` be signs
with

```text
E B_i=theta  for every i,
E B_i B_j=0  for i!=j.                                (4.1)
```

Then

```text
N theta^2<=1.                                         (4.2)
```

**Proof.**  Cauchy--Schwarz, or positivity of the covariance matrix, gives

```text
N^2 theta^2=(E sum_i B_i)^2
 <=E(sum_i B_i)^2=N.                                  (4.3)
```

QED.

For the representation (3.5), the product of two same-color `X` variables
is exactly the corresponding cell product.  Thus no law in this rank-one
color/cell architecture can make an arbitrarily large same-residue clique
pairwise independent while retaining `theta!=0`.  In particular, the
one-pair corrections in R-059 do not have the finite-intersection property
required by compactness.

There is also a mixing version of the same obstruction.  If the cell process
is stationary and mixing with mean `theta`, then

```text
E X_a X_(a+q ell)=E B_0B_ell ->theta^2,               (4.4)
```

so making the cells more general but retaining a common color secret does
not remove the two-point phase.  A successful common mixing law would have
to abandon this finite global residue selector, not just improve its
finite-pair correction.

## 5. PID closure and the flat-ideal phase

Let `d` be a nonzero normalized Laurent polynomial and

```text
K_d=ker Phi_d.                                        (5.1)
```

This is a finite shift-invariant group.  Let `lambda` be fair Bernoulli Haar
measure on the full shift and `kappa_d` Haar measure on `K_d`.  For
`0<=a<=1`, define the single stationary measure

```text
mu_(d,a)=(1-a)lambda+a kappa_d.                        (5.2)
```

Pontryagin duality gives

```text
muhat_(d,a)(f)=
   a,  f in (d)\{0},
   0,  f notin (d), f!=0.                             (5.3)
```

Thus, if every `p_m` belongs to `(d)`, (5.2) realizes every translated
`p_m`-check with the same bias in one projectively consistent measure.  It
also gives zero to a proper subcheck whenever that subcheck lies outside
`(d)`.  If a proper subcheck belongs to `(d)`, this particular flat model
does not realize the canonical row law; that divisibility condition must be
checked rather than assumed.

Every nonzero `d` divides a binomial.  Indeed, `u` is a unit in the finite
ring `F_2[u]/(d)`, so for some `L>=1`,

```text
d q_L=1+u^L.                                          (5.4)
```

Consequently (5.3) gives the fixed endpoint coefficient

```text
muhat_(d,a)(1+u^L)=a.                                 (5.5)
```

The phase is also visible in entropy:

```text
h(mu_(d,a))=(1-a)log 2,                               (5.6)
```

because the two invariant components have entropies `log 2` and zero.  For
`0<a<1`, this is strictly below the one-row ceiling
`H_2((1+a)/2)`.

The mixture is not merely one example; flat closure of the whole ideal has
a unique output law.

**Theorem 5.1 (flat ideal rigidity).**  Suppose a probability measure `mu`
satisfies

```text
muhat(d s)=a        for every nonzero s in R.          (5.7)
```

Then `0<=a<=1` and the syndrome process `Y=Phi_d X` has law

```text
Law(Y)=(1-a)lambda+a delta_(all +1).                   (5.8)
```

In particular (5.5) holds, whether or not the lift of `Y` is chosen as in
(5.2).

**Proof.**  The Fourier transform of `Y` is `1` at zero and `a` at every
nonzero character.  On any `N` independent characters the Gram matrix has
diagonal `1` and off-diagonal `a`; positivity for arbitrary `N` gives
`a>=0`, while `a<=1` is immediate.  The right side of (5.8) has exactly this
Fourier transform, so uniqueness of Fourier transforms proves the claim.
Equation (5.4) then gives (5.5).  QED.

The Frobenius trinomial from R-084 is the cleanest exact specialization.
Take

```text
d=1+u+u^2,
p_m=d^(2^m)=1+u^(2^m)+u^(2^(m+1)).                   (5.9)
```

Every proper subcheck of `p_m` lies outside `(d)`: the only nontrivial case
is a binomial `u^a(1+u^(2^m))`, and `d` divides `1+u^n` exactly when
`3|n`.  Hence (5.2) is centered and gives, in one measure and for every
translation and every `m`,

```text
muhat(p_m)=a,
muhat(v)=0 for every nonempty proper v subset p_m,
muhat(1+u^3)=a.                                      (5.10)
```

For the negative top sign, replace `kappa_d` by Haar measure on the affine
fiber `Phi_d X=all -1`.  The quotient `p_m/d=d^(2^m-1)` has odd weight,
so every top coefficient is `-a`; the endpoint quotient
`(1+u^3)/d=1+u` has even weight, so the two-point coefficient in (5.10)
remains `+a`.  Thus both soft signs have a fully projectively consistent
common stationary model, and both expose the same fixed two-point phase.

For this same Frobenius family, R-084's bounded-certificate argument excludes
a common **mixing** law whenever the limiting magnitude exceeds `1/2`.
Writing `N=2^m`,

```text
(1+u^N)p_m=1+u^(3N).                                 (5.11)
```

After orienting the two translated row characters to have positive mean,
the pointwise sign inequality gives

```text
E chi_(1+u^(3N))
   >=2|muhat(p_m)|-1.                                (5.12)
```

Thus `|rho|>1/2` forces a nonzero two-point coefficient along lags tending
to infinity, contradicting mixing.  More generally a certificate using at
most `C` row occurrences gives the threshold

```text
|rho|<=1-1/C                                         (5.13)
```

for a mixing common law.  Separation alone supplies no uniform `C`; the
unbounded-certificate regime is the one left open below.

An affine variant replaces `a` in (5.7) by `a chi_s(y_*)` and replaces the
atom in (5.8) by `delta_(y_*)`.  A stationary version requires the atomic
syndrome to be shift fixed (or an invariant finite orbit mixture).  This is
the correct way to encode compatible negative selected check signs; a
constant negative value on **every** nonzero element of an infinite ideal is
itself ruled out by positivity.

The limitation is decisive.  Exact constraints are closed under sums and
Laurent multiples because deterministic characters can be multiplied.
Soft expectations are not: from `E chi_p=rho` and `E chi_q=rho` one cannot
deduce the expectation of `chi_(p+q)`.  Therefore replacing the given set of
soft coefficients by the flat ideal condition (5.7) would assume precisely
the propagation that has to be proved.

## 6. Entropy of one common family

For every nonzero fixed filter `p`, the cellular factor `Phi_p` is finite to
one and preserves metric entropy.  Hence, with

```text
b_m=muhat(p_m),
Y^m=Phi_(p_m)X,                                       (6.1)
```

one has

```text
h(mu)=h(Y^m)<=H_2((1+b_m)/2).                         (6.2)
```

Taking the limit gives the genuinely global consequences

```text
h(mu)<=H_2((1+rho)/2)       if |rho|<1,
h(mu)=0                     if |rho|=1.               (6.3)
```

The inequalities do not add over `m`.  For a finite family
`p_1,...,p_M`, let `d_M` be its gcd.  The joint cellular map

```text
X |->(Phi_(p_1)X,...,Phi_(p_M)X)                      (6.4)
```

has kernel `K_(d_M)`, hence finite fibers, and therefore

```text
h(Y^1,...,Y^M)=h(X).                                  (6.5)
```

The exact syzygies

```text
Phi_(p_i)Y^j=Phi_(p_j)Y^i                             (6.6)
```

store all outputs at entropy rate one common source, not `M` independent
sources.  This is the entropy form of the PID rank-density obstruction.

There is nevertheless a strict common-measure consequence at entropy
saturation.  It is useful to state the rigidity input first.

**Lemma 6.1 (mixing lift of an iid syndrome is canonical).**  Let `p` be a
fixed nonmonomial Laurent polynomial, let `|b|<1`, and suppose `mu` is
stationary and mixing.  If `Phi_p X` is iid with sign mean `b`, then

```text
muhat(q)=
   b^(wt(s)),  q=p s,
   0,          p does not divide q.                   (6.7)
```

**Proof.**  The first line is the iid syndrome Fourier formula.  For
`q` outside `(p)`, choose `L` with `p|(1+u^L)` and put

```text
a=q(1+u^L)/p,
S_k=1+u^L+...+u^((k-1)L).                             (6.8)
```

Then

```text
q+u^(kL)q=p a S_k.                                   (6.9)
```

Mixing of the two fixed `q`-cylinder characters gives

```text
muhat(q+u^(kL)q)->muhat(q)^2.                         (6.10)
```

The left side equals `b^(wt(aS_k))`.  If `p` does not divide `q`, then
`wt(aS_k)->infinity`: split the coefficients of `a` by residues modulo `L`.
If some residue class has odd coefficient sum, convolution with the length
`k` all-ones string has `k-O(1)` nonzero coefficients.  If every residue
sum is even, each residue polynomial is divisible by `1+z`, so
`1+u^L` divides `a`; cancellation in (6.8) would then imply `p|q`, a
contradiction.  Since `|b|<1`, the left side of (6.10) tends to zero, hence
`muhat(q)=0`.  QED.

**Corollary 6.2 (strict entropy slack for a common separated family).**
Assume `mu` is mixing and carries an infinite increasingly separated family
with coefficients bounded away from zero along a tail.  For every fixed
index `j` with `b_j!=0`,

```text
h(mu)<H_2((1+b_j)/2).                                 (6.11)
```

**Proof.**  Equality would make `Y^j` iid, because a stationary binary
process has entropy rate equal to its one-site entropy only when its
coordinates are independent.  Lemma 6.1 would then give (6.7) for the whole
source.  R-064's bounded-quotient lemma says that a fixed `p_j` canonical
law has Fourier coefficient tending to zero on every increasingly separated
polynomial sequence: a nonvanishing coefficient would bound the quotient
weight, and multiplying a fixed nonmonomial by a bounded-weight quotient
leaves a bounded internal gap.  This contradicts the tail coefficients.
QED.

This is an all-`m` conclusion: equality for one row is excluded because the
same measure must carry every later row.  It still supplies no uniform gap
in (6.11).  It is possible numerically that

```text
h(mu)=H_2((1+rho)/2)<H_2((1+b_m)/2)                   (6.12)
```

for every `m`, with the deficits tending to zero.

At the limiting equality in (6.12), the output rows become locally iid in a
uniform finite-order sense.  Indeed, writing

```text
delta_m=H(Y^m_0)-h(Y^m)->0,                           (6.13)
```

the total correlation of any `K` coordinates of `Y^m` is at most
`K delta_m`, because each conditional entropy is at least the entropy rate.
Pinsker's inequality therefore gives, for every fixed Laurent polynomial
`s`,

```text
muhat(p_m s)=E chi_s(Y^m)->rho^(wt(s)).                (6.14)
```

The multiplier `s` must be fixed before `m->infinity`.  Choosing the moving
quotient `q_m` for which `p_m q_m` is a binomial is invalid: its weight can
grow faster than `1/delta_m`.  Equation (6.14) is the precise entropy
saturation frontier, not a two-point conclusion.

## 7. Simultaneous Riesz products and Gibbs interactions

For one fixed `p`, the translated characters `{u^t p:t in Z}` are linearly
independent over `F_2`; this is why the one-filter innovation/Riesz product
is exact.  The union over different filters is never dissociated.  For every
pair `p_i,p_j`, commutativity gives the Koszul relation

```text
p_j p_i+p_i p_j=0,                                   (7.1)
```

which expands into `r` translated `p_i` rows and `r` translated `p_j` rows.
Thus multiplying all one-filter Riesz products as if their syndromes were
independent double-counts characters already at finite order.

Consider formally a translation-invariant interaction

```text
sum_m lambda_m sum_t chi_(u^t p_m).                   (7.2)
```

Each site belongs to `r` translated interactions at every scale `m`.
Absolute local control therefore requires at least a summability condition
on `{lambda_m}`.  A standard Dobrushin sufficient condition has total
influence bounded by a constant multiple of

```text
sum_m r(r-1)|tanh(lambda_m)|.                         (7.3)
```

Inside such a uniqueness region the Gibbs state has a quantitative mixing
coefficient.  Quantitative two-block mixing implies mixing of every fixed
order by splitting an ordered tuple across a largest gap and inducting.
Hence for (0.1),

```text
E product_(a in A_m)X_a -> product_(a in A_m)E X_a=0. (7.4)
```

Finite-range primitive Markov Gibbs laws, summable-influence specifications,
and square-summable absolutely continuous Riesz densities are therefore not
candidates for the common soft obstruction.

Conversely, maintaining a direct nondecaying coupling at infinitely many
scales makes (7.3) diverge and makes the formal energy per site in (7.2)
non-summable.  Finite-volume limits may still exist, but neither uniqueness
nor mixing follows; a global selector or phase can survive.  Sections 3 and
5 give two explicit stationary outcomes of exactly that type.  Calling the
formal product a high-temperature Riesz product does not establish a common
mixing measure.

There is a second elementary regularity test.  If a putative global Riesz
law has an `L^2` density with respect to fair Bernoulli Haar measure, then its
Fourier coefficients are square summable and hence vanish at infinity.
The distinct escaping characters `p_m` cannot have coefficients tending to
`rho!=0`.  Thus any common all-scale construction is globally singular with
respect to Haar, even when each finite-volume density is positive and smooth.

## 8. What a genuine soft completion must evade

Let `0<|rho|<1`.  The preceding results leave a sharply delimited object.
A successful common law would have to satisfy all of the following at once.

1. It is one shift-invariant measure on `{-1,1}^Z`, not a stage-dependent
   sequence of one-filter laws or endpoint-dependent finite couplings.
2. Its Fourier transform is positive definite on the entire Laurent group,
   including every cross-filter sum and every Koszul relation.
3. It has the canonical asymptotic `r`-row law along `p_m`, while the shift
   is measure-theoretically mixing.  In particular
   `muhat(1+u^n)->0`.
4. It has no finite residue selector, no flat gcd-ideal selector, and no
   entropy-saturating iid syndrome row.
5. It lies outside standard summable-influence Gibbs uniqueness and outside
   `L^2`-Riesz regularity, yet it must avoid the nonmixing phases normally
   created by non-summable all-scale interactions.
6. Its entropy obeys (6.3) and has strict slack at every attained row bound;
   the slack may converge to zero, so an argument needs a rate-free global
   invariant rather than a sum of rowwise deficits.

No law with these properties is constructed here, and no contradiction is
deduced from this list alone.  This is unavoidable: after the homogeneous
least-order reduction, existence of such a mixing law is the counterexample
side of the original problem, while a proof that it forces a nonzero
two-point coefficient is the theorem side.

The concrete advance over the one-filter and finite-network audits is the
identification of two actual **common infinite measures** and their exact
failure modes:

```text
residue completion  -> muhat(1+u^(q ell))=theta^2,
flat PID completion -> muhat(1+u^L)=a.                (8.1)
```

Together with the clique bound (4.2), these show that projective consistency
does not erase the soft parity constraints and that the known endpointwise
repairs cannot be compactified into pairwise mixing.

## 9. Quantifier and sign audit

* The exact PID theorem applies to every finite `r>=2`, arbitrary Laurent
  signs of the exponents, and arbitrary compatible deterministic check
  signs.  Negative exponents are removed by a monomial normalization.
* The residue completion applies to every `r>=3` on the complement-of-one-
  residue tail with `q=r+1`; it realizes **all** integer translations and
  **all** tail indices in one measure.  A finite discarded prefix has no
  bearing on the asymptotic obstruction.
* Both signs of a small soft coefficient are allowed.  The forced pair
  coefficient in (3.9) is positive and independent of that sign.
* The flat ideal model allows positive plateau magnitude.  Compatible affine
  atoms encode selected negative signs; a constant negative plateau on every
  nonzero ideal character violates positive definiteness.
* `rho=+/-1` as a limit is only asymptotically exact.  Literal exactness is
  Theorem 2.1; the moving limit gives only zero entropy without a controlled
  quotient or Bezout certificate.
* Coordinate-pair mixing is weaker than mixing of the shift.  Equations
  (3.9) and (5.5) already violate the weaker necessary condition, so no
  ambiguity about the notion of mixing affects those exclusions.

## 10. Status

Literal exact parity, flat ideal closure, the global residue-selector
completion, simultaneous endpoint correction within that architecture,
entropy saturation, high-temperature Gibbs completion, and regular `L^2`
Riesz completion are settled as above.  The remaining unrestricted soft
problem is one common singular stationary measure with non-summable
cross-scale compatibility and no surviving phase.  Producing or excluding
that measure is equivalent-strength work, not a consequence of the
one-filter pressure calculation or of separate finite-network couplings.
