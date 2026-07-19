# R-093: finite-kernel cellular decoders, stabilizer gauges, and moving inverses

## 0. Scope and conclusion

Let `A` be a finite abelian group, let

```text
Omega=A^Z,                 (sigma x)_n=x_(n+1),
```

and let `Phi:Omega->Omega'` be a Borel group homomorphism commuting with
the shifts.  Throughout Sections 1--3 its kernel `K` is finite.  The main
point of this round is that the finite ambiguity of `Phi` can be classified
completely for an arbitrary mixing stationary law `mu`; no full support,
Markov, Gibbs, entropy, or algebraic-Haar hypothesis is needed.

The classification is stronger than the naive assertion that a
finite-to-one factor has finite conditional measures.  Put

```text
tau_k x=x+k,
H={k in K:(tau_k)_*mu=mu}.
```

Then distinct `H`-cosets of translates of `mu` are mutually singular, and
the conditional law of `x` given `Phi x` is Haar measure on one translate
of `H`.  Consequently `Phi x` recovers `x mod H` almost surely.  In
particular, if `H=0`, a globally finite-to-one cellular map is one-to-one on
a `mu`-conull Borel set, although its measurable inverse can be completely
nonlocal.

There is an exact cocycle normal form.  On its conull support the source is

```text
(y,h) |-> (sigma y, alpha h+c(y)),   h in H,          (0.1)
```

over the output law, where `alpha=sigma|H`.  A nontrivial `H` does **not**
give an autonomous compact factor: mixing forces the cocycle not to be
gauge-equivalent to a constant finite permutation.  The derivative of a
two-state mixing Markov chain realizes this distinction exactly, with
nonzero output Fourier bias.

For scalar Laurent maps over a finite field, finite and countable joint
families reduce algebraically to their gcd.  Tail gcds can nevertheless
have unbounded span.  A biased Bernoulli process and the Frobenius filters

```text
p_m=(1+u+u^2)^(2^m)=1+u^(2^m)+u^(2^(m+1))            (0.2)
```

give the strongest adverse test: every tail map has a proper, rapidly
growing finite kernel, every one of those maps is nevertheless invertible
almost surely under the *same* mixing law, all inverse decoders are exactly
compatible, and all displayed Fourier coefficients are nonzero with either
sign.  There is no Laurent Bezout certificate for the singleton in any
tail, and fixed-radius decoders retain a positive error.  Thus stabilizer
compatibility or almost-sure inversion alone supplies neither a compact
factor nor a bounded algebraic/local decoder.

This branch therefore closes the finite-kernel disintegration question but
does not lower correlation order.  The missing assertion would have to use
the centered proper-subrow information of an actual least-order witness,
not merely finite-kernel origin, simultaneous bias, or compatible inverse
decoders.

## 1. Translate dichotomy

We first record the precise hypothesis behind the classification.  Total
ergodicity is enough; mixing is more than enough.

### Theorem 1.1 (finite-kernel translate dichotomy)

Let `mu` be a `sigma`-invariant Borel probability on `Omega` such that every
positive power of `sigma` is ergodic.  Let `K<Omega` be a finite
`sigma`-invariant subgroup.  For `k in K` put `mu_k=(tau_k)_*mu` and

```text
H={k in K:mu_k=mu}.                                  (1.1)
```

Then:

1. `H` is a `sigma`-invariant subgroup of `K`;
2. `mu_k=mu_l` exactly when `k-l in H`;
3. otherwise `mu_k` and `mu_l` are mutually singular.

#### Proof

Because `K` is finite, the automorphism `alpha=sigma|K` has finite order;
fix `L` with `alpha^L=id`.  Translation by every `k in K` commutes with
`sigma^L`.  Both `mu` and `mu_k` are therefore ergodic invariant measures
for `sigma^L`.  Two ergodic invariant probabilities for one Borel
transformation are either equal or mutually singular.  Hence `mu_k=mu` or
`mu_k perp mu`.

The equality stabilizer is plainly a subgroup.  It is `sigma`-invariant
because

```text
(tau_(sigma k))_*mu=sigma_* (tau_k)_*mu.
```

Finally, translating both `mu_k` and `mu_l` by `-l` reduces their comparison
to that of `mu_(k-l)` and `mu`.  This proves all three assertions.  QED.

The use of a power is essential to the proof: `tau_k mu` need not itself be
`sigma`-invariant when `sigma k!=k`.  Applying the usual distinct-ergodic-
measures lemma directly to `sigma` would be invalid.  Mixing supplies
ergodicity of `sigma^L` and repairs exactly this point.

## 2. Exact disintegration and almost-sure inversion

Let `Phi:Omega->Y` commute with the shift, have finite kernel `K`, and put
`nu=Phi_*mu`.  We restrict `Y` to the Borel image carrying `nu`.  Fibers are
the finite cosets `x+K`.

### Theorem 2.1 (one Haar stabilizer coset in every conditional fiber)

Under the hypotheses of Theorem 1.1, let

```text
mu=int mu_y nu(dy)                                   (2.1)
```

be the disintegration over `Phi`.  There is a measurable map

```text
D:Y->Omega/H                                         (2.2)
```

such that, for `nu`-almost every `y`,

```text
mu_y=(1/|H|) sum_(h in H) delta_(x_y+h),
D(y)=x_y+H.                                          (2.3)
```

Moreover

```text
D(Phi x)=x+H                 for mu-a.e. x,
D(sigma y)=sigma D(y)        for nu-a.e. y.           (2.4)
```

Thus the factor `Phi x` is measure-theoretically isomorphic to the quotient
source `x mod H`.  If `H={0}`, `Phi` restricts to a Borel bijection between
conull sets and has a shift-equivariant measurable inverse.

#### Proof

For `k in K`, the conditional measures of `mu_k` over the same base `nu`
are `tau_k mu_y`, since `Phi tau_k=Phi`.  If `k in H`, uniqueness of
disintegration gives

```text
tau_k mu_y=mu_y                                      (2.5)
```

almost everywhere.  If `k notin H`, Theorem 1.1 gives `mu_k perp mu`.
Choose a Borel set of full `mu`-measure and zero `mu_k`-measure and
disintegrate its two integrals.  It follows that

```text
tau_k mu_y perp mu_y                                 (2.6)
```

for almost every `y`.  Since `K` is finite, one common conull set works for
all `k`.

Fix such a fiber and let `S_y` be the (finite) atomic support of `mu_y`.
Equation (2.5) makes its weights constant on every `H`-orbit.  If two
support points `a,b` lay in different `H`-cosets, then `k=b-a` would not
belong to `H`, while

```text
b in S_y intersect (S_y+k),
```

contradicting (2.6).  Hence `S_y` is contained in one `H`-coset.  Its
`H`-invariance makes it the whole coset with equal weight, proving (2.3).

Pushing the probability kernel `mu_y` to `Omega/H` gives a point mass.
Standard measurability of probability kernels on a standard Borel space
therefore gives its atom `D(y)` measurably.  Formula `D(Phi x)=x+H` follows
from (2.1)--(2.3).  Equivariance of disintegration,

```text
mu_(sigma y)=sigma_*mu_y,
```

gives the second identity in (2.4).  If `H=0`, the first identity is an
almost-sure inverse; deleting the null sets from source and target makes it
a Borel isomorphism.  QED.

### 2.2 The exact finite cocycle

The preceding proof also identifies the only possible finite memory.  Take
a Borel section `s:Y->Omega` of `Phi`.  It exists because the fibers are
finite.  Define

```text
c_0(y)=sigma s(y)-s(sigma y) in K.                   (2.7)
```

Write the conditional support in (2.3) as

```text
s(y)+b(y)+H,
```

where `b(y)+H` is a measurable element of `K/H`.  Equivariance gives the
exact quotient graph equation

```text
b(sigma y)+H=c_0(y)+alpha b(y)+H,                    (2.8)
```

with `alpha=sigma|K`.  Choose a measurable lift `b(y) in K` and put

```text
c(y)=c_0(y)+alpha b(y)-b(sigma y) in H.              (2.9)
```

The map

```text
(y,h) |-> s(y)+b(y)+h                                (2.10)
```

is then a measure isomorphism from `nu tensor Haar_H` onto `mu`, and the
shift becomes exactly

```text
(y,h) |-> (sigma y,c(y)+alpha h).                    (2.11)
```

This is not a claim that the fiber is an autonomous finite factor.  If a
gauge change `h'=h+a(y)` made (2.11) equal

```text
h' |-> alpha h'+c_*                                  (2.12)
```

with constant `c_*`, projection to `h'` would be a nontrivial finite
invertible factor whenever `H!=0`.  No nontrivial finite invertible system
is mixing.  Therefore a mixing source with `H!=0` forces genuinely
base-dependent finite cocycle memory.  Relative compactness over the output
is not an absolute compact factor.

### 2.3 Fourier coefficients of the output cannot see `H`

There is a useful exact dual description.  Let `Gamma` be the group of
finite-coordinate characters of `Omega`.  Translation gives

```text
widehat((tau_k)_*mu)(gamma)=gamma(k) widehat(mu)(gamma).
```

Since cylinder characters determine Borel probabilities on the compact
zero-dimensional group,

```text
H=K intersect intersection_(widehat(mu)(gamma)!=0) ker gamma.   (2.13)
```

Every character pulled back from the output has the form `eta o Phi` and is
identically one on `K`.  Consequently an arbitrarily large, even
translation-wide, collection of nonzero **output** Fourier coefficients
places no restriction at all on the stabilizer `H`: all of those
characters already annihilate the whole kernel.  Information about `H`
can only come from source characters outside the pullback output algebra.
This is why top-filter bias cannot by itself improve Theorem 2.1.

## 3. A mixing finite-group extension with biased output

The elementary derivative model tests every assertion above and blocks the
common incorrect inference `H!=0 => compact factor`.

Let `A=F_2`, `Phi=Phi_(1+u)`, and choose

```text
0<theta<1,       theta!=1/2.
```

Take iid bits `Y_n` with `P(Y_n=1)=theta`, an independent uniform bit `h`,
and reconstruct the unique bilateral sequence `X` from

```text
X_0=h,                 X_(n+1)=X_n+Y_n.              (3.1)
```

Under the shift the coordinates `(Y,h)` evolve as

```text
(Y,h) |-> (sigma Y,h+Y_0).                           (3.2)
```

The `X`-law is the stationary symmetric two-state Markov chain with
transition matrix

```text
[1-theta   theta  ]
[theta     1-theta].                                 (3.3)
```

It is strongly mixing because the matrix is primitive.  The kernel of
`Phi_(1+u)` consists of the two constant sequences, and global complement
preserves the Markov law, so `H=K`.  Nevertheless the output is iid and

```text
E (-1)^(Phi_(1+u)X)_0=1-2theta !=0.                  (3.4)
```

Both signs occur by taking `theta<1/2` or `theta>1/2`.  The cocycle in
(3.2) is exactly (2.11); it cannot be gauged to a constant because the
source is mixing.  This model has a nontrivial finite relative fiber, a
biased cellular output, and no nontrivial compact factor.

There is also a one-law infinite-span version.  For the same Markov chain,

```text
E (-1)^(X_0+X_N)=(1-2theta)^N !=0.                   (3.5)
```

For `p_N=1+u^N`, the kernel is the group of `N`-periodic bit sequences.  A
periodic translation preserves the law exactly when it is constant: in
increment coordinates a nonconstant periodic translation flips a positive
density of iid biased increments, producing a mutually singular product
law.  Hence every `H_(p_N)` is the same two-element constant subgroup.  The
coefficients (3.5) decay, as twofold mixing requires, but they show that
nonzero bias and compatible nontrivial stabilizers do not make the finite
fiber autonomous.  Negative `N` is handled by stationarity, and a negative
`1-2theta` gives the expected parity of signs.

## 4. Laurent families and their exact gcd content

Now specialize to `Omega=F_q^Z` and

```text
p=sum_(j=a)^b p_j u^j in F_q[u,u^(-1)],
(Phi_p x)_n=sum_j p_j x_(n+j).                        (4.1)
```

For every nonzero `p`, delete zero endpoint coefficients and multiply by a
monomial.  The resulting recurrence has nonzero first and last coefficient;
its kernel has exactly `q^(b-a)` elements.  Initial data on `b-a`
consecutive sites determine the sequence in both directions.  Thus
Theorems 1.1 and 2.1 apply to every nonzero scalar Laurent filter.  For a
general finite abelian alphabet or a matrix cellular map, finiteness of the
kernel must be checked separately and is not silently assumed.

### Theorem 4.1 (joint maps are one gcd map)

For nonzero `p_1,...,p_s`, let `d=gcd(p_1,...,p_s)`.  Then

```text
intersection_i ker Phi_(p_i)=ker Phi_d.              (4.2)
```

Moreover, if `p_i=dq_i` and `d=sum_i a_i p_i`, then the joint output and
`Z=Phi_d X` determine each other by the fixed cellular formulas

```text
Z=sum_i Phi_(a_i)Y^i,       Y^i=Phi_(q_i)Z.           (4.3)
```

For a countable family the same conclusion holds, and `d` and a Bezout
representation are already attained by a finite subfamily.

#### Proof

The inclusion `ker Phi_d` into the left side follows from `p_i=dq_i`; the
reverse inclusion follows from the Bezout identity.  The same two identities
give (4.3).  Finally, the Laurent polynomial ring over a field is a
Noetherian PID, so the ideal of a countable family is generated by one gcd
belonging to the ideal of a finite subfamily.  QED.

Let

```text
G_mu={periodic k:(tau_k)_*mu=mu}.                    (4.4)
```

For the joint family in Theorem 4.1 its conditional ambiguity is therefore
exactly

```text
H_d=G_mu intersect ker Phi_d.                        (4.5)
```

The whole compatible output array recovers `X mod H_d`; it does not create
several independent finite secrets.

### 4.2 Tail gcds and compatible decoders

For an infinite sequence define

```text
(d_M)=(p_m:m>=M).                                    (4.6)
```

Then `d_M` divides `d_(M+1)`.  Write

```text
d_(M+1)=d_M e_M,       Z_M=Phi_(d_M)X.               (4.7)
```

The tail outputs are equivalent to `Z_M`.  Put

```text
H_M=G_mu intersect ker Phi_(d_M).
```

Then `H_M subset H_(M+1)`, and Theorem 2.1 supplies decoders

```text
D_M:Z_M -> Omega/H_M.
```

If `Q_M:Omega/H_M->Omega/H_(M+1)` is the quotient map, the compatibility is
the exact almost-sure identity

```text
D_(M+1)(Phi_(e_M)z)=Q_M D_M(z)                       (4.8)
```

for `Z_M`-almost every `z`.  Formula (4.8) is all the formal compatibility
available from finite kernels.  It contains no bound on the spans of
`d_M`, no locality modulus for `D_M`, and no assertion that the finite
cocycles are autonomous.

### 4.3 The strongest fixed decoder supplied by growing stabilizers

There is one useful infinite-family consequence, but it stops precisely at
a moving decoder.  Let

```text
G=closure(union_M H_M) < Omega.                      (4.9)
```

Because the `H_M` increase, `mu` is invariant under their union.  Continuity
of translation on continuous cylinder functions makes it invariant under
the closure `G`.  If `G=Omega`, `mu` is Haar measure and every nontrivial
Fourier coefficient is zero.  Hence the existence of even one nonzero
filter coefficient implies that `G` is proper.  Pontryagin duality then
gives a fixed nontrivial finite-coordinate character `gamma` annihilating
`G`.

This character descends through every quotient `Omega/H_M`.  Consequently
there are measurable functions `f_M` on the `M`-tail output such that

```text
gamma(X)=f_M(Z_M)                 mu-a.s. for every M. (4.10)
```

Thus compatible stabilizers do supply a *fixed target observable* decoded
from every tail.  They do not supply a fixed decoder or a compact target:
the decoder `f_M` changes with `M`, and the shift orbit of a nonzero
finite-support character is infinite.  Its generated factor can itself be
mixing.  Section 5 realizes the extreme case `H_M=0`, where one may take
`gamma(X)=(-1)^(X_0)` and every tail decodes it exactly, while no bounded
output window approximates the decoders.

## 5. Frobenius stress test: exact inverses with no Bezout unit

Let `q=2`, fix

```text
d=1+u+u^2,           p_m=d^(2^m)
                    =1+u^(2^m)+u^(2^(m+1)),          (5.1)
```

and let `mu_theta` be the iid bit law with

```text
P(X_n=1)=theta,       0<theta<1, theta!=1/2,
rho=1-2theta.
```

This is one Bernoulli mixing law for the entire family.  Independence gives

```text
E chi_(p_m)(X)=rho^3 !=0                             (5.2)
```

for every `m`; its sign is positive or negative with the sign of `rho`.
All three sites in (5.1) are pairwise separated as `m->infinity`.

Every nonzero element of `ker Phi_(p_m)` is periodic and changes at least
one residue class.  Translation by it changes Bernoulli(`theta`) into
Bernoulli(`1-theta`) on a positive-density periodic set.  Empirical
frequencies on a changed residue class distinguish the two measures, so
the translates are singular.  Thus

```text
H_m={0}.                                              (5.3)
```

Theorem 2.1 gives an exact measurable inverse

```text
D_m(Phi_(p_m)X)=X                 mu_theta-a.s.       (5.4)
```

For `m>=M`, `p_m` is a power of `p_M`, and

```text
d_M=p_M,                 p_(m+1)=p_m^2.              (5.5)
```

Consequently the inverses obey the strongest possible compatibility,

```text
D_(m+1)(Phi_(p_m)y)=D_m(y)                           (5.6)
```

for the `Phi_(p_m)mu_theta`-law.  Yet the tail ideal is the proper ideal
`(p_M)`.  Therefore

```text
1 notin (p_m:m>=M)                                   (5.7)
```

for every `M`: there is no Laurent Bezout recovery of the source singleton,
with bounded complexity or even with unbounded finite complexity.

The measurable inverses are genuinely nonlocal.  To make this quantitative,
write `N=2^m` and

```text
Y_j=X_j+X_(j+N)+X_(j+2N).                            (5.8)
```

Fix a radius `R` and take `N>2R`.  The source triples occurring in
`Y_[-R,R]` are disjoint, and only `Y_0` contains `X_0`.  Hence the best
estimator of `X_0` from that whole output block has the same error as the
best estimator from `Y_0`.  If

```text
q_0=P(X_N+X_(2N)=1)=2theta(1-theta),
```

its Bayes error is

```text
delta_theta=
 min((1-theta)(1-q_0),theta q_0)
 +min((1-theta)q_0,theta(1-q_0)) >0.                 (5.9)
```

Thus no fixed-radius measurable decoder approximates the exact inverses in
(5.4), uniformly or even along this family.

Finally, a Bernoulli shift has no nontrivial compact/Kronecker factor.  So
(5.2)--(5.6) give one fixed mixing process with simultaneous signed biases,
tail-by-tail exact inverse compatibility, and no compact consequence.  The
proper subchecks here have means `rho` or `rho^2`, not zero.  This example
is therefore an adversary to a finite-kernel or decoder-only lemma, not a
counterexample to multiple mixing and not an adversary to a lemma that
genuinely uses all proper-subrow centering.

## 6. Relative entropy, relative tails, and prefix versus tail kernels

The finite-fiber classification makes the relative-entropy warning exact.
For `Y=Phi X`, Theorem 2.1 gives

```text
h_sigma(X|Y)=0,                         (relative KS rate)
H(mu_Y)=log |H| almost surely.          (one whole-fiber choice)       (6.1)
```

Thus zero relative entropy rate does not imply almost-sure invertibility.
It only says that the finite phase costs `O(1)` bits rather than a positive
number of bits per time.  The derivative Markov model in Section 3 has
`|H|=2`, so it has one full bit of conditional ambiguity and zero relative
KS entropy simultaneously.

There is an equally sharp relative-tail statement.  If a scalar Laurent
filter `p` has normalized span `d`, recurrence from an output process and
any `d` consecutive input symbols recovers the whole input.  Consequently,
for every integer `N`,

```text
sigma(Phi_pX) join sigma(X_n:n>=N)=sigma(X),
sigma(Phi_pX) join sigma(X_n:n<=N)=sigma(X).            (6.2)
```

Both relative one-sided tails are therefore the whole extension.  Absolute
mixing or triviality of an absolute Kolmogorov tail does not remove this
relative finite phase.

### Relative self-joining

In the relatively independent square over `Y`, write

```text
X=x_Y+h,       X'=x_Y+h',        h,h' iid Haar_H.
```

Then

```text
Delta=X'-X=h'-h                                         (6.3)
```

is Haar on `H` and evolves by the finite permutation `alpha=sigma|H`.
Hence a nontrivial ambiguity gives a finite periodic factor of the
**relative self-joining**.  This does not descend to an autonomous factor
of either coordinate.  Producing a nonzero two-point coefficient for the
original system would require a measurable, shift-compatible choice of
relative phase; the base-driven Mackey cocycle is exactly the obstruction.

### Prefix gcd and tail gcd are opposite constructions

For the prefix family put

```text
g_M=gcd(p_1,...,p_M).                                   (6.4)
```

Then `g_(M+1)` divides `g_M`.  The degrees cannot decrease indefinitely,
and equal-degree divisibility gives associates, so `g_M` stabilizes after
finitely many steps.  This is also immediate from Noetherianity.  Thus the
whole countable syndrome family is already equivalent to one finite prefix.
If its stabilized gcd is a unit, a finite Bezout formula recovers `X`
everywhere.  If it is nonunit, the topological ambiguity is `ker Phi_g`,
while the actual measure-theoretic ambiguity is only
`G_mu intersect ker Phi_g`; it can still be trivial by symmetry breaking.

Tail gcds behave in the reverse direction.  With `d_M` as in (4.6),
`d_M|d_(M+1)` and their spans can diverge.  If
`d_(M+1)=d_Me_M`, restriction gives a surjective homomorphism

```text
beta_M:ker Phi_(d_(M+1)) -> ker Phi_(d_M),
beta_M(k)=Phi_(e_M)k.                                  (6.5)
```

Surjectivity follows by lifting an arbitrary point of `ker Phi_(d_M)`
through the onto map `Phi_(e_M)`.  Therefore

```text
inverse_limit_M (ker Phi_(d_M),beta_M)                 (6.6)
```

is a genuine profinite phase space.  It parametrizes coherent periodic
phases at all tail resolutions, but is only a pro-relative object until one
proves that the conditional supports and Mackey cocycles realize it.  It is
not automatically an absolute compact factor of `X`.

For the Frobenius chain of Section 5, `d_M=p_M` and the kernel sizes grow as

```text
|ker Phi_(p_M)|=2^(2^M deg d).                          (6.7)
```

For the derivative Frobenius chain `p_M=1+u^(2^M)`, these are the groups of
`2^M`-periodic sequences and (6.5) is the derivative at lag `2^M`.
The prefix gcd is nevertheless the first fixed filter.  Confusing the
stabilized prefix ambiguity with the diverging far-tail ambiguity is the
precise gcd quantifier error.

### Symmetric derivatives and mixing profinite skew extensions

Let `C` be global sign complementation.  For an ergodic sign law `mu`, the
derivative `Phi_(1+u)` has the following dichotomy:

```text
C_*mu=mu     => conditional degree 2 with uniform fibers,
C_*mu!=mu    => Phi_(1+u) is one-to-one mu-a.e.          (6.8)
```

Indeed distinct ergodic laws `mu` and `C_*mu` are singular, while the only
two topological preimages differ by `C`.  Thus a complement-symmetric
mixing zero-entropy source keeps the full derivative bit; a nonsymmetric
ergodic source measurably selects one branch.  Neither conclusion follows
from zero relative entropy.  Mixing zero-entropy finite skew products

```text
(y,h) -> (Sy,h+c(y)),        h in a finite group,       (6.9)
```

give the general version whenever the cocycle is mixing: the base and total
system have the same zero entropy, the conditional fiber is Haar and
nontrivial, and there is no absolute finite factor.  Coherent inverse
limits of such extensions can retain a nontrivial profinite Haar fiber.  If
every finite quotient skew product is mixing, the inverse limit is mixing
because finite-level cylinder functions are dense; its entropy is still
that of the zero-entropy base.  This abstract Mackey model shows that
mixing and zero entropy do not kill profinite *relative* ambiguity.  A
cellular/off-diagonal proof would need an additional origin property to
turn that relative fiber into an autonomous compact factor.

## 7. Stationary polymatroid and non-Shannon audit

Fix finitely many filters and finitely many translated time blocks.  For
each subset `I` of the resulting variables, put

```text
r(I)=H((Phi_(p_i)X)_(W_i):i in I).                     (7.1)
```

This is an ordinary entropic polymatroid.  It obeys every Shannon and every
non-Shannon information inequality, with the exact cellular syzygies
appearing only as deterministic-dependence equalities.  The finite-kernel
phase models above are genuine probability models, so they pass all such
inequalities while retaining their hidden phase.

At entropy-rate scale the test becomes completely degenerate for the
zero-entropy source in the question.  Every nonempty finite syndrome tuple
is a finite-to-one factor of `X` and has rate

```text
h((Phi_(p_i)X)_(i in I))=h(X)=0.                       (7.2)
```

Thus the stationary entropy-rate polymatroid is identically zero; all
balanced Shannon, Ingleton, Zhang--Yeung, and other non-Shannon inequalities
read `0>=0`.  The hidden Haar phase contributes at most `log|H|` to a
finite block, an `O(1)` term which vanishes after division by block length
but can still prevent measurable inversion.

For fixed filters, finite-block recovery gives an exact boundary ledger of
the form

```text
0<=H(X on an enlarged block)-H(the joint syndrome block)
  <=(deg gcd) log q+O(1).                               (7.3)
```

Linear-Haar inputs make these block polymatroids representable linear-rank
functions, satisfying even the extra linear inequalities while their
finite kernel remains nontrivial.  General finite skew extensions give
nonlinear entropic examples with the same conclusion.  When the tail gcd
span diverges, the right side of (7.3) is not uniform.  Applying a stronger
finite-variable inequality at each stage therefore controls only a moving
boundary term; it cannot force a fixed decoder, compact factor, or remote
two-point coefficient.

A successful entropy inequality would have to couple an unbounded family
of exact translated blocks with a uniform boundary normalization and then
use the proper-subrow zero constraints.  No universal stationary
polymatroid or known non-Shannon inequality supplies that moving-family
uniformity.

## 8. What the classification does and does not prove

The valid implications are now exact.

1. A finite cellular kernel plus mixing forces conditional fibers to be one
   uniform stabilizer coset.
2. Trivial stabilizer forces almost-sure inversion, but not a continuous,
   local, bounded-radius, or bounded-complexity inverse.
3. A nontrivial stabilizer gives a finite **relative** group extension with
   a base-driven cocycle.  It need not give any absolute compact factor.
4. A joint Laurent family contains algebraically only its gcd output.  A
   countable family is already determined by a finite subfamily, but tail
   gcds can move to unbounded span.
5. Compatible almost-sure decoders do not force a unit Bezout certificate;
   the Frobenius family has exact compatible decoders while every tail ideal
   remains proper.

For a least failed mixing order, a nonzero top Fourier coefficient is
accompanied by vanishing coefficients for every proper subrow.  Neither
Theorem 2.1 nor the gcd identities use that extra condition.  To turn this
branch into order reduction one would have to prove, from that top-only
condition and the off-diagonal origin, at least one of the following:

```text
the tail gcds have a fixed bounded proper boundary;
the measurable inverses have a fixed local/compact component;
the finite cocycles have an autonomous nontrivial quotient.
```

Each conclusion is false under finite-kernel consistency and nonzero bias
alone by Sections 3 and 5.  Establishing it from the full top-only witness
would be the new theorem-strength step, not a consequence of the
disintegration classification.

### Sign, time, and quantifier audit

Multiplying a Laurent filter by a monomial merely shifts its output and
does not change its kernel or any stationary coefficient.  Replacing `u`
by `u^(-1)` handles reflected/negative-time configurations.  The
Frobenius supports in (5.1) have all pairwise gaps tending to infinity and
both signs of the persistent coefficient are realized.  Every decoder
identity is an ordinary almost-sure identity for one fixed law, not a
Cesaro or subsequential assertion.  No step asserts that pairwise
independence implies joint independence, and the Bernoulli examples are
used only to falsify overstrong intermediate lemmas, never as candidate
failures of multiple mixing.
