# R-341 — All-depth spectral convolution absorption: singular Rajchman stresses, multiplicity, and the multiplicative gap

## 0. Question and verdict

R-336 proves that an equivariant measured full Latin operation on one
system gives, for every `n>=2`, an isometric Koopman intertwiner

```text
Delta_n:H_0 -> H_0^(tensor n),
Delta_n U=U^(tensor n) Delta_n,                            (0.1)
```

whose range lies in the top Hoeffding sector.  In particular, for a
probability representative `sigma` of the maximal spectral type of
`U|H_0`,

```text
sigma << sigma^(*n)              for every n>=2.           (0.2)
```

This note audits whether the simultaneous conditions (0.1)--(0.2) force
Lebesgue spectrum, positive entropy, or a multiplicity contradiction.

The answer at the purely harmonic and unitary-representation levels is
negative, sharply so.

1. The condition for every `n` is measure-class redundant: already
   `sigma << sigma*sigma` implies (0.2) for every `n`.
2. There exists a symmetric, continuous, purely singular Rajchman
   probability `sigma` on the circle such that

   ```text
   sigma equivalent sigma^(*n)       for every n>=2.       (0.3)
   ```

   The construction is an explicit countable-mixture consequence of
   Brown's singular infinitely-divisible Rajchman family.  Thus even
   convolution **equivalence** at every depth does not force a Lebesgue
   component.
3. For the simple unitary `M_z` on `L2(sigma)`, (0.3) gives compatible
   isometric intertwiners into every tensor power.  After adjoining a
   constant summand, the `n` coordinate copies and one top copy are
   automatically orthogonal.  Hence the simultaneous Hilbert geometry of
   R-336 adds no harmonic restriction beyond the square absorption.
4. The same `sigma` is the maximal type of an actual mixing zero-entropy
   Gaussian automorphism.  Its full Koopman representation has countable
   homogeneous multiplicity and absorbs all its tensor powers.  This is a
   dynamical stress for every argument using only spectrum and Hilbert
   intertwiners; it is not supplied with a Latin operation.
5. A uniform Radon--Nikodym bound along an unbounded sequence of convolution
   powers would force an absolutely continuous component, and a uniform
   bound in the direction `sigma <= C sigma^(*n)` would force `sigma` to be
   absolutely continuous.  The Latin isometry supplies no such uniform
   bound.  In the singular example the Radon--Nikodym densities necessarily
   escape every uniform bound.
6. Exact equality `sigma*sigma=sigma`, unlike equivalence, forces Haar
   measure by the idempotent-measure theorem.  R-336 supplies inclusion of
   representations, not equality of measures.

The remaining additional datum in R-336 is genuinely non-spectral:
`Delta_2` extends to a unital multiplication-preserving probability-algebra
embedding with two cancellation identities.  The spectral intertwiners
constructed here need not be positive or multiplicative.  No claim is made
that the Gaussian stress admits such an embedding.  Therefore the stress
blocks a spectral-only proof but does not refute a future theorem that uses
the full Latin probability-algebra structure.

---

## 1. Convolution bands and the redundancy of all depths

All measures in this note are finite Borel measures on the circle group
`T`, written multiplicatively.  If `alpha<<beta` and `gamma` is positive,
then

```text
alpha*gamma << beta*gamma.                               (1.1)
```

Indeed, convolution is the pushforward of the product measure under
multiplication, and `alpha tensor gamma << beta tensor gamma`.

### Lemma 1.1 (square absorption implies every finite depth)

If a probability measure `sigma` satisfies

```text
sigma << sigma^(*2),                                      (1.2)
```

then

```text
sigma^(*k) << sigma^(*(k+1))       for every k>=1,         (1.3)
sigma << sigma^(*n)                 for every n>=2.         (1.4)
```

If `sigma` and `sigma^(*2)` are equivalent, then `sigma` and
`sigma^(*n)` are equivalent for every `n>=2`.

#### Proof

Convolve (1.2) with `sigma^(*(k-1))` and use (1.1) to obtain (1.3).
Transitivity gives (1.4).  If both directions hold in (1.2), the same
argument in both directions gives equivalence at every step.  `square`

Thus the list of measure-class conditions in R-336 contains no increasing
harmonic strength as `n` grows.  Any additional strength must come from
compatibility or multiplication, not from the bare list of absolute
continuities.

---

## 2. A singular Rajchman measure equivalent to all convolution powers

We use one precise external harmonic-analysis theorem.

### Imported theorem 2.1 (Brown's singular Rajchman convolution family)

There is a family `(nu_t)_(t>0)` of symmetric probability measures on
`R` with the following properties.

```text
(a) nu_t is continuous and purely singular for every t>0;
(b) its characteristic function tends to zero as |xi|->infinity;
(c) nu_(s+t) is equivalent to nu_s*nu_t for every s,t>0.  (2.1)
```

Brown's construction in fact gives full support and a stronger mutual
singularity statement for different parameters, but those clauses are not
used below.  The exact source is G. Brown, *Singular infinitely divisible
distributions whose characteristic functions vanish at infinity*, Math.
Proc. Cambridge Philos. Soc. 82 (1977), 277--287.  Clauses (a)--(c), rather
than ordinary equality of a Levy semigroup, are the hypotheses imported.

Let

```text
p:R->T,                  p(x)=exp(2 pi i x),
mu_t=p_*nu_t.                                                (2.2)
```

Pushforward preserves equivalence and convolution, so

```text
mu_(s+t) equivalent mu_s*mu_t.                              (2.3)
```

Each `mu_t` is continuous.  It is singular with respect to Haar measure:
if `nu_t` is carried by a Lebesgue-null set `N_t`, then

```text
p(N_t)=union_(j in Z) p(N_t intersect [j,j+1))             (2.4)
```

is a countable union of Haar-null sets.  Finally,

```text
hat(mu_t)(k)=hat(nu_t)(k) ->0 as |k|->infinity,             (2.5)
```

so `mu_t` is Rajchman on `T`.

Enumerate the positive rationals as `(q_j)_(j>=1)`, choose positive weights
`a_j` with `sum_j a_j=1`, and define

```text
sigma=sum_(j>=1) a_j mu_(q_j).                              (2.6)
```

### Theorem 2.2 (singular all-power equivalence stress)

The probability `sigma` in (2.6) is symmetric, continuous, purely
singular, and Rajchman.  For every integer `n>=2`,

```text
sigma equivalent sigma^(*n).                               (2.7)
```

#### Proof

Symmetry and continuity pass to a countable convex combination.  Each
`mu_(q_j)` is carried by a Haar-null set; their countable union carries
`sigma`, proving singularity.  For the Rajchman property, given `epsilon`,
choose a finite set of indices carrying weight at least `1-epsilon`.
Equation (2.5) makes the Fourier coefficients of those finitely many
components uniformly small for large `|k|`, while the remaining tail is
bounded by `epsilon`.  Hence `hat(sigma)(k)->0`.

Expand `sigma^(*n)` as the countable positive mixture of

```text
mu_(q_(j_1))*...*mu_(q_(j_n)).                              (2.8)
```

Repeated use of (2.3) makes (2.8) equivalent to
`mu_(q_(j_1)+...+q_(j_n))`, which is one of the measure classes occurring
with positive weight in (2.6).  Thus every component of `sigma^(*n)` is
absolutely continuous with respect to `sigma`, and

```text
sigma^(*n) << sigma.                                       (2.9)
```

Conversely, for every positive rational `q`, the measure

```text
(mu_(q/n))^(*n)                                            (2.10)
```

occurs in the expansion of `sigma^(*n)` with positive coefficient and is
equivalent to `mu_q` by (2.3).  Hence every component of `sigma` is
absolutely continuous with respect to `sigma^(*n)`, proving the reverse
direction and (2.7).  `square`

The theorem is stronger than the spectral consequence of R-336 in three
ways: the measure is purely singular, it is Rajchman, and the relation is
equivalence rather than one-sided domination.

### Corollary 2.3 (mixed spectrum also survives)

Let `m` be Haar measure and let `0<a<1`.  Put

```text
sigma_a=a m+(1-a)sigma.                                   (2.11)
```

Then `sigma_a` has both nonzero Lebesgue and nonzero singular components,
is Rajchman, and

```text
sigma_a^(*n) equivalent sigma_a       for every n>=2.      (2.12)
```

#### Proof

Every convolution term containing at least one copy of `m` equals `m`, so

```text
sigma_a^(*n)=[1-(1-a)^n]m+(1-a)^n sigma^(*n).              (2.13)
```

Apply Theorem 2.2.  `square`

Thus the presence of a Lebesgue component together with convolution
absorption does not eliminate a singular component.

---

## 3. Representation-level absorption is exactly measure class plus multiplicity

Let

```text
U_sigma f(z)=z f(z)             on L2(sigma).               (3.1)
```

This is a simple unitary representation of `Z`.  Its `n`-fold tensor power
is multiplication by `z_1...z_n` on `L2(sigma^(tensor n))` and has maximal
type `sigma^(*n)`.

Disintegrate product measure over the multiplication map

```text
pi_n:T^n->T,
sigma^(tensor n)=integral_T kappa_z d sigma^(*n)(z).        (3.2)
```

The tensor representation becomes the direct integral of the nonzero
Hilbert fibers `L2(kappa_z)`.  If `sigma<<sigma^(*n)`, choose a measurable
unit vector `e_z in L2(kappa_z)` and put

```text
r_n=d sigma/d sigma^(*n),
(J_n f)_z=sqrt(r_n(z)) f(z)e_z.                            (3.3)
```

Then

```text
J_n:L2(sigma)->L2(sigma)^(tensor n)                        (3.4)
```

is an isometry and `J_nU_sigma=U_sigma^(tensor n)J_n`.

### Proposition 3.1 (simple representation stress)

For the singular Rajchman `sigma` of Theorem 2.2, the simple unitary
`U_sigma` embeds isometrically into every tensor power.  The embeddings can
be chosen compatibly from one square embedding:

```text
J_2:H->H tensor H,
J_(n+1)=(J_n tensor I_H)J_2.                              (3.5)
```

After adjoining the trivial representation, the `n` coordinate copies of
`H` and the range of `J_n` in

```text
(C direct_sum H)^(tensor n)                               (3.6)
```

are mutually orthogonal invariant copies of `U_sigma`.

#### Proof

Theorem 2.2 and (3.2)--(3.4) give `J_2`.  Tensoring an isometry with the
identity and composing preserves both isometry and intertwining, proving
(3.5).  The coordinate copies lie in the `n` distinct degree-one Hoeffding
summands of (3.6), while `J_nH` lies in the degree-`n` summand `H^(tensor
n)`.  These summands are orthogonal.  `square`

This reproduces all simultaneous orthogonal-copy statements extracted in
R-336 at the Hilbert level.  In particular, all-depth compatibility is not
a new representation-theoretic obstruction once a square embedding
exists.

### General multiplicity statement

If a unitary `U` has direct-integral multiplicity `m_U(z)` over maximal
type `sigma`, then an intertwiner into the top tensor sector requires and,
at the representation level, is characterized by

```text
sigma << sigma^(*n),
m_U(z)<=m_(U^(tensor n))(z)       for sigma-a.e. z.         (3.7)
```

R-336 supplies (3.7); it does not supply an upper bound on either
multiplicity.  Finite or even simple multiplicity of `U` alone is
compatible with (3.7), as Proposition 3.1 shows.

For the full augmented tensor power, R-336's `n` coordinate copies and one
top copy imply the exact lower bound

```text
m_((1 direct_sum U)^(tensor n))(z)>=(n+1)m_U(z)            (3.8)
```

on the `sigma`-band.  Hence a uniform finite upper bound for these power
multiplicities on one common positive `sigma`-band would exclude a Latin
shear.  Such a uniform bound is a separate hypothesis.  A finite bound for
the base multiplicity, without bounds for its Cartesian powers, does not
close the endpoint.

---

## 4. An actual mixing zero-entropy Gaussian stress

The measure `sigma` in Theorem 2.2 is symmetric and continuous, so it is a
valid first-chaos spectral measure for a stationary real Gaussian system.
Let `G_sigma` denote the associated Gaussian automorphism.

### Theorem 4.1 (dynamical spectral stress)

The automorphism `G_sigma` is mixing and has Kolmogorov--Sinai entropy zero.
Its Koopman representation on `L2_0` has purely singular Rajchman maximal
type equivalent to `sigma`, homogeneous countably infinite multiplicity,
and is unitarily embeddable into each of its tensor powers.

#### Proof

For a Gaussian automorphism, Rajchman decay of the first-chaos spectral
measure is equivalent to mixing.  Its complexified centered Koopman space
has the symmetric Fock decomposition

```text
direct_sum_(k>=1) H_sigma^(symmetric tensor k),            (4.1)
```

and the maximal type of the `k`th chaos is `sigma^(*k)`.
By Theorem 2.2 every one of these types is equivalent to the same singular
Rajchman type `sigma`.  The countable direct sum therefore has homogeneous
countably infinite multiplicity on that type.  The standard Gaussian
entropy theorem says that a Gaussian automorphism with singular
first-chaos spectral measure has entropy zero.  Finally a homogeneous
countably infinite representation of type `sigma` embeds into every tensor
power because the latter has equivalent type and countably infinite
multiplicity.  `square`

This is an actual standard mixing zero-entropy probability system, not
merely an abstract unitary.  It verifies every conclusion that can be
phrased only in terms of maximal spectral measure class, tensor
absorption, and available Hilbert multiplicity.  It is **not** asserted to
carry a full Latin operation or a multiplication-preserving `Delta_2`.

---

## 5. What uniform Radon--Nikodym control would force

Let `lambda` be Haar probability on `T` and let `tau` be a Rajchman
probability.  For every nonzero integer `k`,

```text
|hat(tau)(k)|<1.                                         (5.1)
```

Indeed equality would make the character `z^k` constant `tau`-almost
surely, and then the Fourier coefficients at all multiples of `k` would
have modulus one, contradicting the Rajchman property.  Hence

```text
tau^(*n) -> lambda             weakly as n->infinity,      (5.2)
```

by convergence of Fourier coefficients and density of trigonometric
polynomials.

### Theorem 5.1 (uniform domination forces a Haar component)

Let `n_j->infinity`.

1. If there is one finite `C` such that

   ```text
   tau <= C tau^(*n_j)             for every j,             (5.3)
   ```

   then

   ```text
   tau <= C lambda.                                        (5.4)
   ```

   In particular `tau` is absolutely continuous with an essentially
   bounded density.

2. If

   ```text
   tau^(*n_j) <= C tau             for every j,             (5.5)
   ```

   then

   ```text
   lambda <= C tau.                                        (5.6)
   ```

   In particular `tau` cannot be purely singular.  Writing
   `tau=f lambda+tau_s`, one has `f>=1/C` `lambda`-almost everywhere
   (equivalently, after discarding a `lambda`-null carrier of `tau_s`).

3. If both inequalities hold uniformly, then `tau` is equivalent to Haar
   and has a density bounded above and below by positive constants.

#### Proof

For every nonnegative continuous `f`, (5.3) and weak convergence (5.2)
give

```text
integral f d tau <=C lim_j integral f d tau^(*n_j)
                  =C integral f d lambda.                 (5.7)
```

The Riesz representation theorem extends this from continuous tests to
the measure inequality (5.4).  The same argument applied to (5.5) gives
(5.6).  The stated Lebesgue-decomposition consequences are immediate.
`square`

For the singular measure in Theorem 2.2, every derivative

```text
d sigma/d sigma^(*n),       d sigma^(*n)/d sigma           (5.8)
```

exists, but Theorem 5.1 proves that neither family can remain essentially
bounded along an unbounded sequence of `n`.  Equivalence without uniform
control permits the entire singular mass to persist with densities that
escape.

### Why R-336 gives no uniform density

Formula (3.3) is an isometry for an arbitrary Radon--Nikodym derivative:

```text
||J_n f||^2
 =integral |f|^2 r_n d sigma^(*n)
 =integral |f|^2 d sigma.                                 (5.9)
```

The operator norm is one even when `r_n` is unbounded.  Moreover maximal
spectral type is only a measure class.  Reweighting a representative by a
strictly positive density leaves the unitary representation unchanged but
changes literal Radon--Nikodym ratios against its convolution powers.
Thus no uniform version of (5.3) is encoded by the isometric inclusion.

The spatial fact that a Latin `Delta_n` is an `L_infinity` contraction does
not repair this: its `L_infinity` norm concerns pointwise values on the
probability space, while (5.8) concerns densities in the spectral direct
integral.  No inequality connecting those two norms has been proved.

---

## 6. Uniform equivalence still does not mean Haar equality

Theorem 5.1 forces Haar **measure class** under two-sided uniform bounds,
not the Haar probability itself.  This distinction is sharp.

For `0<epsilon<1`, let

```text
d tau_epsilon/d lambda(theta)=1+epsilon cos(theta).        (6.1)
```

Its `n`th convolution power has density

```text
1+2(epsilon/2)^n cos(theta).                               (6.2)
```

All these densities are bounded above by `1+epsilon` and below by
`1-epsilon`, uniformly in `n`.  Therefore all convolution powers are
uniformly two-sided comparable, but `tau_epsilon` is not Haar when
`epsilon!=0`.

Exact convolution equality is different.

### Proposition 6.1 (exact equality closes)

If a Rajchman probability `tau` satisfies

```text
tau^(*n)=tau                                                (6.3)
```

for one integer `n>=2`, then `tau=lambda`.

#### Proof

For each Fourier coefficient `a_k=hat(tau)(k)`, (6.3) gives

```text
a_k^n=a_k.                                                 (6.4)
```

If `a_k!=0`, then `|a_k|=1`.  For nonzero `k` this would make `z^k`
constant almost surely and violate Rajchman decay along the multiples of
`k`.  Hence `a_k=0` for every nonzero `k`, which characterizes Haar
measure.  `square`

For `n=2`, this is also the compact-group idempotent-measure theorem.  The
Latin spectral embedding never asserts (6.3), and Theorem 2.2 shows that
replacing equality by equivalence invalidates the conclusion completely.

Even Haar maximal spectral type would not, without an additional theorem,
imply positive entropy: zero-entropy transformations with countable
Lebesgue spectrum are standard stresses recorded in R-216 and R-324.

---

## 7. The exact multiplication-preserving gap

The intertwiners from a full Latin operation have structure absent from
(3.3).  On bounded functions,

```text
Delta_2(1)=1,
Delta_2(fg)=Delta_2(f)Delta_2(g),
Delta_2(conjugate(f))=conjugate(Delta_2(f)),                (7.1)
```

and the row and column properties give

```text
E(Delta_2 f | first coordinate)=integral f dmu,
E(Delta_2 f | second coordinate)=integral f dmu.           (7.2)
```

Full divisions say that adjoining either coordinate algebra to
`Delta_2L_infinity` generates the entire product algebra.  These are
probability-algebra cancellation identities, not properties of the
maximal spectral measure.

For the left-nested read-once terms,

```text
Delta_(n+1)=(Delta_n tensor id) Delta_2.                   (7.3)
```

Thus all-depth compatibility is already generated by one multiplicative
square embedding, just as (3.5) is generated by one Hilbert embedding.
However, the arbitrary spectral `J_2` in (3.3) need not preserve products,
need not be positive or Markov, and need not extend to any map satisfying
(7.1)--(7.2).  Spectral representation forgets the pointwise multiplication
on `L_infinity(X)`.

The Gaussian system of Section 4 therefore establishes exactly this:

```text
singular Rajchman type + all tensor absorptions + ample multiplicity
```

is compatible with mixing and zero entropy.  It does not establish the
larger package obtained by adding (7.1)--(7.2) and measurable divisions.
A successful continuation must use those algebra identities to derive a
new spatial consequence; repeating the convolution domination cannot do
so.

---

## 8. Multiplicity ledger

The precise conclusions and non-conclusions are:

1. **Convolution-disjoint class.**  If
   `sigma perpendicular sigma^(*2)`, R-336 immediately excludes a Latin
   shear.  This is an exact special-class closure.
2. **Simple or finite base multiplicity.**  No closure follows.  The simple
   representation in Proposition 3.1 has the required absorption.
3. **Uniformly bounded Cartesian-power multiplicity.**  If the
   multiplicity of `(1 direct_sum U)^(tensor n)` on one common
   positive-`sigma` band is bounded independently of `n`, (3.8) gives a
   contradiction.  This is an additional hypothesis and is not implied by
   mixing, singularity, or zero entropy.
4. **Top-sector multiplicity.**  R-336 only forces the top tensor
   multiplicity to dominate the base multiplicity.  It does not force
   multiple orthogonal top copies, because the `n` coordinate copies lie
   in degree one.
5. **Lebesgue component.**  Corollary 2.3 shows that convolution absorption
   may retain a singular component alongside it.  Pure Lebesgue type does
   not imply entropy.
6. **Countable infinite multiplicity.**  The Gaussian stress has enough
   multiplicity to absorb every tensor power while remaining mixing and
   zero entropy.

No multiplicity assertion available from twofold mixing supplies the
uniform upper bound in item 3.

---

## 9. Exact endpoint and audit

The strongest legitimate harmonic conclusion from R-336 is the square
subrepresentation

```text
U|H_0 is a subrepresentation of U^(tensor 2)|H_0^(tensor 2), (9.1)
```

together with its recursively compatible copies.  Theorem 2.2 and the
Gaussian construction show that (9.1) is compatible with a purely singular
Rajchman type and zero entropy.

A further proof may use one of the following genuinely stronger inputs:

```text
exact equality of a distinguished spectral probability with its power;
uniform Radon--Nikodym control along unbounded convolution depths;
a uniform upper bound on Cartesian-power multiplicity;
the multiplication, positivity, cancellation, and division identities
of the actual Latin probability algebra.                                 (9.2)
```

Only the last line is present in the bare Latin problem, and no implication
from it to one of the first three lines has been proved here.

### Audit points

- The Brown theorem is used with its exact singularity, Fourier-decay, and
  null-equivalence hypotheses; equality of convolution laws is never
  assumed.
- Modulo-one pushforward preserves convolution and equivalence, and
  preserves singularity by the countable-interval argument (2.4).
- Countable mixtures preserve Rajchman decay by a finite-head/tail estimate,
  not by an unjustified exchange of two infinite limits.
- The all-power equivalence proof tracks every positive mixture component
  in both directions.
- The Gaussian construction is a spectral/dynamical stress only.  It is
  not called a Latin system or an off-diagonal counterexample.
- Radon--Nikodym bounds in Section 5 are hypotheses about fixed probability
  representatives; maximal spectral type itself is only a class.
- No eigenfunction, entropy, Bernoulli factor, or multiple-mixing conclusion
  is inferred from Lebesgue or singular spectral type alone.
- The coordinate multiplicity lower bound and the top-sector lower bound
  are kept separate.

Status: completed for the harmonic-analysis and representation audit.
