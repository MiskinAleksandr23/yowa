# R-615: analytic de-randomization of time changes and the extreme-clock boundary

## 0. Outcome

This note tests the following possible route to multiple mixing.  Start with
a mixing invertible `Z`-automorphism `T`, randomize its clock by a parameter
`z`, use twofold mixing of `T` to prove that every genuinely randomized
skew product `S_z` mixes of all finite orders, and then remove the clock
randomness by Vitali, Montel, or a three-lines argument.

There is one clean positive analytic lemma.  If the randomized correlation
functions are holomorphic and locally bounded on one fixed complex domain
which contains both a set of genuinely randomized parameters and the
deterministic clock, then pointwise all-parameter mixing does recover the
deterministic correlation, with no mixing rate.  The same is true when the
target is a Taylor coefficient of one fixed order in a normal family.

The natural clock families do not meet that hypothesis.

* Bernoulli, shifted-Poisson, shifted-geometric, and finite-state Markov
  clocks put the deterministic row at an extreme deterministic clock.  In
  a real noise coordinate it is the fixed value `z=0`, but every complex
  neighborhood of zero contains directions in which a gap of length `q`
  grows exponentially.  Calling zero an interior point of the complex
  plane does not make the family normal there.
* In success, odds, Fourier, or resolvent coordinates the same target is a
  coefficient whose degree or Laurent span is the growing row length.  A
  fixed-order coefficient theorem does not apply.
* Poisson particle-number series really do give a row-independent entire
  bound and a fixed one-particle coefficient.  Their finite Poisson lift
  has invariant particle number, and its one-particle sector is exactly
  `T`.  Relative all-orders mixing is therefore equivalent to the desired
  all-orders mixing of `T`.  Dissipative or regenerative row tags restore
  mixing only by multiplying the coefficient by a summable row weight.
* Rescaling the noise by the reciprocal row length restores a normal
  complex family, but destroys the pointwise dynamical premise.  The exact
  stresses converge to `exp(-w)`, retaining a positive fraction of the
  deterministic defect.  Qualitative mixing at each fixed nonzero noise
  parameter supplies no diagonal estimate.

There is also a general rigidity behind these computations: a holomorphic
operator-valued contraction on a neighborhood cannot pass nontrivially
through an isometry.  A deterministic Markov clock is an isometry.  Thus a
nonconstant holomorphic smoothing deformation must lose complex
contractivity at the deterministic parameter.

The sharp scalar stresses are

```text
(1-z)^Q,                 exp(-lambda Q),
z^Q,                     exp(-Qw),
```

and a two-state Markov path weight recorded below.  They are bounded on the
real probability range, converge at every fixed smoothing parameter, and
retain value one at the deterministic clock.  The half-plane stress
`exp(-Qw)` is even uniformly bounded by one throughout the open half-plane;
its exceptional value is on the boundary, so three-lines gives no reverse
estimate.

An irrational rotation realizes the iid-clock stresses as literal
fixed-observable correlations for every arity and every prescribed positive
gap row; every genuinely randomized skew product is all-orders mixing while
the deterministic endpoint has modulus one.  The rotation is deliberately
not mixing.  A corresponding persistent endpoint stress with a fixed
twofold-mixing `T` would itself be a counterexample to the Rokhlin
conjecture, so it is not claimed here.  The rotation and the abstract
pure-top laws test the analytic implication; the maximum-modulus and
conditioning lemmas identify exactly what extra input a proof for mixing
`T` would still have to supply.

Verdict: the analytic step is valid for a **true fixed-order normal-family
encoding**, but iid/random-walk/finite-Markov time changes provide only an
extreme-clock value, a moving degree/span, or a vanishing row tag.  No
unrestricted order descent is obtained.

---

## 1. Arbitrary signed rows reduce exactly to positive gaps

Fix `r=s+1>=2`, bounded functions `f_0,...,f_s`, and signed integer rows

```text
n(m)=(n_0(m),...,n_s(m)),
d_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.             (1.1)
```

There are only `r!` orderings.  From every subsequence one may extract a
further subsequence and one permutation `pi` such that

```text
n_(pi(0))(m)<...<n_(pi(s))(m).                         (1.2)
```

Translate all times by `-n_(pi(0))(m)`, relabel the functions by the same
fixed `pi`, and write

```text
0=t_0(m)<t_1(m)<...<t_s(m),
q_j(m)=t_j(m)-t_(j-1)(m).                              (1.3)
```

Then

```text
q_j(m)>=d_m -> infinity                               (1.4)
```

for every `j`.  Invariance gives the literal equality

```text
int product_(i=0)^s f_i o T^(n_i(m)) dmu
 =int product_(j=0)^s f_(pi(j)) o T^(t_j(m)) dmu.      (1.5)
```

Define the deterministic gap table

```text
c_m(k_1,...,k_s)
 =int f_(pi(0))(x)
      product_(j=1)^s f_(pi(j))(T^(k_1+...+k_j)x)dmu(x),
M=product_i ||f_i||_infinity.                          (1.6)
```

Thus `|c_m(k)|<=M`, and the original correlation is

```text
c_m(q_1(m),...,q_s(m)).                                (1.7)
```

Writing `L=product_i int f_i dmu`, failure means that after a further
subsequence there is one `eta>0` with

```text
|c_m(q_1(m),...,q_s(m))-L|>=eta                       (1.8)
```

for every `m`.  All endpoint stresses below retain precisely this
ordinary-subsequence quantifier; no Cesaro selection or row-dependent
observable is introduced.

If a claimed convergence failed on the original signed rows, a failing
subsequence would have a constant-ordering further subsequence.  Proving
the result for every ledger (1.3) therefore proves it for arbitrary signed
and interlaced rows.  No positivity of the original times is assumed.

---

## 2. General iid clock formula and the valid Vitali bridge

Let `nu` be an integer-valued probability law on `A subset Z`.  On
`Omega=A^Z` with its iid law and shift `sigma`, put

```text
S_nu(x,omega)=(T^(omega_0)x,sigma omega).              (2.1)
```

This is invertible even when the increments have both signs:

```text
S_nu^(-1)(x,omega)
 =(T^(-omega_(-1))x,sigma^(-1)omega).                 (2.2)
```

At the ordered times (1.3), disjoint clock blocks give independent gap
sums.  For fiber-only observables the exact correlation is

```text
F_m(nu)
 =sum_(k_1,...,k_s in Z)
    product_(j=1)^s nu^(*q_j(m))(k_j)c_m(k_1,...,k_s).
                                                               (2.3)
```

For an absolutely summable complex law `kappa_z` of total mass one, (2.3)
is still the exact algebraic complexification and

```text
|F_m(z)|<=M product_j ||kappa_z^(*q_j)||_TV
          <=M ||kappa_z||_TV^Q_m,
Q_m=sum_j q_j(m).                                     (2.4)
```

If `nu` is non-Dirac and

```text
d=gcd{a-b:a,b in supp(nu)},                            (2.5)
```

the iid random-clock theorem says that `S_nu` is mixing of every finite
order whenever `T^d` is ergodic.  The proof uses the spectral multiplier
of `nu` to annihilate the centered fiber across each long independent gap
core, and peels the finitely many cores one at a time.  A mixing `T` makes
every nonzero power ergodic, so it meets this criterion for every
non-Dirac integer law.  This assertion uses only twofold mixing of `T` and
applies to signed supports.

Consequently, if `kappa_x` is a genuine non-Dirac probability law for every
real `x` in an interval `I`, then

```text
F_m(x) -> L:=product_i int f_i dmu                  (x in I fixed). (2.6)
```

The following is the proposed analytic step in its correct form.

### Theorem 2.1 (rate-free Vitali/Montel recovery)

Let `D subset C` be connected and open, let `z_* in D`, and let
`E subset D` have an accumulation point in `D`.  Suppose:

1. `F_m` is holomorphic on `D`;
2. `(F_m)` is locally bounded on `D`;
3. `F_m(z)->L` for every `z in E`.

Then `F_m->L` locally uniformly on `D`, and in particular

```text
F_m(z_*) -> L.                                        (2.7)
```

The same holds in finitely many complex variables when the convergence set
is a uniqueness set, for example a real open box in a polydisc.

#### Proof

Local boundedness makes the family normal.  Every subsequence has a
locally uniformly convergent further subsequence.  Its holomorphic limit
equals `L` on `E`, hence everywhere by the identity theorem.  All
subsequential limits are the same, which proves convergence of the full
sequence.  For a real box, apply the one-variable identity theorem
successively in the coordinates.  QED.

If the deterministic target is the `k_0`th Taylor coefficient for one
fixed `k_0`, local uniform convergence also gives convergence of that
coefficient by Cauchy's formula.  This is a genuine rate-free mechanism.
The rest of the note audits whether the clocks actually give its
hypotheses.

---

## 3. Why an extreme deterministic clock cannot be a complex contraction

The obstruction is not peculiar to a crude estimate in (2.4).

### Lemma 3.1 (holomorphic contraction through an isometry is constant)

Let `D subset C` be connected and open, `z_* in D`, and let
`K:D->B(H)` be weakly holomorphic on a complex Hilbert space.  Suppose

```text
||K(z)||<=1 for every z in D                           (3.1)
```

and `K(z_*)` is an isometry.  Then

```text
K(z)=K(z_*) for every z in D.                          (3.2)
```

#### Proof

For a unit vector `v`, the scalar function

```text
h_v(z)=<K(z)v,K(z_*)v>                                (3.3)
```

is holomorphic, has modulus at most one, and satisfies `h_v(z_*)=1`.
The maximum-modulus principle gives `h_v identically 1`.  Equality in
Cauchy--Schwarz, together with `||K(z)v||<=1`, gives
`K(z)v=K(z_*)v`.  This holds for every unit vector.  QED.

The measure version is immediate.  If `kappa_z` is holomorphic as an
`ell^1(Z)`-valued map, has total mass one,

```text
kappa_(z_*)=delta_1,
||kappa_z||_1<=1                                      (3.4)
```

on a neighborhood, then the coordinate `kappa_z(1)` has an interior
maximum of modulus one.  It is identically one, and the norm budget forces
every other coordinate to vanish.  Hence `kappa_z=delta_1` throughout.

A deterministic clock acts by an isometry.  Any nonconstant holomorphic
deformation which becomes smoothing for real parameters must therefore
lose complex contractivity in every neighborhood of the deterministic
parameter.  This lemma does not assert that one particular correlation
family can never have accidental cancellation and be normal.  It proves
that normality cannot follow from the universal Markov/contraction bound;
that is precisely the bound available without higher correlations of `T`.

There is an equivalent geometric description.  The deterministic law
`delta_1` is an extreme point of the probability simplex.  A real segment
can enter the simplex from that point, but a nonconstant complex analytic
disc cannot stay in its unit ball around the point.  Replacing the success
parameter `p=1` by the noise parameter `z=1-p=0` changes the label, not this
extreme-point geometry.

---

## 4. Bernoulli/binomial clocks

Use the noise parametrization

```text
nu_z=(1-z)delta_1+z delta_0,             0<z<1.        (4.1)
```

If `ell_j` of the `q_j` clock increments are zero, the deterministic gap is
`q_j-ell_j`.  Therefore

```text
F_m(z)
 =sum_(0<=ell_j<=q_j)
    product_j [C(q_j,ell_j)z^(ell_j)(1-z)^(q_j-ell_j)]
    c_m(q_1-ell_1,...,q_s-ell_s).                      (4.2)
```

It is a polynomial of degree `Q_m`, and

```text
F_m(0)=c_m(q_1,...,q_s).                               (4.3)
```

For every fixed real `0<z<1`, the support-difference span is one, so (2.6)
holds.  But the only automatic complex estimate is

```text
|F_m(z)|<=M(|1-z|+|z|)^Q_m.                           (4.4)
```

Every neighborhood of zero contains a negative real `z=-epsilon`, where
the base in (4.4) is `1+2epsilon>1`.

The sharp coefficient-array stress sets every gap-table entry equal to
`L` except the deterministic endpoint, which is `L+delta`.  Then

```text
F_m(z)=L+delta(1-z)^Q_m.                               (4.5)
```

For each fixed `z in (0,1)`, (4.5) tends to `L`; at zero it is
`L+delta`; and at `z=-epsilon` it grows like
`(1+epsilon)^Q_m`.  Thus the family is not locally bounded at the point
whose value is wanted.

Nor can one move to a fixed Taylor jet at a genuine smoothing parameter.
For every fixed `z_0 in (0,1)` and fixed derivative order `k`,

```text
d^k/dz^k (1-z)^Q |_(z=z_0)
 =(-1)^k (Q)_k(1-z_0)^(Q-k) ->0,                      (4.6)
```

because the exponential decay dominates the fixed-degree factor `(Q)_k`.
The deterministic value remains one.  Thus every fixed finite jet in the
smoothing interval is silent; the successful-coordinate top coefficient
or endpoint order must move with `Q`.

When `L=0` (in particular, for a witness in which every role observable is
centered), applying the shared clock to `T times T` gives the nonnegative
average

```text
A_m(z)=sum_ell BinomialWeights_z(ell)
              |c_m(q-ell)|^2 ->0                     (4.7)
```

at every fixed real smoothing parameter.  Keeping only the all-success
cell gives

```text
|c_m(q)|^2 <=(1-z)^(-Q_m)A_m(z).                      (4.8)
```

The condition number is exponential.  Pointwise `o(1)` has no rate with
which to pay it.  For a general uncentered row, multilinear centering first
separates the product term and lower-order terms; (4.7) is not being
asserted directly for an arbitrary expression `|c_m-L|^2`.

In success coordinates `p=1-z`, the target is the value at `p=1` and the
stress is `p^Q`.  In odds coordinates it is the top coefficient of a
degree-`Q` polynomial.  In noise coordinates it is the zeroth derivative
at zero, but the family is not normal there.  These are the same
ill-conditioned encoding in three coordinate systems.

Separate parameters `z_j` for the finitely many gaps give the tensor stress

```text
L+delta product_j(1-z_j)^(q_j(m)).                    (4.9)
```

and change nothing: every `q_j(m)->infinity`, while the target remains the
extreme corner.

---

## 5. Shifted-Poisson random walks

Let one clock increment be

```text
1+N,       N~Poisson(lambda),             lambda>0.   (5.1)
```

After `q_j` steps the gap is `q_j+N_j`, with
`N_j~Poisson(q_j lambda)`, independently between gaps.  Hence

```text
F_m(lambda)
 =sum_(ell_1,...,ell_s>=0)
   product_j [e^(-q_j lambda)(q_j lambda)^(ell_j)/ell_j!]
   c_m(q_1+ell_1,...,q_s+ell_s),                      (5.2)
```

and

```text
F_m(0)=c_m(q_1,...,q_s).                               (5.3)
```

The characteristic multiplier of one increment is

```text
phi_lambda(u)=u exp(lambda(u-1)),       |u|=1.         (5.4)
```

For `lambda>0`, its modulus is strictly below one when `u!=1`.  Thus the
clock has difference span one and its skew product is all-orders mixing
whenever `T` is ergodic, in particular whenever `T` is mixing.

For complex `lambda`, absolute summation in (5.2) gives

```text
|F_m(lambda)|
 <=M exp{Q_m(|lambda|-Re lambda)}.                    (5.5)
```

The exponential factor is the exact total variation of the complex gap
kernel.  At `lambda=x+iy`, `x>0`,

```text
|lambda|-x=y^2/(2x)+O(y^4),                           (5.6)
```

so even a complex neighborhood of a genuine positive intensity has a
universal kernel bound growing like `exp(Q_m y^2/(2x))` in transverse
directions.

The endpoint-cell stress is exactly

```text
F_m(lambda)=L+delta exp(-lambda Q_m).                  (5.7)
```

It tends to `L` at every fixed positive intensity, retains `L+delta` at
zero, and grows at every fixed negative intensity.  Multiplying (5.2) by
`exp(lambda Q_m)` makes the target the constant Taylor coefficient, but
the remaining exponential series is bounded only by
`M exp(Q_m|lambda|)`.  The factorials do not help because their intensity
is `q_j lambda`; the exponential type grows with the row.

For one gap, the exact Taylor derivatives at the deterministic clock are

```text
F_q^(k)(0)
 =q^k sum_(ell=0)^k(-1)^(k-ell)C(k,ell)c(q+ell)
 =q^k Delta^k c(q).                                   (5.8)
```

In particular `F_q'(0)=q[c(q+1)-c(q)]`.  Thus higher fixed derivatives do
not isolate `c(q)` with row-independent conditioning; they are growing
finite differences at the moving time.

This is categorically different from a Poisson series in a **fixed total
particle number**, treated in Section 8.

---

## 6. Shifted-geometric clocks and geometric resolvents

There are two distinct uses of a geometric law, and both are
ill-conditioned in different ways.

### 6.1 Geometric defects at every clock step

Let

```text
nu_z(1+ell)=(1-z)z^ell,       ell>=0, 0<z<1.          (6.1)
```

The sum of `q_j` such increments has the negative-binomial law

```text
P(K_j=q_j+ell)
 =C(q_j+ell-1,ell)(1-z)^(q_j)z^ell.                  (6.2)
```

Consequently

```text
F_m(z)
 =sum_(ell_1,...,ell_s>=0)
   product_j [C(q_j+ell_j-1,ell_j)(1-z)^(q_j)z^(ell_j)]
   c_m(q_1+ell_1,...,q_s+ell_s),                      (6.3)
```

with `F_m(0)=c_m(q)`.  Its characteristic multiplier is

```text
phi_z(u)=(1-z)u/(1-zu).                               (6.4)
```

For real `0<z<1` and `u!=1`,

```text
|1-zu|^2-(1-z)^2=2z(1-Re u)>0,                        (6.5)
```

so `|phi_z(u)|<1`; the iid clock is again all-orders mixing over every
ergodic `T`.

For complex `|z|<1`, the total-variation bound is

```text
|F_m(z)|
 <=M [|1-z|/(1-|z|)]^Q_m.                             (6.6)
```

Again the displayed factor is the exact total variation of the complex
negative-binomial gap kernel.  If `z=x+iy`, `0<x<1`, then

```text
log[|1-z|/(1-|z|)]
 =y^2/[2x(1-x)^2]+O(y^4),                             (6.7)
```

so stochastic contractivity on the real interval gives no
row-independent complex neighborhood there.

The no-extra-defect stress is

```text
L+delta(1-z)^Q_m,                                     (6.8)
```

identical to the Bernoulli endpoint column.  Negative complex directions
again destroy local normality at zero.

For one gap the Taylor ledger is

```text
F_q^(k)(0)=k! sum_(ell=0)^k(-1)^(k-ell)
 C(q,k-ell)C(q+ell-1,ell)c(q+ell),                    (6.9)
```

and again `F_q'(0)=q[c(q+1)-c(q)]`.

### 6.2 A geometric stopping-time resolvent

Suppose instead that a randomized observation samples one deterministic
time `k` with weight `(1-z)z^k`.  If `a_m(k)` is the corresponding bounded
correlation table, its unnormalized generating function is

```text
H_m(z)=sum_(k>=0)a_m(k)z^k,
|H_m(z)|<=M/(1-|z|)                       (|z|<1).    (6.10)
```

This is a genuine normal family on the unit disc.  But a target at a time
`q_m->infinity` is the moving coefficient

```text
[z^(q_m)]H_m(z)=a_m(q_m),                             (6.11)
```

not a fixed Taylor coefficient.  The sharp stress

```text
H_m(z)=z^(q_m)                                        (6.12)
```

converges locally uniformly to zero on the disc while its moving
coefficient is one.  With `s` independently geometrized gaps, the stress is
`product_j z_j^(q_j(m))`.  Montel controls every fixed multi-index and says
nothing about this escaping one.

Thus per-step geometric noise has a fixed value without normality, whereas
geometric resolvent sampling has normality but a moving coefficient.

---

## 7. Finite-state Markov-additive clocks

The endpoint problem is not an artifact of iid increments.  Fix
`0<a<1`, let the clock state be `0` or `1`, and for real `0<z<1` use

```text
P_z=[[1-z, z],
     [a,   1-a]],
pi_z=(a/(a+z), z/(a+z)).                              (7.1)
```

The stationary vector, and every finite-cylinder weight, is holomorphic for
`|z|<a`.  No complex probability law on the bi-infinite path space is
asserted away from the real parameter segment.  Give state zero increment
one and state one increment zero, and define

```text
S_z(x,omega)=(T^(1_{omega_0=0})x,sigma omega).         (7.2)
```

At `z=0`, the stationary state is identically zero, so `S_0=T`.  For
`0<z<1`, the chain is primitive.  If `u` lies on the unit circle, the
twisted matrix for one clock increment is

```text
M_u(z)=diag(u,1)P_z.                                  (7.3)
```

Entrywise `|M_u(z)|=P_z`, so its spectral radius is at most one.  Equality
for an eigenvalue of unit modulus forces equality in the triangle
inequality in both positive rows of `P_z`; the two coordinates of an
eigenvector then have one common phase.  The two state equations force
simultaneously `lambda=u` and `lambda=1`, hence `u=1`.  Therefore

```text
rho(M_u(z))<1                    (u!=1).               (7.4)
```

At `u=1`, primitivity leaves only the constant stationary mode.  Spectral
integration against a centered fiber observable and conditioning on the
two endpoint states annihilate every long Markov gap core.  Peeling the
finitely many cores proves that (7.2) is mixing of every finite order when
`T` is ergodic.  Thus this is a genuine finite-state dependent clock whose
all-orders conclusion uses no higher mixing of `T`.

For a row spanning `Q` clock steps, the increments use the `Q` current
states at clock times `0,...,Q-1`, hence only `Q-1` state transitions.  The
probability of the deterministic all-one clock word is

```text
w_Q(z)=pi_z(0)(1-z)^(Q-1)
      =[a/(a+z)](1-z)^(Q-1).                          (7.5)
```

A bounded path table which differs from `L` only on that word has

```text
F_Q(z)=L+delta w_Q(z).                                (7.6)
```

For every fixed real `z>0`, this tends to `L`; at zero it is
`L+delta`; and for `z=-epsilon`, `0<epsilon<a`, it grows like
`(1+epsilon)^Q`.  All finite-time Markov correlation functions are
holomorphic near zero, but this family is not locally bounded there.

There is also a literal stationary Fourier stress, independent of the
chosen path table.  For `u` on the unit circle put

```text
C_Q(z,u)=pi_z M_u(z)^Q 1
        =E_(pi_z) u^(sum_(t=0)^(Q-1)1_(omega_t=0)).   (7.7)
```

Then

```text
C_Q(0,u)=u^Q,
C_Q(z,u)->0                    (z>0 fixed, u!=1),     (7.8)
```

the second assertion following from (7.4).  The characteristic polynomial
of `M_u(z)` is

```text
r^2-[u(1-z)+1-a]r+u(1-a-z),                           (7.9)
```

and the eigenvalue branch with `r_u(0)=u` satisfies

```text
r_u'(0)=u(1-u)/(u-(1-a)),
Re[r_u'(0)/u]
 =-(2-a)(1-Re u)/|u-(1-a)|^2<0.                      (7.10)
```

It moves strictly inside the unit circle for positive real `z` and outside
for negative real `z`.  More sharply, for `c>0`,

```text
u^(-Q)C_Q(c/Q,u)
 ->exp{c(1-u)/(u-(1-a))},                             (7.11)
```

whose modulus is strictly positive.  For `u=-1` it is
`exp(-2c/(2-a))`.  This is the finite-Markov version of the `exp(-w)`
boundary layer: fixed noise mixes, reciprocal-length noise keeps a definite
Fourier fraction, and analytic continuation across zero expands.

If a base system has eigenvalue `u`, (7.7) is its literal two-point fiber
correlation under the Markov time change.  An irrational rotation supplies
such stresses for nontorsion `u`; a mixing base has no eigenvalue, so this
example tests the transfer kernel and analytic principle rather than
claiming a bad mixing base.

More generally, transition fugacities make a prescribed length-`Q` word a
monomial of degree `Q`, while transfer-matrix coordinates make it an
eigenvalue branch raised to the `Q`th power.  If a nonconstant branch has
unit modulus at the deterministic parameter and strict modulus below one
on the real smoothing side, the maximum-modulus principle forces complex
directions of modulus above one arbitrarily nearby.  Lemma 3.1 is the
operator form of the same statement whenever the contractions have been
placed on one fixed Hilbert space.  In (7.1), the stationary `L2(pi_z)`
spaces degenerate at `z=0`, so Lemma 3.1 is not being applied directly to
the two-by-two matrix `M_u(z)`; the explicit path formula (7.5) is the
rigorous obstruction for this family.

This does not exclude a correlation-specific cancellation special to one
hypothetical bad row.  It excludes the proposed automatic normality from
finite-state Markov positivity, stochasticity, or complex contraction.

---

## 8. The one true fixed-order Poisson encoding and its dynamical cost

Let bounded coefficients `a_(m,N)` define

```text
G_m(lambda)=e^(-lambda)sum_(N>=0)a_(m,N)lambda^N/N!,
H_m(lambda)=e^lambda G_m(lambda).                     (8.1)
```

Then

```text
|H_m(lambda)|<=M exp(|lambda|),                        (8.2)
```

uniformly in `m`.  Pointwise convergence of `G_m` on any intensity set
with a finite accumulation point makes `(H_m)` a normal entire family and
recovers every fixed coefficient:

```text
a_(m,N_0)=H_m^(N_0)(0) -> H^(N_0)(0)                 (8.3)
```

for each fixed `N_0`.  In particular, if
`a_(m,1)=c_m(q_1,...,q_s)`, the analytic de-Poissonization is completely
sound and needs no rate.

The standard finite Poisson lift does not supply the dynamical premise.
For a Poisson point process on the probability space `(X,lambda mu)`, total
particle number `N` is invariant under the lifted `T`.  The lift is not
ergodic.  On the positive-probability sector `{N=1}` it is exactly `T`.
Therefore relative order-`r` mixing over `sigma(N)` implies order-`r`
mixing of `T` simply by restricting to `{N=1}`.  Conversely, order-`r`
mixing of `T` passes to each finite symmetric power and hence to the
relative Poisson lift.  The purported fixed one-particle coefficient is
true analytically and tautological dynamically.

A dissipative, regenerative, or countable-state carrier can mix of all
orders and assign a separate row type `m` to a marker cell `E_m`.  For
disjoint types put `w_m=P(E_m)`.  Then

```text
sum_m w_m<=1,       w_m->0,                            (8.4)
```

and every coefficient read by bounded observables on type `m` has modulus
at most `Cw_m`.  A fixed Poisson derivative recovers

```text
w_m c_m(q),                                           (8.5)
```

not `c_m(q)`.  Dividing by `w_m` uses unbounded or non-uniformly-integrable
observables.  This is the probability-budget version of the rare-tag
obstruction.  It is a no-go for disjoint regenerative catalogues, not a
claim that every imaginable coherent nonregenerative encoding must use
disjoint tags.

Independent thinning and marking can also put an `r`-fold intersection in
a derivative of fixed order `r`.  But thinning starts with the common
`r`-fold object; proving the needed all-orders mixing of its unattenuated
carrier is already the missing dynamical assertion.  If the common object
is localized to row tags, (8.5) returns.

---

## 9. Rescaling restores normality but removes fixed-parameter mixing

One may try to neutralize the growing degree by using noise of order
`1/Q_m`.  Write `z=w/Q_m` in the Bernoulli or geometric clock and
`lambda=w/Q_m` in the shifted-Poisson clock.  On each fixed compact set of
the `w`-plane the complex total-variation bounds are then uniform; for
example

```text
(|1-w/Q|+|w|/Q)^Q <=exp(2|w|),                         (9.1)
```

for large `Q`, and the shifted-Poisson bound is exactly

```text
exp(|w|-Re w).                                         (9.2)
```

So the rescaled families can be normal.  Their scalar endpoint columns are

```text
(1-w/Q_m)^Q_m ->e^(-w),
exp(-(w/Q_m)Q_m)=e^(-w).                              (9.3)
```

They do not converge to zero at fixed finite `w`.  A hypothetical defect
`delta` survives as `delta e^(-w)`.

Dynamically, the system is now `S_(w/Q_m)` and changes with the row index.
The theorem

```text
for each fixed z>0, first hold S_z fixed, then m->infinity              (9.4)
```

does not imply a statement for `z_m=w/Q_m->0`.  The expected number of
defects in the whole row remains `O(1)`, so the no-defect path keeps
positive probability.  Strong random-walk smoothing instead needs the
expected number of defects in every long gap to tend to infinity; that
forces the deterministic path weight to zero.  Endpoint visibility and
the known smoothing proof occupy disjoint regimes.

Equation (9.3) is an exact stress against a hidden diagonal use of
pointwise mixing.  No qualitative mixing rate can bridge (9.4).

---

## 10. Why three-lines and boundary uniqueness do not help

Put the defect parameter in logarithmic coordinates.  All three no-defect
columns reduce to

```text
h_m(w)=exp(-Q_m w).                                    (10.1)
```

On the right half-plane `Re w>0`,

```text
|h_m(w)|<=1,
h_m(w)->0 locally uniformly,                           (10.2)
```

but

```text
h_m(0)=1.                                              (10.3)
```

Thus even a uniform `H-infinity` bound on the whole smoothing half-plane
does not recover the deterministic boundary point.  The unit-disc version
is `z^Q`, which tends to zero locally uniformly while taking value one at
`z=1`.

On a strip, Hadamard's three-lines theorem estimates an interior line from
the two boundary lines.  It does not estimate a boundary point from values
strictly inside.  For (10.1), the usual inequality is sharp and points in
the wrong direction.  Harmonic measure of a single boundary point is zero.
To reach (10.3) one would need a boundary modulus/equicontinuity assumption,
which is quantitatively the missing no-rate estimate.

If the parameterization is analytically continued across zero so that zero
becomes interior, (10.1) grows exponentially in the left half-plane and
normality fails.  If one restricts to the right half-plane to retain
boundedness, zero is a boundary point and Vitali does not apply.  This
dichotomy is coordinate invariant.

---

## 11. Exact analytic and dynamical stresses

### 11.1 Pure-top probability stress

For `-1<=delta<=1`, put on `{+1,-1}^r`

```text
P_delta(y)=2^(-r)[1+delta product_i y_i].              (11.1)
```

Every proper subfamily is iid fair, all atom probabilities are
nonnegative, and

```text
E_delta product_iY_i=delta.                            (11.2)
```

Assign `P_delta` to the deterministic clock word and the product law
`P_0` to every other clock word.  The top sign correlation is exactly
`delta` times the appropriate endpoint path weight: `(1-z)^Q`,
`exp(-lambda Q)`, or (7.5).  Hence all proper-face independence and Boolean
positivity permit both signs of the analytic endpoint stress.

This triangular cell law is an exact probability-kernel stress.  It is not
asserted to be the collection of all finite-dimensional laws of one fixed
stationary `T`; imposing that provenance with a persistent defect and
mixing `T` is the original problem.

### 11.2 One fixed rotation realizes every iid-clock formula

Let `T x=x+alpha` on the circle for irrational `alpha`, and let

```text
f_0(x)=exp(-2 pi i s x),
f_j(x)=exp(2 pi i x),             1<=j<=s.            (11.3)
```

For deterministic gap increments `k_1,...,k_s`, direct cancellation gives

```text
c_m(k_1,...,k_s)=product_(j=1)^s u_j^(k_j),
u_j=exp(2 pi i alpha(s-j+1)).                          (11.4)
```

None of the `u_j` equals one.  If `phi_z(u)` is the characteristic
multiplier of one iid clock increment, then

```text
F_m(z)=product_(j=1)^s phi_z(u_j)^(q_j(m)).            (11.5)
```

For the three clocks above,

```text
Bernoulli:        phi_z(u)=(1-z)u+z,
shifted Poisson:  phi_lambda(u)=u exp(lambda(u-1)),
shifted geometric:phi_z(u)=(1-z)u/(1-zu).             (11.6)
```

At the deterministic parameter each multiplier is `u`, so
`|F_m|=1`.  At every fixed genuine probability parameter each multiplier
has modulus strictly below one, so `F_m->0` for arbitrary unequal gaps
`q_j(m)->infinity`.  Moreover the randomized skew products are mixing of
all finite orders because the rotation is ergodic and all three clocks
have difference span one.

This is a literal one-system, fixed-observable realization of pointwise
all-parameter randomized mixing with a persistent deterministic endpoint.
It preserves all arities and all gap sequences obtained after the signed
row reduction.  Its base is not twofold mixing, so it is not a
counterexample to Rokhlin multiple mixing.  It proves that clock
randomization plus pointwise analytic convergence alone supplies no
endpoint theorem; a proof for mixing `T` would have to establish the
missing normality from the mixing origin itself.

---

## 12. Fixed order versus moving degree/span: final classification

The tested families can be summarized as follows.

| Family | Exact location of deterministic row | Complex bound | Result |
|---|---|---|---|
| Bernoulli/binomial per step | extreme value `z=0`; top degree `Q` in success/odds coordinates | `M(|1-z|+|z|)^Q` | nonnormal; endpoint condition number exponential |
| shifted Poisson per step | zero-defect value at `lambda=0` | `M exp(Q(|lambda|-Re lambda))` | exponential type grows with `Q` |
| shifted geometric per step | zero-defect value at `z=0` | `M(|1-z|/(1-|z|))^Q` | nonnormal at deterministic clock |
| geometric resolvent | coefficient indexed by elapsed time `q` | normal on `|z|<1` | Taylor order moves to infinity |
| finite Markov-additive clock | deterministic path/eigenvalue at degenerate kernel | transfer matrix to power `Q` | complex contractivity impossible through isometry |
| finite Poisson particle lift | fixed `N=1` coefficient | entire normal family | invariant sector is exactly `T`; dynamical premise is target-strength |
| mixing rare-tag Poisson/clock | fixed derivative of tagged series | normal after tag | coefficient is `w_m c_m`, with `w_m->0` |

There are three exhaustive outcomes for the standard constructions audited
here.

1. **Extreme-clock evaluation.**  The deterministic path is an extreme
   probability law.  It can be named by a fixed real coordinate value, but
   no nonconstant complex contraction family is normal through it.
2. **Generating-function inversion.**  Staying inside a genuine smoothing
   domain yields a normal generating function, but the desired elapsed time
   is a Taylor/Fourier/Laurent coefficient whose order or span grows like
   the row.
3. **Fixed-order row catalogue.**  Putting each whole row into one clock
   transition or particle sector makes the analytic order fixed, but a
   stationary bounded carrier pays a row mass `w_m`; retaining unit weight
   either makes the sector invariant (and contains `T`) or uses unbounded
   normalization.

The only positive conditional conclusion is therefore precise:

```text
one fixed bounded holomorphic correlation family
+ one row-independent normality domain containing the deterministic clock
+ pointwise convergence on a genuine smoothing uniqueness set
    ==> deterministic multiple mixing, with no rate.                  (12.1)
```

None of the Bernoulli, binomial, Poisson-increment, geometric,
finite-state Markov, finite-particle, or regenerative-tag families supplies
all three premises from twofold mixing of `T`.  Any future analytic route
must construct a genuinely new fixed-order bounded encoding, rather than
reparameterize the extreme clock or invert a growing-degree kernel.

Status: audit-ready.  The checker `verify_r615_analytic_timechange.py`
verifies the signed-gap ledger, binomial/Poisson/geometric formulas and
stresses, rescaled and half-plane limits, the Markov stationary/path
identities, twisted spectral contraction and reciprocal-scale Fourier
limit, and the rotation character factorization.
