# R-364 — Profinite residues, power-dilation cocycles, and Rajchman anti-continuity

## 0. Outcome

Fix a least possibly failed order

```text
r=s+1>=3
```

and an ordinary nonproduct separated off-diagonal cluster `lambda` whose
proper role marginals are product.  Normalize the first time to zero.  A
single further ordinary subsequence stabilizes the residues of every time
modulo every positive integer.  The resulting compatible classes are

```text
alpha_i in Zhat,              alpha_0=0.               (0.1)
```

For a representative `r_i(q)` of `alpha_i mod q`, put

```text
k_i^[q](m)=(n_i(m)-r_i(q))/q,
lambda^[q]=B_(-r(q))lambda.                            (0.2)
```

Here `B_a` applies `T^(a_i)` in role `i`.  Then, for every fixed `q`,

```text
lambda^[q]
 =lim_m Law((T^q)^(k_i^[q](m))x)_(i<r)               (0.3)
```

ordinarily, and the quotient row remains pairwise separated.  Thus a bad
row for `T` gives a bad row for every power `T^q`.  This is an exact power
reformulation, not an order reduction.

The coherent family has the following complete ledger.

1. If `q'=dq` and

   ```text
   r(q')=r(q)+q c(q',q),                              (0.4)
   ```

   then

   ```text
   k^[q]=d k^[q']+c(q',q),
   lambda^[q]=B_(q c(q',q))lambda^[q'].               (0.5)
   ```

   The carries satisfy a mixed-radix cocycle, and a change of residue
   representatives changes that cocycle by a gauge coboundary.  There is
   no representative-free equality `lambda^[q]=lambda^[q']`.
2. If `C_q:H->H^(tensor s)` is the pure-top cochannel of `lambda^[q]`, then

   ```text
   C_q=V_(r_*(q))C,
   C_q^*C_q=C^*C,                                     (0.6)
   C_q=V_(-q c_*(q',q))C_q'.                          (0.7)
   ```

   Thus power coherence supplies only unitary phase rotation.  It gives no
   idempotence, dilation invariance, or Radon--Nikodym bound.
3. There is a sharp profinite dichotomy along a factorial divisibility
   chain.  Use balanced representatives of
   `alpha_i-alpha_0 mod Q`, `Q->infinity`.

   * If one profinite difference is not an ordinary integer, the residue
     vector escapes every finite subset of `Z^r/Z1`.  R-275 then gives

     ```text
     lambda^[Q] -> product,
     C_Q ->0 weakly,
     C_Q^*C_Q=C^*C.                                   (0.8)
     ```

     The fixed tests vanish while the channel energy and a moving shifted
     detector remain unchanged.  This is weak escape, not a contradiction.
   * If every profinite difference is an ordinary integer, absorb those
     finitely many coordinate shifts.  The new row is eventually divisible
     by every fixed `q`.  Its ultrapower exponents lie in
     `intersection_q q *Z`, exactly the rational-root branch of R-097.
     The diagonal orbit there contains the regular representation and is
     discontinuous in every profinite-flavored root topology.
4. Every nonzero top-channel vector has a positive-definite coefficient

   ```text
   phi(a)=<V_a xi,xi>,            a in Z^s,            (0.9)
   ```

   which belongs to `c_0(Z^s)` by twofold mixing.  A nonzero `c_0(Z^s)`
   function has no continuous extension to `Zhat^s`.  Hence the coherent
   residues cannot be inserted into a Herglotz coefficient by profinite
   continuity; Rajchman decay is the opposite of that continuity.
5. For a one-parameter spectral measure `sigma`, passing from `T` to `T^q`
   only gives

   ```text
   sigma_q=(z|->z^q)_*sigma,
   sigma_(qd)=(z|->z^d)_*sigma_q.                    (0.10)
   ```

   This is functorial for every measure.  R-341 supplies a purely singular
   Rajchman `sigma` equivalent to all its convolution powers; every
   `sigma_q` is again singular Rajchman and satisfies the same absorption.
   Thus even the strongest plausible all-`q` spectral inclusion does not
   force Haar spectrum, entropy, or productness.
6. A process noisy-parity self-joining of one Bernoulli shift realizes the
   full residue/carry/channel package for arbitrary `alpha_i`, including
   (0.8), with a fixed nonzero soft channel.  It is not a graph cluster of
   its Bernoulli marginal.  R-287 further shows that every finite rational
   root and central-line diagram has primitive mixing cyclic microstates
   and a weak cyclic ultralift in one fixed all-orders-mixing ambient
   transformation.  What those stresses omit is exactly the fixed
   diagonal observable at the graph boundary.

The strongest new exact identity is the carry/channel system
(0.4)--(0.8), together with the profinite anti-continuity lemma.  Its
consequence is a complete escape alternative, not a proof that
`lambda` is product.  No ordinary limits are exchanged and no moving
observable is inserted into an application of mixing.

---

## 1. One ordinary subsequence for all residues

Write the normalized graph joinings as

```text
lambda_m=B_(n(m))Delta,
n_0(m)=0,
min_(i!=j)|n_i(m)-n_j(m)|->infinity,                  (1.1)
```

where `Delta` is the diagonal law.  Choose first an ordinary subsequence on
a countable determining algebra such that

```text
lambda_m ->lambda                                    (1.2)
```

and `lambda` retains a fixed nonzero top correlation.  For one modulus
`q`, the vector `(n_i(m) mod q)_(i<r)` takes finitely many values.  Stabilize
it on a subsequence.  Do this successively for `q=1,2,...` and take the
ordinary diagonal subsequence.  Earlier residue equalities and (1.2) are
hereditary under further subsequences.

Let

```text
rho_i(q) in Z/qZ                                     (1.3)
```

be the stabilized class.  If `q|q'`, reduction of the eventually constant
class modulo `q` gives

```text
rho_i(q') mod q=rho_i(q).                             (1.4)
```

Thus `(rho_i(q))_q` is one element `alpha_i in Zhat`.  Negative times cause
no change: congruence and the quotient in (0.2) are integer statements.
The common time normalization gives `alpha_0=0`.

Choose any integer representative `r_i(q)` of `rho_i(q)`.  For every fixed
`q`, after deleting a finite prefix,

```text
n_i(m)=q k_i^[q](m)+r_i(q).                           (1.5)
```

For `i!=j`,

```text
|k_i^[q](m)-k_j^[q](m)|
 =|n_i(m)-n_j(m)-[r_i(q)-r_j(q)]|/q ->infinity.       (1.6)
```

Applying the fixed coordinate map `B_(-r(q))` to the ordinary convergence
(1.2) proves

```text
lambda^[q]:=B_(-r(q))lambda
 =lim_m B_(q k^[q](m))Delta.                          (1.7)
```

This is exactly (0.3) for `S_q=T^q`.  No second subsequence and no
ultrafilter is used in (1.7).

Every `B_a` preserves product proper marginals and is invertible on the
joining compactum.  Hence

```text
lambda^[q] in P_r,
lambda^[q]!=product iff lambda!=product.              (1.8)
```

Also `T^q` is mixing whenever `T` is mixing.  Therefore (1.7) merely
repeats the same possible order-`r` failure for a power of the same
transformation.

---

## 2. The divisor carry cocycle and its gauge

Let `q'=dq`.  Compatibility of the residue classes gives a unique integer
vector `c(q',q)` for the chosen representatives such that

```text
r(q')=r(q)+q c(q',q).                                 (2.1)
```

Substitution in (1.5) gives, componentwise,

```text
k^[q](m)=d k^[q'](m)+c(q',q).                         (2.2)
```

At the joining level,

```text
lambda^[q]
 =B_(-r(q))lambda
 =B_(q c(q',q)) B_(-r(q'))lambda
 =B_(q c(q',q))lambda^[q'].                           (2.3)
```

If `q|q'|q''`, write `q'=dq` and `q''=eq'`.  Comparing representatives
gives the exact mixed-radix identity

```text
c(q'',q)=c(q',q)+d c(q'',q').                         (2.4)
```

This is the full power-dilation coherence.

It is gauge-dependent.  Replacing

```text
r(q) by r(q)+q h(q),            h(q) in Z^r,          (2.5)
```

changes

```text
k^[q] to k^[q]-h(q),
lambda^[q] to B_(-q h(q))lambda^[q],                  (2.6)

c(q',q) to c(q',q)+d h(q')-h(q).                     (2.7)
```

Thus the residue classes define a profinite point, but the analytic
joinings `lambda^[q]` form a coordinate-power torsor over it.  An identity
which compares literal `lambda^[q]` across `q` must either fix a gauge or be
invariant under (2.5)--(2.7).  Divisibility alone supplies no preferred
gauge.

---

## 3. Exact top-channel covariance

Put `H=L2_0(mu)` and use the convention

```text
U^n f=f o T^n.                                       (3.1)
```

Because every proper marginal of `lambda` is product, its top cochannel in
orientation zero is the bounded operator

```text
C:H->H^(tensor s),

<Cf,g_1 tensor ... tensor g_s>
 =int f(x_0) product_(j=1)^s g_j(x_j) dlambda.        (3.2)
```

We use the real form to avoid harmless conjugation notation.  Since
`lambda` is nonproduct in the pure-top stratum, `C!=0` in at least one
orientation; relabel that orientation as zero.  The normalization
`n_0=0` gives `r_0(q)=0`.

For `a=(a_1,...,a_s)`, put

```text
V_a=U^(a_1) tensor ... tensor U^(a_s).                (3.3)
```

If `C_q` is the cochannel of `lambda^[q]`, then direct substitution in
(3.2) gives

```text
C_q=V_(r_*(q))C.                                     (3.4)
```

Consequently

```text
C_q^*C_q=C^*C=:P                                    (3.5)
```

for every `q`.  From (2.1),

```text
C_q=V_(-q c_*(q',q))C_q'.                            (3.6)
```

Changing the gauge as in (2.5) replaces `C_q` by
`V_(q h_*(q))C_q`, exactly as (2.6) requires.

Every `lambda^[q]` is invariant under the full diagonal `T`, not merely
under `T^q`.  Thus

```text
C_q U=U^(tensor s)C_q                                (3.7)
```

for all `q`.  Equations (3.4)--(3.7) are only unitary conjugacies of one
channel.  In particular they imply none of

```text
C_q=C_q',          P^d=P,
spectral-measure equality with a convolution power,
or a uniform Radon--Nikodym estimate.                 (3.8)
```

The cross-Gram operators are

```text
C_q^*C_q'=C^*V_(r_*(q')-r_*(q))C.                    (3.9)
```

They record ordinary Fourier coefficients of the remote product action,
not continuous functions of a profinite parameter.

---

## 4. The balanced-residue dichotomy

Let

```text
Q_l=l!                                               (4.1)
```

(or `lcm(1,...,l)`).  For each
`beta_i=alpha_i-alpha_0 in Zhat`, choose the balanced representative

```text
b_i(l) in (-Q_l/2,Q_l/2] cap Z,
b_i(l)=beta_i mod Q_l,
b_0(l)=0.                                            (4.2)
```

### Lemma 4.1 (integer or escape)

Exactly one of the following holds.

1. Every `beta_i` is the image of one integer `a_i`; then
   `b_i(l)=a_i` for all sufficiently large `l`.
2. The vector class `[b(l)] in Z^r/Z(1,...,1)` leaves every finite set.

#### Proof

The first assertion is immediate once `Q_l>2 max_i|a_i|`.  Conversely, if
`[b(l)]` does not leave finite sets, recall that `b_0(l)=0`; hence the
vectors `b(l)` have a bounded subsequence.  They take only finitely many
integer values, so a further subsequence is constant, say `b(l_j)=a`.
For each fixed modulus `q`, eventually `q|Q_(l_j)`, and therefore

```text
beta_i=a_i mod q.                                    (4.3)
```

This holds for every `q`, so `beta_i` is the embedded integer `a_i` in
`Zhat`.  QED.

### 4.1 The noninteger branch: weak escape with conserved energy

Choose the balanced representatives (4.2) in (1.7).  In the second branch
of Lemma 4.1,

```text
lambda^[Q_l]=B_(-b(l))lambda ->Pi                    (4.4)
```

by R-275's full-escape theorem for every pure-top joining.  This is an
ordinary limit in `l` **after** `lambda` has already been constructed.

Equivalently, on the centered top sector,

```text
C_(Q_l)->0                         weakly,            (4.5)
C_(Q_l)^*C_(Q_l)=P                 for every l.       (4.6)
```

Choose `f` with `Cf!=0`.  Then

```text
C_(Q_l)f ->0 weakly,
||C_(Q_l)f||_2=||Cf||_2>0.                            (4.7)
```

Thus no norm compactness or hard factor is produced; the channel vector
simply escapes through an orthogonal/weakly-null orbit.

The original defect is still present under moving tests.  If

```text
int product_i f_i(x_i) dlambda=delta!=0,              (4.8)
```

then

```text
int f_0(x_0) product_(i=1)^s U^(b_i(l))f_i(x_i)
       dlambda^[Q_l]
 =delta.                                              (4.9)
```

Formula (4.4) concerns fixed tests.  Formula (4.9) moves the detector with
`l`; inserting those functions into mixing or exchanging (4.4) with the
original graph limit would be invalid.

### 4.2 The integer branch: the divisible hyperroot returns

In the first branch, replace

```text
n_i(m) by n_i(m)-a_i,
lambda by B_(-a)lambda.                               (4.10)
```

These are fixed coordinate shifts and preserve nonproductness and
pairwise separation.  For every fixed `q`, the new times are eventually
divisible by `q`.  Reindex the ordinary sequence so that at its `m`th term
all times are divisible by `Q_m`.

In a metric ultrapower their classes `H_i` therefore lie in

```text
D=intersection_(q>=1)q *Z.                            (4.11)
```

Every nonzero difference `H_i-H_j` is unlimited.  Exact division gives a
rational hyperpower action.  R-097 proves that on the separable factor
generated by the diagonal standard algebra,

```text
<S_t Df,S_u Dg>=1_(t=u)<f,g>                         (4.12)
```

for centered standard `f,g`.  Hence the diagonal orbit is the regular
representation of the rational parameter group and is discontinuous in
the Euclidean, finite-adelic, solenoidal, and profinite-flavored root
topologies.

The residue map itself sends every element of `D` to zero in `Zhat`.
Moreover the abstract profinite completion of a rational vector group is
trivial.  Thus the fully divisible branch is not a nontrivial continuous
profinite action waiting to be spatialized; profinite residue data have
already collapsed its rational directions.

With zero residue representatives one has `lambda^[q]=lambda` for every
fixed `q`, but (0.3) still takes `m->infinity` first.  Letting `q` grow,
using `U^q->0` weakly, or dividing the stage row by `Q_m` would exchange
limits.  Compatible roots are transformation identities, not identities
of higher correlations.

---

## 5. Rajchman coefficients cannot be profinitely continuous

The representation `(V_a)_(a in Z^s)` in (3.3) is a `C_0`
representation.  Indeed, for elementary tensors its matrix coefficients
are

```text
<V_a(tensor_j f_j),tensor_j g_j>
 =product_j <U^(a_j)f_j,g_j>.                         (5.1)
```

If `a` leaves finite sets, one coordinate escapes along every subsequence
after a further subsequence, and twofold mixing kills the corresponding
factor.  Finite-tensor approximation proves the claim for arbitrary
vectors.

Choose `f` with `xi=Cf!=0`.  Then

```text
phi(a)=<V_a xi,xi>                                   (5.2)
```

is a nonzero positive-definite function in `c_0(Z^s)`.  Herglotz gives a
finite positive measure `nu_xi` on `T^s`; the `c_0` property says that it
is Rajchman.

### Lemma 5.1 (profinite anti-continuity)

If `phi in c_0(Z^s)` has a continuous extension to `Zhat^s`, then

```text
phi=0.                                                (5.3)
```

#### Proof

Fix `a in Z^s` and a nonzero integer vector `v`.  The sequence

```text
a+l! v ->a                         in Zhat^s,          (5.4)
```

while it leaves every finite subset of `Z^s`.  A continuous extension
would therefore give

```text
phi(a)=lim_l phi(a+l!v)=0.                            (5.5)
```

for every integer `a`.  QED.

Since `phi(0)=||xi||_2^2>0`, its values cannot be evaluated at the
profinite limit of the residues by continuity.  Equivalently, continuous
positive-definite functions on the compact profinite completion are almost
periodic/torsion-spectral, whereas mixing supplies a `C_0` coefficient.
The two structures intersect only at zero on the centered space.

The same obstruction appears in operator form.  The residue phases in
(3.9) can converge profinitely while their matrix coefficients converge to
zero along escaping ordinary representatives.  Herglotz positivity does
not change the topology in which Fourier coefficients are continuous.

---

## 6. Power pushforwards add no spectral rigidity

Let `sigma` be a spectral probability for a centered `U`-cyclic vector and
put

```text
D_q(z)=z^q,
sigma_q=(D_q)_*sigma.                                 (6.1)
```

This is the spectral measure for the same vector under `U^q`.  For
`q'=dq`,

```text
sigma_q'=(D_d)_*sigma_q.                              (6.2)
```

Equation (6.2) holds for every unitary operator and every measure.  It is
not dilation invariance `sigma_q'=sigma_q`.

On the response support of `P=C^*C`, polar decomposition of the
intertwiner (3.7) gives the usual spectral inclusion

```text
sigma_resp << sigma^(*s).                            (6.3)
```

For `T^q`, the corresponding conclusion is just the pushforward

```text
(D_q)_*sigma_resp << [(D_q)_*sigma]^(*s).             (6.4)
```

because `D_q` commutes with convolution.  The entire all-`q` family
(6.4) is therefore already contained in (6.3).

R-341 gives a symmetric continuous purely singular Rajchman probability
`sigma` such that

```text
sigma equivalent sigma^(*n)          for every n>=2. (6.5)
```

For each `q`, `sigma_q` is again singular and Rajchman: `D_q` is a
finite-to-one Lipschitz map, and

```text
hat(sigma_q)(k)=hat(sigma)(qk)->0.                    (6.6)
```

Pushing (6.5) through `D_q` gives

```text
sigma_q equivalent sigma_q^(*n)       for every q,n. (6.7)
```

The family also has the exact coherence (6.2).  Thus even convolution
**equivalence**, for every depth and every power, is compatible with pure
singularity and Rajchman mixing.  The associated Gaussian automorphism in
R-341 is mixing and zero entropy.  This is a spectral/dynamical stress, not
a graph-joining counterexample.

If one also imports Host's necessary nonzero absolutely continuous
component for a hypothetical least-order failure, use R-341's mixed
measure

```text
sigma_a=a m_Haar+(1-a)sigma,           0<a<1.         (6.8)
```

instead.  It is Rajchman, has both Haar and singular components, and is
equivalent to all its convolution powers; all power pushforwards retain
the same conclusion.  Thus the known absolutely continuous component does
not turn (6.2)--(6.4) into Haar equality.

Uniform Radon--Nikodym bounds or literal equality with a convolution power
would be stronger, but neither follows from (3.4)--(3.7).  Even obtaining
a Lebesgue component would not spatialize a factor or a homoclinic
symmetry; R-216's horocycle stress has pure countable Lebesgue spectrum,
zero entropy, and the opposite spatial behavior.

---

## 7. Explicit coherent joining stress

Let `(X,mu,T)` be the fair Bernoulli shift on `{+-1}^Z`.  On `X^r`, take
the joining `eta_rho` obtained independently at each ordinary time from

```text
P(Y_0=y_0,...,Y_(r-1)=y_(r-1))
 =2^(-r)(1+rho product_i y_i),       0<|rho|<1.       (7.1)
```

Then:

```text
eta_rho in P_r,
eta_rho!=Pi,
eta_rho is invariant under the diagonal Bernoulli shift,             (7.2)
```

and its density is strictly positive relative to the rolewise product.
For arbitrary `alpha_i in Zhat` and any compatible representatives, define

```text
eta_rho^[q]=B_(-r(q))eta_rho.                         (7.3)
```

Equations (2.1)--(3.9) hold literally with `lambda` replaced by
`eta_rho`.  Its one-time top response is nonzero and has constant soft
Gram `P`; along every escaping balanced residue vector,

```text
eta_rho^[Q]->Pi,
C_Q->0 weakly,
C_Q^*C_Q=P!=0.                                       (7.4)
```

The nonproduct detector is recovered by the moving time shifts in (4.9).
This is a standard common-`T` self-joining stress, stronger than an
arbitrary abstract coupling.

It is not an off-diagonal graph cluster of its Bernoulli marginal:
Bernoulli shifts are mixing of all orders.  The missing datum is exactly
the singular passage from diagonal graph joinings to the pure-top
boundary.

Two predecessor universality results show why finite residue refinements
do not repair that datum.

1. R-134 realizes every prescribed finite affine/tensor-simplex diagram,
   including fixed integer affine offsets, to arbitrary accuracy in an
   invertible mixing finite-state Markov `Z`-system with arbitrarily
   separated sampling powers.  The system and sampling homomorphism vary
   with the diagram.
2. R-287 realizes every finite rational-root and central-line diagram by a
   primitive mixing cyclic microstate with exact additive/root identities,
   and embeds an exhaustive rational action weakly into a hyperpower of
   one fixed all-orders-mixing transformation.  Its root observable is a
   moving sequence at distance `1/2` from every diagonal event.

Hence all finite carry identities, signed residues, power roots,
positivity tables, and Herglotz matrices are compatible with a soft top
defect.  The unproved upgrade is the diagonal-root/fixed-observable
condition.  By R-287, making that upgrade while retaining the defect is
already a multiple-mixing obstruction, not a compactness lemma.

---

## 8. Why neither branch closes the bad row

The residue dichotomy may look like a proof by cases, but each case loses
the defect in a different quantifier.

### Noninteger profinite difference

One has the genuine fixed-joining limit

```text
lim_(Q->infinity) B_(-b(Q))lambda=Pi.                 (8.1)
```

The original graph construction is

```text
lambda=lim_(m->infinity)B_(n(m))Delta.                (8.2)
```

Combining them at `Q=Q(m)` would test (8.2) with the moving coordinate
functions `U^(b_i(Q(m)))f_i`.  Ordinary weak convergence in (8.2) is not
uniform over those tests.  The conserved norm in (4.6)--(4.9) proves that
this is not a removable technicality.

### Integer profinite differences

After fixed recentering, for every fixed `q`,

```text
lambda=lim_(m->infinity)
 Law(((T^q)^(n_i(m)/q)x)_i).                          (8.3)
```

The modulus is fixed before `m->infinity`.  Choosing a growing divisor
`Q_m`, or using that `U^q->0` as `q->infinity`, reverses the order of
limits.  R-097's regular rational action gives an exact model of the
resulting discontinuity.

Thus the first branch has fixed-test product convergence with a moving
witness, and the second has exact roots with no parameter continuity.
Neither supplies a fixed bounded observable whose lower-order separated
correlation is nonzero.

---

## 9. Exact frontier and theorem-strength classification

### Strongest proved statements

1. Simultaneous ordinary residue extraction and the powered cluster formula
   (1.7) for every fixed `q`.
2. The divisor carry cocycle, gauge law, and channel phase identities
   (2.1)--(3.9).
3. The integer-or-escape dichotomy and the weak-null/fixed-Gram conclusion
   (4.4)--(4.7).
4. Profinite anti-continuity of every nonzero mixing/Herglotz coefficient,
   Lemma 5.1.
5. Redundancy of all power-pushforward spectral inclusions and the singular
   Rajchman all-`q` stress (6.5)--(6.7).

### Exact unresolved step

A successful use of residues would need an identity peculiar to the
**same fixed diagonal observable** which does one of the following:

```text
turns the moving detector in (4.9) into one fixed detector;
makes one nonzero C_0 top coefficient profinitely continuous;
gives a gauge-invariant equality, rather than conjugacy, between C_q's;
or supplies uniform spectral density control across unbounded q.       (9.1)
```

The second possibility is impossible for ordinary mixing coefficients by
Lemma 5.1.  The first or third would align a nonproduct graph boundary
across powers and is an order-reduction theorem.  The fourth is not present
in the channel isometries and is refuted at measure-class level by R-341.

### Strength classification

Residue stabilization, power reformulation, and spectral pushforward are
strictly weaker than the conjecture and completely proved.  Turning any of
them into a fixed-observable nonzero lower-order correlation would prove a
least-order descent and is theorem-strength.  The noisy-parity joining,
R-097 isolated scale, R-287 weak cyclic ultralift, and R-341 singular
Rajchman measure answer all weaker abstract, root, finite-microstate, and
spectral formulations without claiming a `Z`-counterexample.

---

## 10. Quantifier, sign, and circularity audit

1. The joining limit is ordinary.  Residues are stabilized by nested
   subsequences followed by one ordinary diagonal subsequence; convergence
   of the already selected joining is preserved.
2. Formula (1.7) fixes `q` before taking `m->infinity`.  No uniformity in
   `q` or in the quotient row is asserted.
3. All times may be negative and interlaced.  Common translation sets
   `n_0=0`; congruence, balanced representatives, and quotient integers
   handle both signs.
4. The representatives `r_i(q)` are not canonical.  Every claimed
   cross-`q` identity includes its gauge transformation.
5. The limit `lambda^[Q]->Pi` is taken after `lambda` is fixed.  It is not
   exchanged with the graph limit defining `lambda`.
6. The detector in (4.9) is explicitly moving and is never inserted into
   mixing.  It is used only to show why fixed-test convergence does not
   remove the defect.
7. `C_q^*C_q=P` is a unitary-conjugacy identity, not norm convergence or a
   compactness statement.  Weak convergence with fixed norm is allowed in
   a separable Hilbert space.
8. Herglotz is applied to a genuine positive-definite coefficient of the
   `Z^s` remote action.  No higher correlation is silently declared
   positive definite.
9. The Brown/Gaussian, noisy-parity, affine-microstate, and weak-ultralift
   models are stresses for stated packages.  None is called an
   off-diagonal counterexample for one fixed observable.
10. The argument treats every finite `r`; it does not prove only a triple
    or an arithmetic-progression configuration.

**Status.**  Profinite residue coherence yields an exact gauge/carry system
and a sharp integer-versus-escape dichotomy.  In the escape branch the
joining becomes product only against fixed tests while its top energy moves
weakly to infinity; in the integer branch one recovers the discontinuous
divisible-root action.  Power-dilation and Rajchman/Herglotz data therefore
do not force the original pure-top joining to be product.
