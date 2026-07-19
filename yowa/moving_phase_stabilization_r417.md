# R-417: moving phase selectors, fixed-test stabilization, and the no-spectral-gap boundary

## 0. Scope and outcome

R-415 shows that a nonattenuating physical face selector cannot have fixed
measurable complexity.  Literal orbit transports kill every branch with a
nonzero address lag, while tall Rokhlin towers simulate any prescribed
finite cyclic diagram.  This note asks whether the remaining moving
selectors can nevertheless be stabilized by using three pieces of data
which are special to the multiple-mixing problem:

```text
one fixed bad tuple of observables,
one fixed separated row sequence,
prefix coherence through the all-depth hierarchy.                 (0.1)
```

There are five exact conclusions.

1. **Fixed-test stabilization is quantitative.**  If bounded vectors
   `z_m` satisfy

   ```text
   ||Uz_m-lambda z_m||_2->0
   ```

   in a mixing system, then they become orthogonal to every fixed centered
   `h`.  An explicit estimate uses only one ordinary two-point mixing
   threshold for `h`, chosen before `m`.  Therefore a nonzero correlation
   with one fixed `h`, or with an `L2`-precompact family, produces a genuine
   eigenfunction and is impossible.
2. **The fixed bad row is not a fixed test.**  A fixed product observable
   on the limiting joining pulls back to a moving full-row function
   `H_m`.  Its spectral measures converge ordinarily to the spectral
   measure in the cluster joining.  A nonzero invariant component there
   gives an atom at `1` in the limiting spectral measure and produces
   norm-nonvanishing approximate invariant vectors in the source.  These
   vectors converge weakly to zero and need not stabilize strongly.  Their
   fixed-lag self-correlations are still order-`r` correlations along the
   original bad row, so lower-order mixing gives no uniform mean-ergodic
   rate.
3. **Kadison hardening does not add compactness.**  Near equality for a
   finite root-of-unity address can be rounded quantitatively to an
   approximate finite selector with the correct law and the same approximate
   equivariance.  Stabilization follows only if that selector has a fixed
   `L2` footprint.  The Bernoulli moving-majority centralizer has exact
   multiplicative-domain equality, one fixed graph-cylinder address, and
   no strongly convergent selector subsequence.
4. **Summable prefix coherence would close the selector route.**  If
   `A_d:X->Z/r^dZ` are asymptotically equivariant and the errors in
   `A_(d+1) mod r^d=A_d` are summable, then their corrected inverse limit
   is an exact nontrivial invariant/eigen factor.  A mixing transformation
   cannot admit it.  Exact source-level prefix coherence is the special
   case with zero error.
5. **The threshold is sharp at the rate-free level.**  Tall towers give
   exact uniform, exactly prefix-coherent cyclic labels at every finite
   stage with arbitrarily small equivariance and finite-diagram error, but
   no summable metric coupling between different stages.  Consecutive
   Bernoulli majorities have coherence errors tending to zero but with a
   divergent sum.  Thus `kappa_d->0` cannot replace summability.

The surviving missing property is now precise.  The joining hierarchy has
exact prefix maps **after taking its graph limits**, but no argument pulls
those maps back to one source-space family with summable metric errors.
The fixed bad observable controls a moving full-row test, not a fixed
source test.  Obtaining either source-level summable coherence or one fixed
nonzero footprint would give a contradiction below; neither follows from
ordinary twofold mixing, Kadison equality, or the certified face identities.

---

## 1. Quantitative stabilization against a fixed test

Let `U` be the Koopman unitary of a mixing probability automorphism `T`.
For centered `h in L2(mu)` define its ordinary mixing tail

```text
rho_h(q)=sup_(|n|>=q)|<h,U^n h>|.                         (1.1)
```

Then `rho_h(q)->0`.

### Proposition 1.1 (twisted fixed-test estimate)

Let `|lambda|=1`, let `||z||_2<=C`, and suppose

```text
||Uz-lambda z||_2<=epsilon.                              (1.2)
```

For every positive integers `q,M`,

```text
|<z,h>|
 <=C (||h||_2^2/M+rho_h(q))^(1/2)
   +(q(M-1)/2)epsilon ||h||_2.                           (1.3)
```

#### Proof

Iteration of (1.2) gives

```text
||U^(jq)z-lambda^(jq)z||_2<=jq epsilon.                 (1.4)
```

Average the unitary identities
`<z,h>=<U^(jq)z,U^(jq)h>` after multiplying by the unit scalar which
cancels `lambda^(jq)`.  The accumulated error is at most

```text
M^(-1)sum_(j<M)jq epsilon ||h||_2
 =(q(M-1)/2)epsilon||h||_2.                             (1.5)
```

The remaining inner product is with the twisted average

```text
M^(-1)sum_(j<M) overline(lambda)^(jq)U^(jq)h.           (1.6)
```

Its squared norm is at most

```text
||h||_2^2/M+(M-1)rho_h(q)/M
 <=||h||_2^2/M+rho_h(q),                                (1.7)
```

because every off-diagonal difference has modulus at least `q`.  Apply
Cauchy--Schwarz.  QED.

The order of choices is legal and important:

```text
fix h and eta;
choose q with rho_h(q) small;
choose M large;
only then choose m with qM epsilon_m small.             (1.8)
```

### Corollary 1.2 (fixed-footprint stabilization)

Suppose `||z_m||_2<=C` and

```text
||Uz_m-lambda z_m||_2->0.                               (1.9)
```

Then `<z_m,h>->0` for every fixed centered `h`.  The same conclusion holds
for tests `h_m` lying in one `L2`-precompact set.  Consequently, if

```text
limsup_m |<z_m,h>|>0                                   (1.10)
```

for one fixed `h`, a weak cluster point of `z_m` is a nonzero
`lambda`-eigenfunction.  This contradicts mixing (and, for `lambda=1`,
ergodicity after centering).

#### Proof

Apply (1.3) in the order (1.8).  For a precompact family, cover it by
finitely many `L2` balls and use `||z_m||_2<=C`.  Alternatively take a
strongly convergent subsequence of the tests.  If (1.10) holds, weak
compactness gives a nonzero weak limit; (1.9) passes to the weak limit and
makes it an eigenfunction.  QED.

For a selector `B_m` of asymptotic mass `a`, take

```text
z_m=1_(B_m)-mu(B_m).
```

Then

```text
||Uz_m-z_m||_2^2=mu(B_m triangle T^(-1)B_m).          (1.11)
```

Thus every nontrivial almost-invariant selector in an ergodic `Z`-system
must escape every fixed source test.  This is weak triviality with a fully
exposed twofold-mixing threshold, not strong triviality.

---

## 2. The fixed bad observable produces a moving spectral atom

Let

```text
Phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
Delta_m=(Phi_m)_*mu ->lambda,                           (2.1)
```

where all pairwise differences escape, and let
`S=T^(times r)` on `X^r`.  Fix one bounded finite-rectangular function
`F` from a countable determining algebra chosen invariant under all
integer `T`-translates; it may be a product of the original fixed witnesses or a
fixed finite approximation to an invariant component test.  Put

```text
a_m=int F dDelta_m,          a=int F dlambda,
H_m=(F-a_m) o Phi_m,         H=F-a.                    (2.2)
```

### Proposition 2.1 (ordinary spectral convergence)

Let `sigma_m` be the `U`-spectral measure of `H_m` and let `sigma_lambda`
be the `S`-spectral measure of `H` in `L2(lambda)`.  Then

```text
sigma_m ->sigma_lambda       weakly on the circle.      (2.3)
```

Moreover,

```text
sigma_lambda({1})
 =||E_lambda(H|I_S)||_2^2,                              (2.4)
```

where `I_S` is the invariant sigma-algebra of the cluster joining.

#### Proof

For every fixed signed `k`, equivariance `Phi_m T=S Phi_m` gives

```text
<H_m,U^kH_m>
 =int overline(F-a_m)(F-a_m)oS^k dDelta_m.              (2.5)
```

The integrand is one fixed finite rectangular function after expanding
`F`; graph convergence and `a_m->a` make (2.5) converge to the corresponding
`lambda` coefficient.  Hence all Fourier coefficients, including the total
mass, converge.  Trigonometric-polynomial density gives (2.3).  Formula
(2.4) is the spectral theorem: the atom at `1` is the squared norm of the
projection onto the fixed subspace of `S`.  QED.

This is an ordinary, not ultrafilter, limit.  It also records the precise
limit-order obstruction: every `sigma_m` is continuous on `L2_0(mu)` when
`T` is mixing, but their weak limit may acquire an atom at `1`.

### Proposition 2.2 (slow invariant vectors tied to the fixed row test)

Assume

```text
b:=||E_lambda(H|I_S)||_2^2>0.                           (2.6)
```

There are integers `L_m->infinity`, chosen as a slow step function after
the fixed-`L` graph convergence thresholds, such that

```text
q_m=L_m^(-1)sum_(k=0)^(L_m-1)U^kH_m                  (2.7)
```

satisfies

```text
liminf_m||q_m||_2^2>=b,
||Uq_m-q_m||_2<=2 sup_j||H_j||_2/L_m->0.              (2.8)
```

The choice may simultaneously enforce

```text
3L_m<min_(i!=j)|n_i(m)-n_j(m)|.                        (2.9)
```

#### Proof

By the mean ergodic theorem in `(X^r,lambda,S)`,

```text
||L^(-1)sum_(k<L)S^kH||_2^2 ->b.                       (2.10)
```

Choose `ell_j->infinity` so that the left side is at least `b-1/j`.
For each fixed `ell_j`, (2.5) for the finitely many lags
`|k|<ell_j` gives a graph threshold after which the corresponding source
norm differs by at most `1/j`.  Wait also until the row gap exceeds
`3ell_j`, and hold `L_m=ell_j` until the next threshold is licensed.  This
proves the norm bound and (2.9).  Finally,

```text
(U-I)q_m=(U^(L_m)H_m-H_m)/L_m,                        (2.11)
```

which gives (2.8).  QED.

The threshold may be enlarged exactly as in R-389/R-410.  Before licensing
`ell_j`, wait until the row has passed the first `j` entries of the complete
lower-order block-mixing table, the fixed finite-generator cylinder
thresholds, and the required Fannes tolerance.  All of these are finite
conditions while `ell_j` is frozen.  This does not change (2.8).  It also
does not control (2.15), whose coefficients remain at the failed order.

Since the `q_m` are centered and approximately invariant, they converge
weakly to zero in the source by Proposition 1.1, although their norms stay
positive.  No strongly convergent subsequence exists.  Thus one fixed
joining observable and one fixed row sequence do produce a canonical
moving approximate invariant sector, but not a fixed source factor.

There is also a direct converse estimate.  Let `E_tau` be the spectral
projection of `U` onto `{z:|z-1|<tau}`.  If `||z_m||_2<=1`,
`||(U-I)z_m||_2<=epsilon_m`, and

```text
|<z_m,H_m>|>=eta,                                     (2.12)
```

then

```text
||E_tau H_m||_2>=eta-epsilon_m||H_m||_2/tau.          (2.13)
```

Indeed `||(I-E_tau)z_m||_2<=epsilon_m/tau`; split the
inner product.  Hence a retained selector forces low-frequency spectral
mass of the moving full-row payload.  It does not force a source eigenvalue.

### 2.3 Why lower-order mixing does not make (2.7) uniform

For a pure fixed witness

```text
F(x_0,...,x_(r-1))=product_(i<r)f_i(x_i),
F_m=product_(i<r)U^(n_i(m))f_i,                       (2.14)
```

one has, for each fixed `k`,

```text
<F_m,U^kF_m>
 =int product_(i<r) U^(n_i(m))
       (overline(f_i) U^k f_i) dmu.                   (2.15)
```

This is another order-`r` correlation along the same moving row, with
observables fixed only after `k` is fixed.  Mixing through order `r-1`
does not control it.  Therefore the fixed-test threshold `rho_h(q)` from
Section 1 has no uniform analogue for the family `(F_m)`.  Taking the
mean-ergodic limit in `L` for each fixed `m` first kills (2.7); taking the
graph limit at each fixed `L` first retains (2.10).  This is exactly the
ordinary-limit ordering in R-121, now expressed as convergence of spectral
measures.

---

## 3. Kadison equality and quantitative finite-selector rounding

Let `G=Z/QZ`, let `chi(a)=exp(2pi i a/Q)`, and let `A` be uniform on `G`.
Let

```text
P:L^infinity(A)->L^infinity(Y,nu)                    (3.1)
```

be a normal state-preserving positive unital map.  Put

```text
z=P chi(A),
delta=1-||z||_2^2.                                    (3.2)
```

The fourth-law deficit is controlled exactly:

```text
delta<=1-int|z|^4dnu<=2delta,                         (3.2a)
```

because `(1-|z|^4)=(1-|z|^2)(1+|z|^2)`.  Thus near
`L2` equality also gives the near fourth-moment equality suggested by
R-412.  The issue below is not loss of this scalar law but lack of
compactness across the stage index.

Normality is used only to speak pointwise about the conditional
distribution of `A`; R-412 gives the exact algebraic conclusion at
`delta=0` without normality.

### Proposition 3.1 (rounding a near-Kadison address)

There is a measurable root-valued `z^sharp in {chi(a):a in G}` such that

```text
||z^sharp-z||_2<=sqrt(delta),                          (3.3)
```

and, for `1<=k<Q`,

```text
|int (z^sharp)^k dnu-int chi(A)^k dmu|
 <=2k sqrt(delta).                                    (3.4)
```

Consequently the law of the corresponding `G`-selector differs from Haar
in total variation by at most

```text
Q(Q-1)sqrt(delta)/2.                                  (3.5)
```

#### Proof

At `y`, write `p_y` for the conditional law of `chi(A)` and
`z(y)=int xi dp_y(xi)`.  Its conditional variance is

```text
int|xi-z(y)|^2dp_y(xi)=1-|z(y)|^2.                    (3.6)
```

Choose `z^sharp(y)` to be a nearest `Q`th root to `z(y)`.  Its squared
distance is at most the average in (3.6).  Integrating gives (3.3).

For `|u|,|v|<=1`, `|u^k-v^k|<=k|u-v|`.  Apply this first to
`z^sharp,z` and then inside `p_y` to `z,xi`; Cauchy--Schwarz and (3.6)
give (3.4).  Fourier inversion on `G`, followed by summation over its `Q`
atoms, gives (3.5).  QED.

If a target Koopman unitary `U` satisfies (with `lambda` a `Q`th root in
the selector application)

```text
||Uz-lambda z||_2<=iota,                               (3.7)
```

then

```text
||Uz^sharp-lambda z^sharp||_2<=iota+2sqrt(delta).      (3.8)
```

Thus Kadison norm retention can harden an address and preserve its finite
law, but it does not make the hardened selectors precompact.  Proposition
1.1 gives a contradiction only if some fixed centered `h` has a nonzero
correlation with `z^sharp`, or if the selectors already lie in a precompact
family.

At `delta=0`, Proposition 3.1 is the exact multiplicative-domain theorem:
`z` is root-valued and every polynomial law is preserved.  Section 6 gives
an example where this strongest endpoint holds at every stage and there is
still no stabilization.

---

## 4. Summable prefix coherence forces a genuine factor

Put `G_d=Z/r^dZ`, and let

```text
pi_d:G_(d+1)->G_d
```

be reduction modulo `r^d`.  Let `c_d in G_d` be compatible increments:
`pi_d(c_(d+1))=c_d`.  The cases relevant to physical addresses are
`c_d=0` (a static diagonal address) and `c_d=1` (a cyclic tower phase).

Let `A_d:X->G_d` be measurable and define

```text
kappa_d=mu{pi_d(A_(d+1))!=A_d},                       (4.1)

epsilon_d=mu{A_d o T!=A_d+c_d}.                       (4.2)
```

### Theorem 4.1 (summable-prefix stabilization)

Assume

```text
sum_(d>=1)kappa_d<infinity,       epsilon_d->0,        (4.3)
```

and that every `A_d` is uniform on `G_d`.  Then the system has a nontrivial
finite invariant factor if all `c_d=0`, and a nontrivial root-of-unity
eigenfunction otherwise.  In particular no mixing `T` admits (4.3).

#### Proof

For `D>d`, let `pi_d^D:G_D->G_d` be the composite prefix map.  The union
bound gives

```text
mu{pi_d^D(A_D)!=A_d}
 <=sum_(j=d)^(D-1)kappa_j.                             (4.4)
```

For each fixed `d`, the sequence `pi_d^D(A_D)` changes only on a summable
family of events.  By Borel--Cantelli it has an almost-sure eventual value;
call it `A_d^infinity`.  The variables `A_d^infinity` are exactly prefix
coherent.

Projection of (4.2) at depth `D` gives

```text
mu{pi_d^D(A_D)oT
       !=pi_d^D(A_D)+c_d}<=epsilon_D.                 (4.5)
```

Let `D->infinity`.  Almost-sure convergence at `x` and `Tx`, together
with `epsilon_D->0`, gives

```text
A_d^infinity oT=A_d^infinity+c_d       a.s.           (4.6)
```

In fact `A_d^infinity` is exactly uniform: every
`pi_d^D(A_D)` is uniform and convergence in probability on the finite set
`G_d` preserves its atom probabilities.  (The weaker coupling estimate
from (4.4) bounds its distance from the already uniform `A_d` by the prefix
tail.)  Hence it is nonconstant.  If `c_d=0`, it is a nontrivial invariant
finite factor.  If some `c_d!=0`, a character of `G_d` which is nontrivial
on `c_d` gives a nonconstant eigenfunction from (4.6).  QED.

The finite-depth quantitative precursor is useful.  For `D>d`,

```text
mu{A_d oT!=A_d+c_d}
 <=2sum_(j=d)^(D-1)kappa_j+epsilon_D.                  (4.7)
```

This follows by comparing `A_d` with `pi_d^D(A_D)` at `x` and at `Tx`.
Exact source-level prefix coherence has `kappa_d=0`, so any deeper
equivariance errors tending to zero make every fixed prefix exactly
equivariant.

The theorem is not obtained from joining-level prefix identities.  To use
(4.4), all `A_d` must live on the same source space with the displayed
metric coupling.  Weak convergence of separate graph rows gives no such
coupling.

---

## 5. Tall towers give the sharp finite-stage counterstress

The summability hypothesis in Theorem 4.1 cannot be replaced by a statement
about arbitrary finite prefixes.  Let `T` be any aperiodic nonatomic
probability automorphism.  Fix

```text
D>=1,        Q=r^D,        K>=1,        tau>0,
epsilon>0.                                                   (5.1)
```

Choose a multiple `H` of `Q` such that

```text
H>=max(4K/tau,16/epsilon^2),                           (5.2)
```

and a Rokhlin tower of height `H` whose complement has mass

```text
rho<=min(tau/2,epsilon^2/8).                           (5.3)
```

Label level `j` by `j mod Q`.  Partition the nonatomic complement into
`Q` sets of equal measure and give them the `Q` labels.  The resulting
map

```text
A_(D):X->Z/QZ                                         (5.4)
```

is exactly uniform.  Its prefixes

```text
A_(d)=A_(D) mod r^d,          1<=d<=D,                (5.5)
```

are exactly uniform and exactly coherent.

### Proposition 5.1 (quantified finite cyclic simulation)

For every `|n|<=K`,

```text
mu{A_(D)(T^n x)!=A_(D)(x)+n mod Q}
 <=rho+2K/H<=tau.                                     (5.6)
```

If `z_d=exp(2pi i A_d/r^d)` and
`lambda_d=exp(2pi i/r^d)`, then

```text
||Uz_d-lambda_d z_d||_2<=epsilon.                     (5.7)
```

Each pullback from the uniform finite label algebra is a state-preserving
star-homomorphism, so equality in Kadison is exact.

#### Proof

Phase arithmetic is exact on tower levels whose source and target remain
inside the tower.  The complement and the first/last `K` levels have total
mass at most `rho+2K/H`, proving (5.6).  For `n=1`, the two unit phases
differ only on a set of mass at most `rho+1/H`; hence

```text
||Uz_d-lambda_dz_d||_2^2<=4(rho+1/H)<=epsilon^2        (5.8)
```

by (5.2)--(5.3).  Uniformity follows because `H` is divisible by `Q` and
the complement was split equally.  QED.

Given any finite list of physical offsets and any finite depth, choose
`K` after seeing that list and then choose the tower height from (5.2).
Thus one fixed mixing Bernoulli shift, or any fixed aperiodic mixing system,
simulates every finite prefix with exact label law, exact within-stage
prefix coherence, exact multiplicativity, and arbitrarily small error.

What the construction does **not** give is a family across `D` satisfying

```text
sum_D mu{A_(D+1) mod r^D!=A_(D)}<infinity.             (5.9)
```

The towers are chosen after the current offsets and may move completely.
If (5.9) were imposed while the errors (5.7) tend to zero, Theorem 4.1
would produce a forbidden factor.  This is the exact cross-stage datum
which finite tower simulation omits.

---

## 6. Bernoulli majority: exact Kadison equality without stabilization

Let `(xi_t)_(t in Z)` be iid fair signs and put

```text
L_m=2m+1,
M_m=sign(sum_(t=-m)^m xi_t).                           (6.1)
```

The sign is well defined and fair.  For a signed integer `k`, if
`M_m oT^k!=M_m`, then the old odd sum has modulus at most `2|k|`.  Since
the largest atom of a length-`L_m` fair sign sum is at most
`sqrt(2/L_m)`,

```text
P(M_m oT^k!=M_m)
 <=(2|k|+1)sqrt(2/L_m).                                (6.2)
```

Thus `M_m` is a unit-norm mean-zero approximate invariant sequence.  It
has no strongly convergent subsequence: any strong limit would be a
nonzero invariant mean-zero function in the Bernoulli shift.

The failure of summability is explicit.  Enlarging the symmetric window by
one site at each end gives

```text
P(M_(m+1)!=M_m)
 =1/2 P{sum_(t=-m)^m xi_t=1}
 asymp 1/sqrt(2pi L_m).                                (6.3)
```

Hence the consecutive coherence errors tend to zero but their sum
diverges.  This proves that `kappa_d->0` alone cannot replace (4.3), even
for one binary prefix.

There is a stronger fixed-graph realization.  On the two-track Bernoulli
shift write points as `(a,b)` and let `s_t^(m)(b)` be the majority bit of
the second track on `[t-m,t+m]`.  Define the centralizer involution

```text
C_m(a,b)=(a xor s^(m)(b),b).                           (6.4)
```

For the one fixed graph-cylinder

```text
h((a,b),(a',b'))=(-1)^(a'_0 xor a_0),                 (6.5)
```

the graph pullback is exactly the majority sign:

```text
h o(Id,C_m)=(-1)^(s_0^(m)(b)).                         (6.6)
```

The pullback is a state-preserving star-homomorphism, so its Kadison defect
is exactly zero and the complete two-point law of `h` is retained.  Yet
(6.2) and the preceding no-strong-limit argument still apply.  On every
fixed graph cylinder of radius `R`, a union bound gives

```text
P{some |t|<=R has s_t^(m)!=s_0^(m)}
 <=(2R+1)^2 sqrt(2/L_m),                               (6.7)
```

and conditioning on any fixed `q<L_m` second-track bits changes the
fair-coin probability by at most

```text
(q+1)sqrt(2/(L_m-q)).                                  (6.7a)
```

Indeed at least `L_m-q` fair signs remain and the threshold moves by at
most `q`, so the same maximum-atom bound applies.  Therefore the graph joinings
converge to the equal mixture of the identity and global-flip graphs, and
the fixed cylinder (6.5) becomes its invariant component label.

This stress has all of the following simultaneously:

```text
one fixed mixing T,
one fixed graph observable h,
exact multiplicative-domain equality,
fixed finite-dimensional graph convergence,
a nontrivial almost-invariant selector with no strong limit.             (6.8)
```

It is still short of the target because `C_m` is a moving centralizer, not
a power `T^(n_m)`.  Thus cyclic-power provenance remains essential, but
Kadison equality and a fixed graph cylinder do not by themselves exploit
it.

---

## 7. The zero-entropy polynomial-phase test

R-410's irrational unipotent skew shift gives the opposite, bounded-
complexity outcome.  With `d=r-1`, its fixed coordinate phase satisfies

```text
Z_n=sum_(j<d)binom(n,j)x_j+binom(n,d)alpha,

sum_(i=0)^d(-1)^(d-i)binom(d,i)Z_(ia)=a^dalpha.       (7.1)
```

One fixed finite coordinate partition approximates all characters in
(7.1), so one fixed tuple has a top defect greater than `1/2` on every
dilated row.  But the fixed `(d-1)`st difference block gives

```text
G(Y_[0,d)) approx exp(2pi i x_(d-1)),

|Cov(G,overline(G oT^n))|>=1/2       for every n.     (7.2)
```

Thus the selector/payload really does stabilize to one fixed eigenfunction;
the twofold block-mixing threshold is infinite.  The symbolic entropy bound
`H(P_[0,L))=O(log L)` does not hide this compact factor.

This test confirms the positive side of Proposition 1.1 and R-360.  When
the recurrence, finite difference, or selector template has bounded fixed
complexity, it descends to a fixed factor and lower-order mixing excludes
it.  The genuine soft bad-row hierarchy has no bounded Bezout/recurrence
certificate; its full-row vectors instead occupy the moving spectral sector
of Section 2.

---

## 8. Exact frontier and theorem strength

The proved implications are

```text
fixed nonzero source footprint
  + approximate selector equivariance
       => forbidden fixed eigenfunction;                         (8.1)

summable source-metric prefix coherence
  + deeper equivariance error ->0
       => forbidden finite factor/eigenfunction;                  (8.2)

fixed cluster observable
  + nonzero invariant cluster projection
       => moving norm-nonvanishing approximate invariant source vectors.
                                                                  (8.3)
```

The last arrow cannot be upgraded to either of the first two with the
current identities.  The exact obstruction is visible in four equivalent
forms.

1. The selector pullbacks are weakly zero against every fixed source test.
2. Their retained test is the moving full-row payload `H_m`; equation
   (2.15) shows that its fixed-lag correlations remain order `r`.
3. Exact face-prefix maps live in different limiting joining spaces; no
   summable source coupling such as (4.1) has been produced.
4. Mixing has no spectral gap: tall towers and majority selectors realize
   approximate invariant phases with arbitrarily slow metric motion.

A theorem supplying either a fixed `L2` footprint or summable pullback
coherence from the one-`T` off-diagonal origin would be a genuine new
order-descent mechanism and, by Sections 1 and 4, would finish this selector
branch.  Merely asserting prefix coherence in the limiting face category,
or applying Kadison separately at every depth, does not supply that theorem.

## 9. Quantifier, error, and signed-time audit

1. Proposition 1.1 chooses the twofold-mixing threshold for one fixed `h`
   before the approximate eigenvector index varies.  It uses ordinary
   convergence only.
2. Proposition 2.2 freezes each averaging length before waiting for graph
   convergence at its finitely many lags.  Condition (2.9) keeps every role
   window disjoint.  No uniform mean-ergodic rate is assumed.
3. The tower height in (5.2) is chosen after one finite offset bound `K`.
   No conclusion for moving unbounded offsets is inferred from one tower.
4. The Bernoulli centralizer example is an adversarial stress, not an
   off-diagonal power joining.  The polynomial skew shift is not mixing.
5. Arbitrary signed rows are handled by a common translation.  All graph
   and spectral formulas depend only on pairwise differences and fixed
   signed shifts `k`.
6. No subsequential, Cesaro, or density-one conclusion is substituted for
   the required ordinary multiple-correlation limit.  The Cesaro averages
   in (2.7) are internal diagnostic vectors, not the target convergence.
