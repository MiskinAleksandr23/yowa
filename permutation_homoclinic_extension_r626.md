# R-626: permutation-completed Cartesian extensions and the Markov-homoclinic frontier

**Status:** completed independent audit; exact positive criterion and exact
no-go boundary for all permutation/wreath constructions considered (2026-07-15
UTC).  No unrestricted multiple-mixing theorem is claimed.

## 0. Verdict

Let `T` be an arbitrary invertible mixing probability automorphism.  There
are two easy constructions, but they lie on opposite sides of the desired
conclusion.

* The countable generalized shift has an ergodic strong homoclinic group.
  Every power cocycle on an infinite coordinate orbit is a gauge coboundary,
  so this construction is just a Bernoulli shift in disguised coordinates.
  It does not retain an arbitrary `T` as a factor.
* A pinned coordinate, an unequal-power product, `T x Bernoulli`, or the
  distinguished coset in a coinduced action retains `T` as an exact factor
  and remains mixing.  All evident homoclinic permutations live on the
  moving coordinates and fix the pinned factor.  A permutation which moves
  the pinned coordinate has conjugates converging weakly to an independent
  resampling kernel, not strongly to the identity.

The distinction is exact.  For

```text
S_p = product_(j in I) T^(p_j),
(P_sigma y)_k = y_(sigma^(-1)k),
```

one has

```text
(S_p^(-n) P_sigma S_p^n y)_k
 = T^[n(p_(sigma^(-1)k)-p_k)] y_(sigma^(-1)k).          (0.1)
```

On cylinders, every unequal-profile edge in (0.1) converges to a fresh
`mu`-sample.  Equal-profile edges remain deterministic copies.  Thus the
weak operator limit is a Markov copy/resampling kernel.  It is the identity
only for the identity permutation.  In particular, weak convergence caused
by twofold mixing must not be upgraded using the fact that a weak unitary
limit equal to `I` is strong: the limit here is nonunitary and is not `I`.

There is a more structural obstruction which covers cocycles and full-group
couplings, not just products.  If

```text
pi:(Y,nu,S) -> (X,mu,T)
```

is an exact factor and `R` is strongly homoclinic for `S`, then the
compression

```text
K_R = J^* U_R J,       Jf=f compose pi,                (0.2)
```

is a bistochastic Markov operator satisfying

```text
U_T^(-n) K_R U_T^n -> I strongly.                      (0.3)
```

If the homoclinic group upstairs is ergodic, the adjoint-closed family
`{K_R}` has only constants as common fixed vectors.  Theorem 3.1 below
proves directly, using a common-source coupling, that such a family of
Markov operators already forces `T` to mix of all orders.  Multiplicativity
of `K_R` is not needed.  Consequently, a successful universal extension is
not a free Bernoulli enlargement: after compression it has already produced
the missing all-orders-mixing mechanism on the original system.

The strongest surviving constructions are therefore:

```text
exact factor + mixing + exact reflection of every mixing order
    (unequal nonzero power products, pinned shifts, coinduction),

or

ergodic strong homoclinic group
    (unpinned generalized/Bernoulli shifts),
```

but none of the audited functors supplies both properties for arbitrary
`T`.  Polish permutation completion, role-dependent rematching, fixed orbit
full-group maps, and value-gated coordinate couplings do not bridge this
gap.

---

## 1. Conventions and the theorem that may actually be used

All spaces are standard probability spaces.  Use the genuine unitary
representation convention

```text
U_A f = f compose A^(-1),       U_A U_B = U_(AB).       (1.1)
```

Strong convergence of automorphisms means strong operator convergence of
their Koopman unitaries.  Define the one-sided strong homoclinic group by

```text
H^+(T)={R: U_(T^(-n)RT^n) -> I strongly as n->+infinity}.
                                                               (1.2)
```

Changing every sign gives the opposite convention.  Since all mixing rows
below are allowed to have arbitrary signs, the choice is immaterial, but it
must be held fixed inside a computation.

An action of a group `G <= Aut(X,mu)` is ergodic when every set fixed by all
members of `G` is null or conull, equivalently

```text
intersection_(R in G) ker(U_R-I) = constants.          (1.3)
```

### Theorem 1.1 (precise strong-homoclinic criterion)

If `H^+(T)` acts ergodically, then `T` is mixing of every finite order.

More sequence-specifically, let `P` be an unbounded subset of the positive
integers and

```text
H_P(T)={R: U_(T^(-n)RT^n)->I strongly, n in P, n->infinity}.
                                                               (1.4)
```

Suppose `H_P(T)` is ergodic and, for some arrays
`d_1(m),...,d_k(m) in P`, the remote `k`-role graph marginals tend to
`mu^k`.  Then adding the anchor role also gives the product limit.

#### Proof

Write the graph law with the largest time as anchor, so after a common time
translation it has the form

```text
lambda_m=Law(x,T^(-d_1(m))x,...,T^(-d_k(m))x),
d_i(m)->+infinity.                                    (1.5)
```

For every `R`, changing the source from `x` to `Rx` gives exact
invariance of `lambda_m` under

```text
R x (T^(-d_1)RT^(d_1)) x ... x
      (T^(-d_k)RT^(d_k)).                              (1.6)
```

(Replacing `R` by `R^(-1)` changes no group.)  Strong convergence of every
remote conjugate and a one-coordinate-marginal telescoping argument show
that every cluster joining `lambda` is invariant under

```text
R x Id x ... x Id,       R in H_P(T).                  (1.7)
```

The remote marginal is `mu^k` by hypothesis.  Conditional expectations of
remote functions onto the anchor are fixed by the group in (1.7), hence
constant by ergodicity.  Therefore `lambda=mu^(k+1)`.

For the first assertion, start with `k=1` and induct.  Given an arbitrary
pairwise-separated signed row, pass to one of finitely many subsequences on
which the role order is fixed and anchor at its largest time.  All `d_i`
in (1.5) then tend to positive infinity, while the remote row remains
pairwise separated.  Induction applies.  Every subsequence has only the
product cluster, so the original row converges to product.  QED.

The hypotheses are individual strong convergence along every displacement
appearing in the row and ergodicity of the same common group.  A large
centralizer, diagonal permutation ergodicity, or a weakly homoclinic Cesaro
average is not this hypothesis.

### 1.2 What the weak homoclinic theorem does not say

The weak homoclinic group is usually defined by

```text
WH(T)={R:(1/N)sum_(n=1)^N U_(T^(-n)RT^n)->I strongly}.
                                                               (1.8)
```

Even ergodicity of `WH(T)` does not imply ordinary mixing: weakly mixing
nonmixing Gaussian actions can have ergodic weak homoclinic group.  For a
fixed test, (1.8) gives small mean-square displacement on average in `n`.
It gives neither convergence at a prescribed sparse sequence nor uniformity
on the moving tests produced by an off-diagonal row.  Averaging (1.6) gives
a synchronous average of a product, not a product of coordinate averages.

Thus an ergodic `WH(S)` in an extension is not, without an additional
uniform or sequence-specific hypothesis, sufficient to deduce ordinary
multiple mixing of `S` or of its factor.  The strong theorem above is the
one used in this report.

---

## 2. Exact factors compress homoclinicity

Let `pi:Y->X` be a factor:

```text
pi compose S = T compose pi.                           (2.1)
```

The isometry `J:L2(X)->L2(Y)`, `Jf=f compose pi`, satisfies

```text
U_S J=J U_T,       J^*U_S^a=U_T^aJ^*  (a in Z).        (2.2)
```

The second identity uses that the factor subspace is reducing for the
invertible unitary `U_S`.

### Lemma 2.1 (compression, with orientation)

For `R in Aut(Y,nu)` put

```text
K_R=J^*U_RJ.                                           (2.3)
```

Then `K_R` is positive, unital, contraction-valued, and its adjoint is
unital; hence it is a bistochastic Markov operator.  Moreover

```text
J^* U_(S^(-n)RS^n) J
   =U_T^(-n) K_R U_T^n.                                (2.4)
```

In particular, `R in H^+(S)` implies (0.3).

If `K_R=I`, then `R` fixes the factor algebra pointwise.  Indeed, for every
`f in L2(X)`,

```text
||U_RJf-Jf||_2^2
 =2||f||_2^2-2 Re <K_Rf,f>=0.                          (2.5)
```

Finally,

```text
K_R^*=K_(R^(-1)).                                      (2.6)
```

#### Proof

Positivity and preservation of `1` follow by compressing the Koopman
operator and using `J1=1`; the same argument for `R^(-1)` gives the adjoint
statement.  Equations (2.2) and the representation law in (1.1) give
(2.4).  Equations (2.5) and (2.6) are immediate.  QED.

### Corollary 2.2 (ergodicity also compresses)

If a subgroup `G<=H^+(S)` acts ergodically on `Y`, then

```text
intersection_(R in G) ker(K_R-I)=constants.            (2.7)
```

The same is true with every `K_R` replaced by `K_R^*`.

Indeed, equality `K_Rf=f` makes (2.5) zero, so `Jf` is fixed by every
`R`.  Adjoint closure follows from (2.6).

This already shows why vertical Bernoulli symmetries are insufficient: all
their compressions equal `I`, so all base functions remain invariant.

---

## 3. Markov kernels: multiplicativity is not the missing escape

A bistochastic Markov operator on a standard probability space has a kernel
representation

```text
Kf(x)=integral f(x') q(x,dx'),
mu(dx)q(x,dx') has both marginals mu.                  (3.1)
```

Call a family `Kcal` strongly homoclinic if

```text
U_T^(-n) K U_T^n -> I strongly for every K in Kcal.    (3.2)
```

### Theorem 3.1 (Markov-homoclinic multiple mixing)

Suppose `Kcal` is an adjoint-closed family of bistochastic Markov operators,
(3.2) holds, and

```text
intersection_(K in Kcal) ker(K-I)=constants.           (3.3)
```

Then `T` is mixing of all orders.

#### Proof: the shared-source coupling

Use the graph law (1.5), and fix `K in Kcal` with kernel `q`.  Since the
second marginal in (3.1) is `mu`, for bounded `f_i` the original graph
integral equals

```text
integral mu(dx)q(x,dx')
  f_0(x') product_(i=1)^k f_i(T^(-d_i(m))x').          (3.4)
```

Compare (3.4) with

```text
integral mu(dx)q(x,dx')
  f_0(x') product_(i=1)^k f_i(T^(-d_i(m))x)

=integral Kf_0(x) product_(i=1)^k
                    f_i(T^(-d_i(m))x) dmu(x).          (3.5)
```

Telescope the remote factors.  The `i`th error is bounded by the other
`L-infinity` norms times

```text
[ integral |f_i(T^(-d_i)x')-f_i(T^(-d_i)x)|^2
             mu(dx)q(x,dx') ]^(1/2).                  (3.6)
```

The square of (3.6) is

```text
2||f_i||_2^2
 -2 Re <U_T^(-d_i) K U_T^(d_i) f_i,f_i>,              (3.7)
```

which tends to zero by (3.2).  Hence every cluster joining `lambda`
satisfies

```text
lambda(f_0 tensor F)=lambda(Kf_0 tensor F),
K in Kcal.                                             (3.8)
```

If `h(x_0)` is the conditional expectation of a bounded remote function
`F` onto the anchor, (3.8) says `K^*h=h`.  The family is adjoint-closed, so
(3.3) makes `h` constant.  As in Theorem 1.1, induction supplies the
product remote marginal and then the full product.  QED.

No multiplicative identity `K(fg)=K(f)K(g)` was used.  What *is* essential
is that all roles in (3.4) use the same sampled source `x'`.  Applying
independent copies of `q` to the roles would destroy the exact equality
between the graph law generated by `x` and the graph law generated by
`x'`.  For a deterministic automorphism this common randomness is hidden
because `x'` is a function of `x`; for a Markov kernel it must be written
explicitly.

Combining Lemma 2.1, Corollary 2.2, and Theorem 3.1 gives:

### Corollary 3.2 (the extension frontier)

If an exact extension of `T` has an ergodic strong one-sided homoclinic
group, then the compressed kernels alone prove that `T` mixes of all
orders.  In particular, constructing such an extension for every mixing
`T` is already a solution-strength step for the unrestricted Rokhlin
problem.

Of course one can also reach the same conclusion by applying Theorem 1.1
upstairs and passing to the factor.  The compression proof is stronger as
an audit: it identifies exactly what any cocycle, full-group, or hidden
fiber construction would have to manufacture downstairs.

### Lemma 3.3 (positive reverse intertwiners collapse)

Let `U=U_T` be weakly mixing on `L2_0`, and let `K` be a self-adjoint,
Hilbert-positive Markov operator.  If

```text
KU=U^(-1)K,                                            (3.9)
```

then `K=Theta`, the orthogonal projection onto the constants.

Indeed, (3.9) and its inverse form give `K^2U=UK^2`.  Since `K` is the
unique positive square root of `K^2`, functional calculus gives `KU=UK`.
Together with (3.9), this puts `ran(K)` inside
`ker(U-U^(-1))=ker(U^2-I)`.  Weak mixing leaves only the constants in that
kernel, and the Markov identity `K1=1` finishes the proof.

This lemma does not apply automatically to (2.3).  Every `K_R` is
order-positive, but it need not be self-adjoint or positive as a Hilbert
operator.  Even when `R` is an involution, compression makes `K_R`
self-adjoint but does not remove possible negative spectrum.  Nor does
homoclinicity imply the reverse intertwining relation (3.9).  Bernoulli
finite-site resampling kernels are Hilbert-positive and self-adjoint, but
they move covariantly to remote sites rather than reverse-intertwine.

The lemma closes a tempting symmetric subcase.  An involutive permutation
between `p` and `-p` profiles can implement time reversal, but its Koopman
operator is not Hilbert-positive.  After unequal-profile mixing, a positive
self-adjoint copy/resampling limit can satisfy (3.9) only when it has
already collapsed to `Theta`; the pinned-coordinate swap has exactly this
constants-projection compression.  Thus order positivity must not be
substituted for Hilbert positivity, and reverse intertwiners supply no
nontrivial kernel for (3.2).

---

## 4. Unequal-power Cartesian products

Let `I` be countable, choose nonzero integers `p_j`, and put

```text
(Y,nu)=product_(j in I)(X,mu),
(S_p y)_j=T^(p_j)y_j.                                  (4.1)
```

If `p_j0=1`, the projection `pi(y)=y_j0` is an exact `T`-factor.

### Lemma 4.1 (mixing and exact reflection)

For every finite `r>=2`,

```text
S_p is mixing of order r  iff  T is mixing of order r. (4.2)
```

In particular, twofold mixing of `T` proves twofold mixing of `S_p`.

#### Proof

Reflection follows by testing functions on coordinate `j0`.  Conversely,
for finite-coordinate tensor cylinders, an `r`-role correlation for `S_p`
factors over `j`; its `j`th factor is the corresponding correlation for
`T` along the row multiplied by `p_j`.  Since `p_j` is nonzero, arbitrary
signed pairwise separation is preserved.  Apply order-`r` mixing of `T`,
multiply the limits, and approximate arbitrary bounded functions by
cylinders.  QED.

Thus the unequal-power functor cannot improve the first failed order.  A
zero exponent would create an invariant coordinate and would already
destroy ergodicity.

### 4.2 Exact wreath conjugation

For a permutation `sigma` of `I` and integer gauges `c_k`, define

```text
(R_(sigma,c)y)_k=T^(c_k)y_(sigma^(-1)k).               (4.3)
```

Direct substitution gives

```text
(S_p^(-n)R_(sigma,c)S_p^n y)_k
 =T^[c_k+n(p_(sigma^(-1)k)-p_k)]y_(sigma^(-1)k).
                                                               (4.4)
```

This formula is valid for finite- or infinite-support permutations; on a
cylinder only finitely many output coordinates occur.

### Theorem 4.2 (copy-or-resample weak limit)

Assume `T` is mixing, and write `Q_n` for the automorphism in (4.4).  The
composition operators `V_(Q_n)F=F compose Q_n` converge weakly to the
Markov kernel `L_(sigma,c,p)` described as follows.  Given `y`, produce `w`
coordinatewise by

```text
w_k = T^(c_k)y_(sigma^(-1)k),
       if p_(sigma^(-1)k)=p_k;

w_k = an independent fresh mu-sample,
       if p_(sigma^(-1)k)!=p_k.                        (4.5)
```

All fresh samples are mutually independent and independent of `y`.  With
convention (1.1), `U_(Q_n)=V_(Q_n)^*` converges weakly to
`L_(sigma,c,p)^*`.  Neither limit is `I` for a nonidentity monomial map.

#### Proof

For tensor cylinders `F=product_k f_k(y_k)` and
`G=product_j g_j(y_j)`, regroup the integral of
`F(S_p^(-n)RS_p^n y)G(y)` by each input coordinate `j`.  When both a
factor from `F` and one from `G` occur at `j`, its integral is

```text
integral f_(sigma j)(T^[c_(sigma j)
             +n(p_j-p_(sigma j))]x) g_j(x) dmu(x).    (4.6)
```

If the two profiles agree, (4.6) is fixed.  If they differ, twofold mixing
sends it to the product of the means.  Coordinates carrying only one test
already contribute their means.  This is exactly the matrix coefficient of
(4.5).  Tensor cylinders are dense.  QED.

### Corollary 4.3 (no monomial homoclinic element)

For nontrivial mixing `T`,

```text
R_(sigma,c) in H^+(S_p)  iff
sigma=Id and c_k=0 for every k.                        (4.7)
```

Indeed, if `sigma^(-1)k=j!=k`, choose a nonzero centered `f` and
`F(y)=f(y_k)`.  Independence of coordinates gives, for every `n`,

```text
||F compose S_p^(-n)R_(sigma,c)S_p^n-F||_2^2
 =2||f||_2^2.                                         (4.8)
```

If `sigma=Id`, (4.4) is the fixed gauge `T^(c_k)` on coordinate `k`, so
strong convergence to `I` forces `c_k=0` (mixing is aperiodic).

Equal powers do not help: their permutations commute with `S_p`, hence
their conjugates are the same nonidentity permutation.  Unequal powers do
not help: they replace that deterministic limit by the nonunitary
resampling kernel (4.5).

### 4.4 Polish completion does not change the topology

`Sym_fin(I)` may be completed to the Polish group `S_infinity` in its
pointwise topology, but the relevant topology is its Koopman representation
inside `Aut(Y,nu)`.  A sequence swapping a fixed coordinate `j0` with
coordinates tending to infinity does not approach the identity there:
(4.8) remains constant for the cylinder at `j0`.  The point stabilizer of
`j0` is closed in both topologies, and its action leaves the exact factor
`sigma(y_j0)` invariant.  A coarser quotient topology in which such swaps
vanish is not a faithful p.m.p. action and cannot be inserted into Theorem
1.1.

---

## 5. Generalized coordinate shifts: the gauge construction and its price

Let `tau` be a permutation of a countable coordinate set and

```text
(S_(tau,a)y)_k=T^(a_k)y_(tau^(-1)k).                   (5.1)
```

For `n>0`, put

```text
A_n(k)=sum_(q=0)^(n-1) a_(tau^(-q)k).                 (5.2)
```

Then

```text
(S_(tau,a)^n y)_k=T^(A_n(k))y_(tau^(-n)k).             (5.3)
```

For `R_(sigma,c)` from (4.3), another direct computation gives

```text
S_(tau,a)^(-n) R_(sigma,c) S_(tau,a)^n
 =R_(rho_n,d_n),

rho_n=tau^(-n) sigma tau^n,

d_n(k)=-A_n(tau^n k)+c_(tau^n k)
                    +A_n(sigma^(-1)tau^n k).          (5.4)
```

The inverse of `rho_n` in (5.4) is the source-coordinate map
`tau^(-n)sigma^(-1)tau^n`, as direct substitution confirms.

### 5.1 Infinite shift orbits

If `tau` is the bilateral shift and `R_(sigma,c)` has finite support, the
support in (5.4) moves to `tau^(-n)supp(R)`.  It eventually misses every
fixed cylinder, so the conjugates equal the identity on that cylinder.
Thus every finitary monomial map is strongly homoclinic.  The finitary
coordinate permutations already act ergodically on the iid product by the
Hewitt--Savage zero-one law.

This looks like the desired construction, but on an infinite `tau`-orbit
every integer cocycle `a` is a coboundary.  Choose integers `b_k`
recursively so that

```text
a_k=b_(tau^(-1)k)-b_k.                                (5.5)
```

The coordinate gauge `G_b y=(T^(b_k)y_k)_k` gives

```text
S_(tau,a)=G_b^(-1) B_tau G_b,
(B_tau y)_k=y_(tau^(-1)k).                            (5.6)
```

Hence the system is simply a Bernoulli coordinate shift.  The apparent
copies of `T` in (5.1) have been gauged out.  In particular the projection
to coordinate zero is not a factor: it is sent to a different independent
coordinate at the next step.  An arbitrary nontrivial zero-entropy mixing
`T` cannot reappear as a factor of this Bernoulli construction (Bernoulli
shifts have trivial Pinsker factor).

### 5.2 Pinning the exact factor

To make coordinate `star` an exact factor one must have

```text
tau(star)=star,       a_star=1.                        (5.7)
```

The cocycle at a fixed orbit cannot be gauged away.  But now every
homoclinic monomial map fixes that coordinate.  If `sigma` moves `star`,
then `rho_n` in (5.4) moves `star` for every `n`; a centered cylinder on
`star` has the constant displacement (4.8).  If `sigma` fixes `star`, then

```text
d_n(star)=c_star,                                     (5.8)
```

so homoclinicity forces `c_star=0`.  The resulting homoclinic wreath group
acts ergodically only relative to the pinned factor, not on the whole
space.

The elementary model is

```text
S=T x B on X x A^Z.                                   (5.9)
```

Finitary Bernoulli-coordinate changes are homoclinic and ergodic on each
fiber, but every base set is invariant.  Swapping `x` with the zeroth
tail coordinate and conjugating by `S^n` sends the new base coordinate to
a power of a remote independent tail coordinate.  For a centered base
function its `L2` displacement is again exactly `2||f||_2^2`, while its
weak compression is the constants projection `Theta`.

This statement concerns the canonical coordinate/wreath symmetries.  It
does not assert that the full homoclinic group of `T x B` can never contain
an exotic cross-fiber map.  Lemma 2.1 says exactly what such a map would
have to provide: a nontrivial Markov-homoclinic kernel on `T`.

### 5.3 No stationary moving origin

One might try to retain the factor by letting a random marker select which
coordinate currently represents `x`, and shift the marker with `tau`.
An equivariant selector of one site in an infinite shift orbit would give a
translation-invariant probability distribution on `Z`; none exists.
A finite cyclic selector has a periodic eigenfactor and destroys mixing.
A positive-recurrent marker with resets has a stationary law, but a reset
replaces the selected base point and therefore gives a noisy Markov factor,
not the exact deterministic factor (2.1).

---

## 6. Wreath products and coinduction

The same pinned-orbit dichotomy occurs in coinduction.  Let `H=<h>` be a
copy of `Z` in a countable group `Gamma`, and coinduce the `H`-action
generated by `T`.  In the usual product model indexed by `H\Gamma`, the
coset `H` is fixed by `h`, and the cocycle on that coordinate is exactly
`h`.  Therefore restriction of the coinduced action to `h` has the
distinguished exact factor

```text
pi_H compose S_h=T compose pi_H.                       (6.1)
```

On every infinite orbit of `h` in the other cosets, the cocycle can be
gauged into a Bernoulli coordinate shift.  Finitary maps supported on those
orbits are strongly homoclinic, but they fix `pi_H`.  A monomial map which
swaps `H` with another coset has conjugates which continue to touch `H` and
replace its value by an independent coordinate; the cylinder calculation
(4.8) rules out strong convergence.

This is also why choosing a more transitive or simple overgroup does not
help.  The subgroup element whose restriction must factor onto `T` always
fixes its distinguished inducing coset.  Ergodicity of the full `Gamma`
action or transitivity of other group elements is irrelevant to the
one-automorphism homoclinic group of `S_h`.

As with the unequal-power product, mixing orders are reflected by (6.1).
The cylinder collision formula for coinduction also preserves every mixing
order from the `H`-action, so coinduction does not improve the first failed
order before reflecting it back.

---

## 7. Fixed full-group and cocycle couplings

There are two levels of generality.

1. If a homoclinic map `R` preserves the factor algebra, it induces an
   automorphism `r` of `X`.  Lemma 2.1 then has `K_R=U_r`, so
   `r in H^+(T)`.  No new base symmetry has been created.
2. If `R` does not preserve the factor, `K_R` can be genuinely
   nondeterministic.  This is the only possible escape, and Theorem 3.1
   shows that an ergodic family of such escapes is already enough to prove
   all-order mixing downstairs.

A broad proposed intermediate class can be closed completely.

### Theorem 7.1 (orbit-supported Markov kernels are not homoclinic)

Let `T` be nontrivial and mixing.  Suppose a bistochastic Markov kernel is
supported on the orbit relation of `T`, so

```text
Kf(x)=sum_(j in Z) w_j(x) f(T^j x),
w_j>=0,       sum_j w_j=1.                             (7.1)
```

If

```text
U_T^(-n) K U_T^n -> I strongly,                        (7.2)
```

then `K=I`.

#### Proof

With convention (1.1), direct substitution gives

```text
(U_T^(-n)KU_T^n f)(x)
 =sum_j w_j(T^n x) f(T^j x).                           (7.3)
```

For bounded `f,g`, mixing makes each fixed `j` summand converge weakly to

```text
alpha_j integral f(T^j x) conjugate(g(x)) dmu(x),
alpha_j=integral w_j dmu.                              (7.4)
```

The countable tail is uniform because its absolute contribution is bounded
by `||f||_infinity||g||_infinity sum_(|j|>J)alpha_j`.
Thus the weak limit of (7.3) is

```text
P=sum_j alpha_j V_(T^j),       V_(T^j)f=f compose T^j.
                                                               (7.5)
```

Strong convergence in (7.2) forces `P=I`.  Equality in the triangle
inequality for the convex combination (7.5), for every `f`, implies
`V_(T^j)f=f` whenever `alpha_j>0`.  Mixing is aperiodic, so only `j=0` can
have positive weight.  Hence `w_0=1` almost everywhere and `K=I`.  QED.

Consequently, a fiber-dependent full-group lift satisfying

```text
pi(Ry)=T^(c(y))pi(y)                                   (7.6)
```

cannot move the base and be homoclinic, even though its compression need
not be deterministic.  Ordinary Rokhlin-tower level permutations and fixed
orbit-cocycle couplings lie in this class.

### 7.2 Value-gated coordinate permutations expose the target correlation

Let a fixed coordinate map choose among finitely many monomial maps
`R_l` on measurable gates `E_l`.  Its conjugated cylinder coefficient is

```text
sum_l integral 1_(E_l)(S_p^n y)
  F(S_p^(-n)R_lS_p^n y) G(y) dnu(y).                  (7.7)
```

Formula (4.4) still describes the monomial term, but the moving gate in
(7.7) adds a third function on each involved base coordinate.  Even when
every `E_l` is a finite cylinder, evaluating its limit can require exactly
an arbitrary signed three- or higher-fold correlation of `T`.  Twofold
mixing does not justify replacing the gate by its mean.  Countably many
gates add a uniform-integrability issue as well.

Thus fixed full-group coordinate gates either remain orbit-supported and
fall under Theorem 7.1, or leave that class and make the desired higher
mixing limit an explicit input to the calculation.  They do not provide a
rate-free universal construction.

---

## 8. Off-diagonal graph clusters and the absence of rolewise symmetry

For an arbitrary signed row `n_0(m),...,n_(r-1)(m)`, let

```text
Delta_m^(q)=Law((T^(q n_i(m))x)_(i<r)).                (8.1)
```

The graph law of the unequal-power product (4.1) is exactly, on cylinders,

```text
Lambda_m=product_(k in I) Delta_m^(p_k).               (8.2)
```

If some `p_j0=1`, the `j0` cell retains the original graph cluster without
attenuation.

A common role permutation of coordinates changes (8.2) by relabeling the
profile `p_k`.  It is an exact graph-stage symmetry only along permutation
orbits on which the profiles give the same graph laws; universally this
requires equal profiles.  In that equal-profile case it is a *diagonal*
symmetry of all roles, not a one-role symmetry.

If just one role sends cell `k` to a distinct source cell `l`, that role is
independent of the other roles at cell `k`.  At a least failed order, where
all proper role marginals of a cluster are product, the rematched cell law
is therefore the full product law.  A nonproduct top-order cell cannot be
invariant under this operation.  Independent role permutations merely
dilute the probability that all roles select the same source; common
permutations preserve that source but remain diagonal.

Fixed role-dependent gauges cannot repair this source mismatch.  For one
cell to retain literal graph provenance, all roles must use the same source
coordinate.  A fixed gauge then only adds fixed time offsets; it cannot
convert arbitrary moving values `p_k n_i(m)` into a common profile unless
the relevant profiles were equal already.  Permutations depending on `m`
would create moving observables and cannot be passed to an ordinary cluster
limit.

The correct rolewise mechanism is precisely (1.6), or its shared-randomness
Markov version (3.4): update one common source and make all remote
conjugates converge strongly to identity.  The permutation limits in
(4.5) converge to product kernels instead, and applying such a kernel in
one role destroys rather than preserves the top-order graph defect.

---

## 9. Adversarial audits

### 9.1 Bernoulli resampling: a genuine Markov-positive model

For a Bernoulli shift `B` on `A^Z`, let `K_F` independently resample the
coordinates in a finite set `F`.  Conjugation moves `F` to infinity, so
for every fixed cylinder

```text
U_B^(-n)K_FU_B^n f=f                                  (9.1)
```

for all sufficiently large `n`.  The self-adjoint family of all finite-site
resampling kernels has only constants as common fixed vectors.  Theorem 3.1
therefore applies.  This example confirms two points:

* nonmultiplicative Markov kernels are sufficient when they are genuinely
  homoclinic;
* coordinate localization, not abstract twofold mixing, supplies (9.1).

For an arbitrary system, the global noisy kernel

```text
K_epsilon=(1-epsilon)I+epsilon Theta                  (9.2)
```

commutes with `U_T`, so it is homoclinic only for `epsilon=0`.  A finite
partition conditional expectation has conjugates tending weakly to
`Theta` under mixing, not strongly to `I`.  This is the same product-kernel
boundary as (4.5).

### 9.2 Zero entropy: the predictor-rate circle

It is false that every strong homoclinic map of an extension must fix every
zero-entropy factor.  Taking the extension to be the system itself would
contradict King's zero-entropy transformation with ergodic strong
homoclinic group.

The tempting finite-generator proof has a precise circularity.  If `P` is
a finite zero-entropy generator, the present symbol is measurable in every
remote one-sided name tail.  A predictor at cutoff `N`, however, may use
`L(N)` symbols.  If

```text
delta_n=maximum_(A in P)
 ||U_R J1_(T^(-n)A)-J1_(T^(-n)A)||_2 ->0,             (9.3)
```

finite telescoping controls that predictor only by a quantity of the form

```text
sum_(n=N)^(N+L(N)) delta_n
 <=(L(N)+1)sup_(n>=N)delta_n.                          (9.4)
```

Neither zero entropy nor homoclinicity controls the product of prediction
length and convergence rate.  In the weak/Cesaro case a sparse predictor
can concentrate entirely on the exceptional times, so the gap is larger.

### 9.3 Mixing rank one with trivial homoclinic group

Mixing rank-one transformations have trivial strong and weak homoclinic
groups.  Hence identical copies, base-preserving lifts, and centralizer
permutations cannot furnish the desired anchor action in this hostile
class.  This does not rule out a nondeterministic Markov-homoclinic kernel;
the rank-one theorem concerns automorphisms, not arbitrary Markov
contractions.  An adjoint-closed ergodic family of such kernels would, by
Theorem 3.1, constitute a new proof of all-order mixing rather than a free
consequence of the Cartesian extension.

### 9.4 Arbitrary signed separated rows

No positivity or monotone ordering of the original row was used.  The
strong-homoclinic induction anchors at the largest time after passing to a
fixed-order subsequence.  Nonzero power profiles preserve absolute
separation even when negative.  The weak-limit calculation (4.6) uses only
that `n(p_j-p_(sigma j))` tends to one of the two infinities.  Therefore no
signed/interlaced-row loophole remains in these formulas.

### 9.5 All-orders-mixing stress

For Bernoulli `T`, all target multiple correlations already factor, yet a
swap between unequal-power coordinates still has the nonidentity Markov
limit (4.5), and a swap of a pinned coordinate with a shifting tail still
has the constant displacement (4.8).  Thus these failures are algebraic,
not artifacts of a hypothetical counterexample to multiple mixing.

---

## 10. Mechanism map and strongest surviving statement

| construction or symmetry | exact `T` factor? | mixing of extension from twofold mixing of `T`? | useful ergodic strong homoclinic action? | exact obstruction |
|---|---:|---:|---:|---|
| `T x Bernoulli` / pinned shift | yes | yes | vertical only | canonical group fixes `sigma(pi)`; cross-swap has resampling limit |
| `product T^(p_j)`, all `p_j!=0`, one `p_j=1` | yes | yes | no monomial element | (4.4)--(4.8); every order is reflected exactly |
| identical countable power | yes | yes | copy permutations commute | diagonal, never one-role homoclinic |
| unpinned generalized shift with power cocycle | not for arbitrary `T` | Bernoulli | yes | cocycle gauges out by (5.5)--(5.6) |
| coinduction, restricted to inducing generator | yes | yes under the cylinder criterion | only off the distinguished coset | inducing coset is a fixed pinned coordinate |
| Polish `S_infinity` completion | yes only in stabilizer | unchanged | stabilizer nonergodic | swaps touching factor stay a fixed `L2` distance from `I` |
| fixed orbit/full-group lift | yes | n/a | cannot move factor | Theorem 7.1 |
| value-gated coordinate coupling | possibly | unproved from twofold mixing | unproved | cylinder limit contains the target higher correlation |
| hypothetical exotic cross-fiber map | yes | n/a | exactly the missing possibility | compression gives a nontrivial kernel satisfying (3.2) |

The strongest positive theorem left by the branch is Theorem 3.1.  It is
strictly more flexible than the classical automorphism criterion because
the kernels need not be multiplicative.  It is not obtained from arbitrary
twofold mixing: Bernoulli finite-site kernels use coordinate localization,
orbit-supported kernels are ruled out by Theorem 7.1, and all coordinate
permutations audited here converge either to a fixed permutation or to a
nonidentity product kernel.

The exact unresolved object can be stated without extensions:

```text
For every mixing T, construct an adjoint-closed family Kcal of
bistochastic Markov kernels such that

  U_T^(-n) K U_T^n -> I strongly for all K in Kcal,

and the common fixed space of Kcal is the constants.             (10.1)
```

By Theorem 3.1, (10.1) proves multiple mixing outright.  Any proposed
permutation-completed, cocycle, coinduced, or full-group extension with an
ergodic strong homoclinic group compresses to (10.1).  This is the precise
theorem-strength gap, not a missing check of standardness, mixing, factor
reflection, or cylinder convergence.

**Registration conclusion.**  The universal homoclinic-extension route is
blocked for the audited Cartesian/permutation/wreath/coinduced functors.
Reopen it only with a genuinely nondeterministic cross-factor map whose
compressed kernel satisfies (3.2) and is not orbit-supported, together
with enough adjoint-closed kernels to make (3.3) hold.  A weak product
kernel, an ergodic vertical group, a diagonal copy symmetry, or a
weak-homoclinic Cesaro average is insufficient.
