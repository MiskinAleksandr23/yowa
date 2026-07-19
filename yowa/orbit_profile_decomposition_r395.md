# R-395 — Koopman-orbit profile decomposition and emergent anchors

## 0. Hilbert profile theorem modulo one mixing unitary

Let `H` be a separable Hilbert space and let `U` be unitary with

```text
U^n ->0 in WOT as |n|->infinity.                         (0.1)
```

For a bounded sequence `x_m in H`, define its dislocation size

```text
eta(x)=sup{||phi||:
  U^(-k_m)x_m ->phi weakly along a subsequence}.          (0.2)
```

After passing to a subsequence there are profiles `phi_j`, integer frames
`k_m^j`, and remainders `r_m^J` such that

```text
x_m=sum_(j=1)^J U^(k_m^j)phi_j+r_m^J,                    (0.3)
|k_m^i-k_m^j|->infinity                  (i!=j),          (0.4)
sum_j||phi_j||^2<=limsup_m||x_m||^2,                     (0.5)
lim_(J->infinity) eta(r^J)=0.                            (0.6)
```

This needs no spectral model.  Inductively choose a weak dislocated limit
with norm at least half the current supremum (0.2), subtract its translate,
and retain a subsequence.  In the chosen frame the new remainder converges
weakly to zero.  A later nonzero profile cannot have bounded displacement
from an earlier frame, which proves (0.4).  Moreover

```text
||r_m^(j-1)||^2
 =||r_m^j||^2+||phi_j||^2+o(1),                          (0.7)
```

because `U^(-k_m^j)r_m^(j-1)->phi_j` weakly.  This proves
(0.5).  If the residual supremum failed to tend to zero, the half-maximal
selection would spend a fixed positive amount in (0.5) infinitely often;
thus (0.6) follows.  The usual diagonal extraction makes all finite
statements simultaneous.

The theorem is a concentration--compactness statement for the exact
one-parameter dislocation group `{U^n}`.  It does not assert norm convergence
of (0.3) as `J->infinity` uniformly in `m`; (0.6) is the correct
`U`-weak remainder statement.

## 1. Application at a least failed order

Let `r>=3` be the least failed mixing order.  By expanding constants, take
fixed bounded centered functions `f_0,...,f_(r-1)` and, after common
translation, a separated row

```text
n_0(m)=0,
min_(i!=j)|n_i(m)-n_j(m)|->infinity,                     (1.1)
```

such that

```text
<conj(f_0),x_m> ->rho!=0,
x_m=product_(i=1)^(r-1) U^(n_i(m))f_i.                   (1.2)
```

Here conjugations can be moved among the fixed functions according to the
inner-product convention.  Passing to a subsequence, `x_m->phi_0` weakly,
with

```text
|<conj(f_0),phi_0>|=|rho|,
||phi_0||>=|rho|/||f_0||_2.                              (1.3)
```

Thus a failed row has a genuine fixed Koopman profile, not merely a scalar
joining coefficient.

The total profile budget is explicit.  Mixing through order `r-1`, applied
to the fixed functions `|f_i|^2`, gives

```text
||x_m||_2^2 -> product_(i=1)^(r-1)||f_i||_2^2.           (1.4)
```

Consequently every profile decomposition of this moving product obeys

```text
sum_j||phi_j||_2^2
 <=product_(i=1)^(r-1)||f_i||_2^2.                       (1.5)
```

This is an ordinary-limit energy inequality; no Cesaro or density
subsequence has replaced (1.1).

## 2. Original role frames are forbidden

Suppose a frame satisfies

```text
k_m-n_j(m)=c                                             (2.1)
```

along a subsequence for some `j>=1` and fixed integer `c`.  Then

```text
U^(-k_m)x_m
 =U^(-c)f_j product_(i!=j)U^(n_i(m)-n_j(m)-c)f_i.        (2.2)
```

Testing (2.2) against a fixed bounded `h` produces `r-1` pairwise-separated
time clusters: the zero cluster contains `h U^(-c)f_j`, and the other
`r-2` clusters contain the remaining centered `f_i`.  Mixing of order
`r-1` therefore makes the integral tend to zero.  Density and the uniform
`L2` bound extend this from bounded tests to all `h in L2`.  Hence

```text
U^(-k_m)x_m ->0 weakly.                                  (2.3)
```

The same conclusion holds whenever `k_m-n_j(m)` stays bounded, after a
constant-displacement subsequence.  Thus no nonzero profile is carried by
an original remote role.  This precisely rules out the most tempting
reanchoring shortcut.

## 3. Every other profile is another bad row

Let `phi!=0` be a profile with frame `k_m` which escapes every original
role and the fixed frame:

```text
|k_m|->infinity,
min_i|k_m-n_i(m)|->infinity.                             (3.1)
```

For a fixed bounded `h`,

```text
<conj(h),U^(-k_m)x_m>
 =int U^(k_m)h product_(i=1)^(r-1)U^(n_i(m))f_i dmu.     (3.2)
```

Choose `h` with `<conj(h),phi>!=0` (truncate a detecting `L2` vector if
necessary).  Equations (3.1)--(3.2) are an honest pairwise-separated
order-`r` row with a nonzero ordinary subsequential limit.  Therefore every
emergent profile is itself a new failed anchor sequence; it is not a
lower-order object.

Together, Sections 2 and 3 classify all possible profile frames:

* one fixed frame contains the original top defect;
* bounded perturbations of original role times contain no profile;
* every remaining nonzero frame creates a new order-`r` failure.

Negative times cause no change, because only absolute differences occur.

## 4. Why the energy budget does not yet branch

If the same moving product had `N` pairwise-divergent frames carrying
profiles of norm at least `delta`, (1.5) would give

```text
N delta^2<=product_(i=1)^(r-1)||f_i||_2^2.               (4.1)
```

Thus an origin theorem producing arbitrarily many fixed-size emergent
anchors would prove the desired contradiction.  The off-diagonal row
currently supplies only the fixed anchor `0`.  Common translation moves
the whole row and therefore describes the same profile, not a new one.
Individual root translation changes the response coefficient, which may be
an isolated spike.  Conditional-replica trees create new branches only with
attenuated norms or on different moving product sequences.

The abstract regular representation shows why (0.1)--(1.5) alone do not
branch.  For the bilateral shift on `ell2(Z)`, sequences of the form

```text
x_m=rho e_0+sqrt(1-rho^2)e_(k_m)                         (4.2)
```

have exactly two profiles and satisfy the Pythagorean budget for every
`0<rho<1`.  Rank-one CP response models furnish the same soft fixed-plus-
escaping geometry.  Formula (4.2) is an operator stress, not an asserted
off-diagonal probability joining; it proves that a multiplication/provenance
identity is essential.

At a hard norm-one endpoint, (1.5) can eliminate every residual profile,
but turning this into a deterministic factor still needs the known typed
hard-response audit.  For a soft response, tensor powers either attenuate
the selected coefficient or move to a different product sequence; they do
not add orthogonal profiles inside the one budget (1.5).

## 5. All-order and indicator audit

The argument is valid for every least failed finite `r`, and Section 2 uses
exactly the established order `r-1`.  It does not infer an induction step
from the case `r=3`.  The functions may be chosen as centered finite linear
combinations of indicators.  Conversely, any bounded detecting profile
test in (3.2) can be expanded into indicators; one term retains a nonzero
limit.  Uniform `L1` approximation of the original sets is independent of
all moving times.

No assumption on entropy, rank, spectrum, a mixing rate, or the signs and
relative growth of the times is used.  No profile is claimed to be a factor
or a positive Markov image merely because it is an `L2` vector.

## 6. Registry ledger

**Mechanism.** Concentration--compactness modulo the Koopman powers of a
moving `(r-1)`-fold product.

**Strongest rigorous lemma.** The full profile decomposition (0.3)--(0.7),
the exact energy budget (1.5), exclusion of every original-role frame
(2.3), and identification of every emergent profile as a new arbitrary
separated order-`r` failure (3.2).

**Exact unresolved step.** Derive from same-`T` off-diagonal provenance a
branching/recycling law placing arbitrarily many nonattenuated response
profiles in one moving product sequence.  Root spikes and conditional
replicas do not supply it.

**Strength.** A fixed-size infinite branching lemma would be a new
origin-sensitive order descent.  The profile theorem itself is strictly
weaker and is compatible with soft regular-shift models.

**Tests.** Bilateral regular shifts, soft rank-one response operators,
Bernoulli/Rademacher products, noisy parity replica trees, rank-one almost
invariants, signed affine and superlacunary rows.

**Status.** Completed profile-decomposition audit; no unrestricted order
descent is claimed.
