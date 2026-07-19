# R-393 — Stochastic localization and the arity ledger

## 0. Pure top setup

Let `P_i` be fixed finite partitions detecting a least-order cluster and
write `pi=product_i pi_i` for the product of their one-coordinate laws.  On
this finite factor the proper-product joining has density

```text
d lambda/d pi = 1+K,                                      (0.1)
```

where

```text
E_pi(K | x_i, i in I)=0  for every proper I subsetneq [r]. (0.2)
```

Equivalently, `K` lies in the pure Hoeffding space
`tensor_i L2_0(pi_i)`.  The question is whether product-coordinate
stochastic localization can turn the top interaction into a lower-arity
correlation by optional stopping.

## 1. Deterministic product tilts

Let `w_i>=0`, `E_(pi_i)w_i=1`, and let `F` be the set of tilted roles.
Expanding each `w_i=1+(w_i-1)` and using (0.2) gives the exact identity

```text
E_pi K product_(i in F) w_i =0             if F!=[r],    (1.1)
E_pi K product_i w_i
 =E_pi K product_i(w_i-1)                  if F=[r].     (1.2)
```

If `J=[r]\F` is nonempty, the marginal density of the un-tilted roles
under `(1+K) product_(i in F)w_i d pi` is

```text
1+K_F(x_J),
K_F=E_(pi_F)[K product_(i in F)w_i].                       (1.3)
```

Thus localization can indeed create an interaction on the remaining roles.
But every test of it is exactly

```text
E_(pi_J)[K_F psi_J]
 =E_pi[K psi_J product_(i in F)w_i].                       (1.4)
```

The right side still contains every original role.  Removing the tilt
weights makes it zero by (1.1).  Hence (1.3) is a conditional lower-order
interaction, not an unconditional lower-order correlation.

There is a phase-selection version of the same ledger.  If random tilts
have mean one and a selector `s` is used to align the sign of (1.4), then,
after integrating the auxiliary randomness, `s product_i w_i` is simply a
bounded test measurable in the frozen-role variables.  The selector has
not removed those roles; it has encoded them.  With a constant selector the
signed average cancels by (0.2).

## 2. Exact noisy-parity localization

For fair signs take

```text
K(x)=rho product_(i=1)^r x_i,              0<|rho|<1.     (2.1)
```

Under the product reference prior observe independent Gaussian channels

```text
dY_i(t)=X_i dt+dB_i(t),                    Y_i(0)=0.       (2.2)
```

The reference posterior means are

```text
m_i(t)=tanh Y_i(t),
dm_i=(1-m_i^2)dW_i,                                        (2.3)
```

where `W_i` are the innovation Brownian motions.  The likelihood ratio of
the parity prior (2.1) relative to the product prior on the observation
filtration is

```text
L_t=1+rho product_i m_i(t),                                (2.4)
dL_t=rho sum_i [product_(j!=i)m_j](1-m_i^2)dW_i.           (2.5)
```

In particular there is no drift which could harden the top coefficient.
If only roles in `F` are observed and `J` is left unobserved, their exact
conditional law is

```text
P(X_J=x_J | Y_F)
 =2^(-|J|)[1+theta_F product_(j in J)x_j],
theta_F=rho product_(i in F)m_i.                           (2.6)
```

Consequently `|theta_F|<=|rho|`: continuous localization does not turn a
soft parity channel into a hard one.  For every bounded stopping time based
on the observed roles, optional stopping gives

```text
E theta_F(tau)=0.                                         (2.7)
```

Choosing the sign of `theta_F` gives `E|theta_F|>0`, but that sign is a
function of every observed role.  Formula (1.4) then restores all `r`
roles exactly.  Letting `t->infinity` freezes their actual values and gives
the usual conditional noisy-parity law; it does not delete the conditioning
variables from the original measure.

For a hard Latin/quasigroup fiber the same phenomenon is sharper.  Freezing
`r-2` roles can make the last two roles deterministically related, although
the likelihood of every proper-role transcript is identical under
`lambda` and `pi`.  Distinguishing the relation from product measure still
requires the final role.  Thus hard conditional division is compatible
with (0.2) and is not an unconditional two-role witness.

## 3. General localization filtrations

Let the observation mechanism of role `i` be any Markov kernel depending
only on `x_i`, with likelihood martingale `w_i(t,x_i)` relative to a fixed
reference output law.  Conditional on the observation paths, the posterior
is a product tilt of (0.1), so (1.1)--(1.4) hold pathwise.  In particular:

* a transcript which omits one role has zero likelihood score for `K`;
* a nonzero posterior top score must have queried every role;
* stopping, truncation, or sign selection produces a bounded full-role test;
* squaring the stopped score uses two replicas of the queried roles rather
  than lowering arity.

This includes finite-state reveal martingales.  In the literal reveal
process, `E(K|transcript)=0` until all `r` roles have been revealed; at the
last reveal it jumps to `K`.  It is the exact optional-stopping analogue of
the full-reveal decision-tree identity.

Correlating the localization noises across roles leaves the product-tilt
category.  Under the product reference law the shared observation then
already couples different roles.  A time-invariant common observation is a
nontrivial invariant factor and cannot be inserted into a mixing extension;
independent Bernoulli observations at separated orbit times lose the common
tilt.  After integrating any fixed shared auxiliary variable, the resulting
test is again a joint function of all roles it observed.

## 4. Why a change of measure does not license mixing

At graph stage `m`, a tilt of role `i` is the moving density
`w_i(T^(n_i(m))x)`.  Applying lower-order mixing under the tilted law is not
licensed.  Translating the tilted expectation back to `mu` gives precisely
the full-role identity (1.4).

Nor can a nontrivial fixed equivalent invariant law absorb the weight.  If
`dnu=w dmu`, `nu` is `T`-invariant, and `T` is mixing, then

```text
w o T=w  mu-a.e.;                                          (4.1)
```

ergodicity forces `w=1`.  A Doob transform with a nonconstant weight either
changes the transformation/cocycle or loses invariance.  Neither operation
is a lower-order application of mixing for the original `T`.

Gaussian integration by parts does not alter this count: it converts a
stopped covariance into derivatives or squares of the product likelihood,
which contain all queried role weights.  Sample-dependent stopping times
cannot be substituted for deterministic powers of `T`; after selecting one
deterministic bounded transcript, (1.4) remains the exact orbit formula.

## 5. Atomless factors, signed rows, and all orders

Every bounded measurable witness can first be approximated by fixed finite
partitions with an error uniform in all time translates.  The finite
identities above therefore describe any localization performed before the
graph-scale limit.  Refining the partitions after a stopping rule changes
the rule but never the pure-top orthogonality (0.2).

A common translation normalizes any signed row, so the role count is
independent of the signs or order of its times.  At a least failed order
`r`, every proper-role posterior score vanishes and every nonzero localized
score queries all `r` roles.  The argument therefore audits every finite
`r`; it supplies no induction from `r` to `r+1`.

Slow mixing causes no extra analytic problem because no rate was used.  It
does make the illegality in Section 4 decisive: the tilted functions depend
on the row and have no common mixing threshold.

## 6. Registry ledger

**Mechanism.** Product-coordinate Follmer/Eldan localization and optional
stopping of a pure top interaction.

**Strongest rigorous lemma.** Equations (1.1)--(1.4) give a pathwise arity
conservation theorem for every coordinatewise localization.  The noisy
parity SDE (2.3)--(2.6) shows explicitly that the effective conditional
interaction is multiplied by posterior means and never hardens beyond
`|rho|`; sign selection restores all frozen roles.

**Exact unresolved step.** Construct a localization whose nonzero stopped
lower-order statistic has a Radon--Nikodym weight independent of at least
one original orbit role, while keeping a fixed invariant probability and
fixed bounded observables.  Product localization cannot do this by (0.2),
and correlated localization introduces a shared coupling/tag.

**Strength.** Such a cancellation would be an origin-sensitive arity
descent.  Optional stopping alone is strictly weaker and does not provide
it.

**Tests.** Soft parity, hard Latin fibers, nonuniform finite alphabets,
atomless finite-partition limits, independent and common Gaussian noises,
Doob transforms, signed rows, and arbitrarily slow mixing.

**Status.** Completed stochastic-localization audit; no unrestricted order
descent is claimed.
