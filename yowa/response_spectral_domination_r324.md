# R-324 — Weak response spectral domination and convolution-to-Haar depth

## 0. Outcome

Let `r=s+1>=3` be a least failed order, normalize the failed row to

`0,d_1(m),...,d_s(m)`,

and choose bounded centered `f_0,...,f_s` with a nonzero limiting top
correlation.  Put

`g_m=product_(i=1)^s U^(d_i(m))f_i`.

Every weak limit `h` of `g_m` has the exact spectral domination

`sigma_h <= sigma_(f_1)*...*sigma_(f_s)`.                 (0.1)

Moreover `h` is centered and is nonzero whenever the chosen subsequence
retains the top correlation.  Thus the familiar spectral-disjointness
criterion is obtained directly with all pairwise-separation quantifiers.

Tensoring a normalized nonzero response `h` gives vectors whose spectral
measures are convolution powers and converge weakly to Haar measure.  This
does not create a fixed wandering observable: in the countable product the
depth vectors and their entire cyclic subspaces are mutually orthogonal, so
they escape weakly to zero.  An ultraproduct retains a Haar-spectral vector,
but its standard-time factor need not be mixing, and Haar/countable
Lebesgue spectrum is compatible with zero entropy and even all-orders
mixing (the classical Newton--Parry normal-system factor is the sharp
entropy stress).  Hence neither absolute continuity nor an exact wandering
vector contradicts Pinsker localization.

The genuine conditional-replica hierarchy does retain response norm, but
R-319 shows that it copies one posterior update rather than taking powers
of one fixed operator.  Therefore its depths are not licensed to have the
convolution-power spectra below.  The missing bridge is again a fixed
standard-space, constant-generator compatibility, not a spectral limit.

## 1. Fixed-lag spectral calculation

Use the convention

`hat(sigma_f)(k)=<U^k f,f>`.

The least-order hypothesis says that `T` is mixing of order `s`.  For every
fixed integer `k`,

```
<U^k g_m,g_m>
 =int product_(i=1)^s U^(d_i(m))((U^k f_i) conjugate(f_i)) dmu
 ->product_(i=1)^s <U^k f_i,f_i>.                    (1.1)
```

The only times used in the last application are the `d_i(m)`, whose
pairwise differences tend to infinity.  The functions
`(U^k f_i)conjugate(f_i)` are fixed after `k` is fixed.  Thus (1.1) is an
ordinary order-`s` limit and contains no moving-observable substitution.

Let

`nu=sigma_(f_1)*...*sigma_(f_s)`.

Fourier coefficients determine finite measures on the circle, so (1.1)
gives

`sigma_(g_m) -> nu` weak-star.                         (1.2)

### Theorem 1.1 (response domination)

If `g_m -> h` weakly in `L2` along a subsequence, then

`sigma_h <= nu`.                                      (1.3)

#### Proof

For every Laurent polynomial `p`, weak convergence gives
`p(U)g_m -> p(U)h` weakly.  Lower semicontinuity of the Hilbert norm and
(1.2) imply

```
int |p|^2 d sigma_h
 =||p(U)h||_2^2
 <=liminf_m ||p(U)g_m||_2^2
 =int |p|^2 dnu.                                     (1.4)
```

Every nonnegative trigonometric polynomial is `|p|^2` by Fejer--Riesz.
Fejer convolution approximates every nonnegative continuous function
uniformly by nonnegative trigonometric polynomials.  Hence (1.4) holds for
every nonnegative continuous function, which is exactly (1.3).  QED.

Since the `f_i` are centered, order-`s` mixing also gives

`int g_m dmu -> product_i int f_i dmu=0`,              (1.5)

so `h` is centered.  If

`int f_0 g_m dmu -> c!=0`,                             (1.6)

weak compactness of the bounded sequence `(g_m)` gives a weak cluster `h`
with

`int f_0 h dmu=c`, and therefore

`||h||_2>=|c|/||f_0||_2>0`.                           (1.7)

All signed rows are covered: translating by one time and taking a
constant-ordering subsequence changes neither (1.1) nor the hypothesis on
the differences.

### Corollary 1.2 (the exact special spectral endpoint)

Let `sigma` be a maximal spectral type of `U` on `L2_0`.  If

`sigma` is singular to `sigma^(*s)`,                   (1.8)

then no failure at order `s+1` is possible once order `s` is known.

Indeed `sigma_h<<sigma`, while (1.3) and
`sigma_(f_i)<<sigma` give `sigma_h<<sigma^(*s)`; (1.8) forces `h=0`,
contrary to (1.7).  This is a genuine special-class conclusion, not a
general proof.

The same calculation can be performed after every deletion of a role,
using a common subsequence for the finitely many weak limits.  It gives a
cycle of convolution dominations, but no singularity in (1.8) follows from
mixing.

## 2. Convolution powers tend to Haar

Normalize `h` so that `||h||_2=1` and write `rho=sigma_h`.  It is a
continuous probability measure because `T` is mixing and `h` is centered.
For every nonzero `k`,

`|hat rho(k)|<1`.                                     (2.1)

Equality would make `z^k` constant `rho`-almost surely, putting the support
on a finite set, contrary to continuity.  Hence

`hat(rho^(*q))(k)=hat rho(k)^q ->0` for `k!=0`,        (2.2)

and it equals one at `k=0`.  Fourier density gives

`rho^(*q) -> Haar` weak-star.                          (2.3)

On the product system `T^(xq)`, the unit vector

`H_q(x_1,...,x_q)=product_(j=1)^q h(x_j)`             (2.4)

has spectral measure `rho^(*q)`.  Thus the spectral conclusion can be made
arbitrarily close to Haar inside finite Cartesian powers, all of which
remain zero entropy after the Pinsker reduction.

## 3. Exact fixed-space mass escape

Embed all finite powers into

`S=T^(xN)` on `X^N`

by using the first `q` coordinates in (2.4).  If `p<q`, then for all
integers `a,b`,

```
<U_S^a H_p,U_S^b H_q>=0,                              (3.1)
```

because one of the extra factors has integral `int U^b h=0`.  Therefore
the complete cyclic spaces

`K_q=closure span{U_S^n H_q:n in Z}`                 (3.2)

are pairwise orthogonal.  In particular `H_q ->0` weakly, and for every
fixed `F in L2(X^N)`,

`sum_q ||Proj_(K_q)F||_2^2<=||F||_2^2`.               (3.3)

No fixed `L2` observable has a uniformly positive coefficient in
infinitely many convolution depths.  If

`F=sum_q a_q H_q`,

then `(a_q) in l2` and hence `a_q->0`; its spectral measure is the finite
mass mixture `sum_q |a_q|^2 rho^(*q)`, not a limit placing positive mass at
`q=infinity`.

An ultraproduct vector `[H_q]` does have exact Haar spectral measure for
all standard Fourier coefficients.  This supplies no standard mixing
extension.  For arbitrary ultrapower elements `[F_q],[G_q]`, the limit

`lim_omega <F_q,U^nG_q>`

need not tend to zero as `|n|->infinity`, because the mixing thresholds can
escape with `q`.  Standard-time mixing is therefore not inherited by this
ultraproduct.

## 4. Entropy and finite-valued audits

Lebesgue spectrum is not a positive-entropy certificate.  Newton and Parry,
*On a factor automorphism of a normal dynamical system*, Ann. Math. Statist.
37 (1966), 1528--1533, give the classical zero-entropy factor with
countable Lebesgue spectrum; the normal/Gaussian construction is mixing of
all orders when the underlying spectral measure is Rajchman.  The
Rudin--Shapiro zero-entropy system gives the simpler warning that a bounded
sign observable can have Haar spectral measure while higher-order
structure remains deterministic.  Thus even upgrading (2.3) to one exact
bounded wandering vector would not put that vector outside the Pinsker
algebra.

Pairwise orthogonality of the translates of a balanced sign gives pairwise
independence, not joint independence.  Turning it into an iid/Bernoulli
factor would require control of every finite joint moment.  The spectral
calculation (1.1) controls only two-point coefficients of the response and
does not supply those moments.

Finally, the all-depth conditional-replica maps are not the tensor vectors
(2.4).  Their matched bouquets preserve a response norm on changing
joining spaces, whereas R-319 proves that the canonical fixed Gibbs
operator copies a single soft update rather than iterating it.  Substituting
`rho^(*q)` for their actual spectra would therefore be an unproved
commuting-square/power identity.

## 5. Classification

- Strongest lemma: every weak top response has the measure domination
  (1.3), with a nonzero norm certified by the failed correlation.
- Positive special result: spectral disjointness (1.8) proves the induction
  step.
- Exact unresolved step: retain the convolution-to-Haar depth in one fixed
  standard mixing system and upgrade pair spectral information to a
  finite-valued jointly iid factor, or derive a new nonspectral identity.
- Strength: neither conclusion follows from twofold mixing; Lebesgue
  spectrum is compatible with the zero-entropy, all-orders-mixing stress.
- Status: completed/registered as a spectral boundary, not a full proof.
