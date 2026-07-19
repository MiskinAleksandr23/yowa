# R-912: centered two-reroot attack on the strict scalar gate

## 0. Verdict

**THE TWO CENTERED READERS FORCE BOTH REROOTED SHAPES TO BE WEAKLY NULL /
AFTER THINNING ALL FOUR NATURAL SHAPE/TEST FAMILIES MAY BE BESSEL WHILE
THE DIAGONAL RESPONSE STAYS MACROSCOPIC / THE TWO REROOTED CONDITIONAL
RESPONSES ARE EXACTLY THE SAME PROJECTION AFTER UNITARY CONJUGACY, SO THEY
DO NOT PROVIDE TWO INDEPENDENT ENERGIES / THE SHAPE SPECTRAL MEASURES
CONVERGE TO THE CONVOLUTION OF THE TWO READER SPECTRAL MEASURES, AND THE
COMMON LIMIT SPECTRUM IS A POSITIVE SUBMEASURE OF THAT CONVOLUTION /
ZERO-ENTROPY TWO-SIDED PREDICTION REMAINS LOCAL TO EACH ENDPOINT AND DOES
NOT TRANSPORT A REMOTE SECRET BACK TO A DENSE INTERVAL / AN ERGODIC
ZERO-ENTROPY NONMIXING SYSTEM REALIZES THE FULL LITERAL CENTERED STRICT
TAIL WITH SUPERLACUNARY ENDPOINTS / THE MIXING-ONLY REMOTE-TO-LOCAL OR
TEMPORAL-REDUNDANCY DEFICIT REMAINS OPEN / NO COUNTEREXAMPLE AND NO
TRIPLE-MIXING THEOREM.**

Work in the audited finite-valued strict `s=2` branch of R-904/R-906.
Thus `T` is an invertible mixing zero-entropy transformation, `U` is its
Koopman operator, `phi,psi` are fixed nonzero centered bounded
finite-valued readers, and, after normalization by

```text
D=||phi||_2 ||psi||_2,
```

there are fully separated rows `(a_j,b_j)` such that

```text
xi_j=D^(-1)(U^(a_j)phi)(U^(b_j)psi) ->eta weakly,
||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta=||eta||_2^2 in (0,1).               (0.1)
```

Put `d_j=b_j-a_j`.  The within-row separation gives `|d_j|->infinity`.
After a harmless further thinning, the `d_j` have one sign and
superlacunary absolute values.  Define the two rerooted shapes

```text
F_j=D^(-1) phi U^(d_j)psi,
G_j=D^(-1) (U^(-d_j)phi) psi.                           (0.2)
```

They obey the exact identities

```text
F_j=U^(d_j)G_j,
xi_j=U^(a_j)F_j=U^(b_j)G_j.                            (0.3)
```

The genuinely new positive conclusions are:

1. Centeredness at both ends implies `F_j ->0` and `G_j ->0` weakly.
2. Their spectral measures have the unique weak-star limit

   ```text
   nu=mu_phi_bar * mu_psi_bar,                          (0.4)
   ```

   the convolution of the normalized reader spectral measures, and

   ```text
   mu_eta <=nu,             (nu-mu_eta)(circle)=1-theta. (0.5)
   ```

3. For a finite root partition `Q` detecting `eta`, the two large moving
   conditional projections are not independent.  They satisfy exactly

   ```text
   U^(a_j) E(F_j | U^(-a_j)Q)
    =E(xi_j|Q)
    =U^(b_j) E(G_j | U^(-b_j)Q).                       (0.6)
   ```

Thus a proposed Bessel square-sum cannot count the response twice.  Both
rerootings encode one and the same matrix coefficient.  The convolution
constraint (0.5) is real, but it is compatible with a strict nonzero
submeasure; it supplies no spectral singularity or compactness assertion.

The exact remaining sufficient statement can be phrased without mutual
information.  For the R-904 moving Schur pair

```text
X_t=U^t xi_i,
Y_t=U^t(xi_k-theta xi_j),                              (0.7)
```

one needs a uniform chronological anti-screening estimate which prevents
the synchronous covariance from being carried by `o(N)` bits of common
two-sided history.  For example, it would suffice to prove along one legal
`N`-first/rows-late diagonal that

```text
sum_(t<N) I(X_t;Y_t | (X,Y)_[0,t)) >=cN.               (0.8)
```

R-904 already gives the contradictory upper bound `o(N)`, but (0.8) is
not proved.  The two-reroot facts above do not imply it.

---

## 1. What centeredness proves for the two shapes

For every fixed `h in L2`, boundedness of `phi` and mixing give

```text
<F_j,h>
 =D^(-1)<U^(d_j)psi, conjugate(phi)h>
 ->D^(-1) E(psi) <1,conjugate(phi)h>=0.                (1.1)
```

Hence `F_j ->0` weakly.  The same proof, with the readers interchanged,
gives `G_j ->0` weakly.  Mixing also gives

```text
||F_j||_2^2=||G_j||_2^2
 =D^(-2) int |phi|^2 U^(d_j)|psi|^2 dmu ->1.           (1.2)
```

This is the exact use of the centering of **both** readers.  Without the
centering of `psi`, (1.1) can retain a fixed `phi` component; without the
centering of `phi`, the reverse reroot can do the same.

There is a stronger finite-dimensional form.  For every fixed finite
partition `Q`,

```text
||E(F_j|Q)||_2 ->0,             ||E(G_j|Q)||_2 ->0.     (1.3)
```

Indeed the range of conditional expectation onto `Q` is finite
dimensional, so weak convergence is norm convergence after projection.
The packet is also asymptotically invisible from either one of its own
endpoint values:

```text
||E(F_j|sigma(phi))||_2 ->0,
||E(F_j|sigma(U^(d_j)psi))||_2 ->0,                    (1.4)
```

and analogously for `G_j`.  For the moving partition in the second line,
sum on the finitely many atoms of `sigma(psi)` and apply mixing to
`phi` against each translated atom.  This is a literal two-share
secret-sharing statement: neither centered endpoint alone retains a
linear packet response.

Equations (1.1)--(1.4) do **not** make the translated packet weakly null.
For a root test `h`,

```text
<F_j,U^(-a_j)h>
 =<xi_j,h>
 =<G_j,U^(-b_j)h> -><eta,h>.                           (1.5)
```

Both the shape and the test move.  Qualitative mixing says nothing about
this diagonal pairing.

---

## 2. Four Bessel families still do not give a trace bound

The centered limit `eta` is itself orthogonal to constants: the means of
`xi_j` tend to zero by mixing across the within-row gap.  Put

```text
p_j=U^(-a_j)eta,                 q_j=U^(-b_j)eta.       (2.1)
```

Full endpoint separation and mixing make every fixed off-diagonal inner
product in the union `(p_j,q_j)` tend to zero.  The weak nullity from
Section 1 does the same for the shape families `(F_j)` and `(G_j)`.  A
standard recursive thinning therefore gives, for every `epsilon>0`, a
tail on which

```text
(F_j), (G_j), (p_j), (q_j)                              (2.2)
```

are all Bessel sequences with bounds arbitrarily close to their diagonal
bounds.  One may also make all cross-row inner products among the four
families summable.  The possible same-row inner product `<F_j,G_j>` only
changes the Bessel bound of their union by a fixed factor.

Nevertheless (1.5) with `h=eta` says

```text
<F_j,p_j>=<G_j,q_j>=<xi_j,eta> ->theta>0.               (2.3)
```

Bessel controls the coefficients of **one fixed vector** against a
Bessel family.  It does not control the diagonal of a matrix whose row
and column vectors both move.  A Hilbert--Schmidt or compact common
operator would control such a diagonal; the literal operators

```text
M_phi U^(d_j),                  M_psi U^(-d_j)           (2.4)
```

move with `j` and have no such compactness.

### Exact bilateral-shift firewall

This failure is already exact in pure Hilbert geometry.  On `ell2(Z)` let
`Ue_n=e_(n+1)`, take `alpha=3/5`, `beta=4/5`, and choose superlacunary
integers `a_j,b_j,s_j`, with `d_j=b_j-a_j`.  Set

```text
eta=alpha e_0,
xi_j=alpha e_0+beta e_(s_j),
F_j=U^(-a_j)xi_j,                G_j=U^(-b_j)xi_j.      (2.5)
```

Choose the supports disjoint across rows.  Then

```text
xi_j ->eta weakly,       ||xi_j||=1,
<xi_i,xi_j>=alpha^2=||eta||^2=9/25,
F_j=U^(d_j)G_j,                                           (2.6)
```

and all four families in (2.2) are Bessel (the individual shape families
are orthonormal), while both diagonal coefficients in (2.3) equal `9/25`.
This is not a probability or multiplication model and is not a
counterexample.  It proves precisely that unitary covariance, two
rerootings, strict Gram geometry and Bessel estimates alone cannot close
the gate.

---

## 3. The two conditional responses are one projection

Because finite simple functions are dense, choose a finite partition `Q`
such that

```text
h=E(eta|Q) !=0.                                         (3.1)
```

Equation (1.5) gives

```text
<F_j,U^(-a_j)h> ->||h||_2^2,
<G_j,U^(-b_j)h> ->||h||_2^2.                           (3.2)
```

Thus both moving conditional projections have a uniform positive norm:

```text
liminf ||E(F_j|U^(-a_j)Q)||_2 >=||h||_2,
liminf ||E(G_j|U^(-b_j)Q)||_2 >=||h||_2.               (3.3)
```

At first sight (3.3) looks like two remote predictors separated by
`d_j`.  It is not.  Conditional expectation is covariant under `U`, and
`U^(d_j)(U^(-b_j)Q)=U^(-a_j)Q`.  Therefore

```text
E(F_j|U^(-a_j)Q)
 =U^(d_j) E(G_j|U^(-b_j)Q),                            (3.4)
```

and translating to the physical root gives exactly (0.6).  Consequently
their squared norms, prediction errors and every conditional response
coincide.  Adding the two estimates in (3.3) merely writes the same energy
in two coordinate charts.

To obtain a genuine two-arm gain one would need, for example, prediction
of the **same** rooted shape from two separated sigma-fields without
conjugating the target, or a compact operator transporting one predictor
to the other.  Neither statement follows from (0.1)--(0.3).

---

## 4. Spectral convolution and the strict residual measure

Let `mu_phi_bar` and `mu_psi_bar` denote the probability spectral measures
of `phi/||phi||_2` and `psi/||psi||_2`.  For every fixed integer `n`,

```text
<U^n F_j,F_j>
 =D^(-2) int [(U^n phi) conjugate(phi)]
                 U^(d_j)[(U^n psi) conjugate(psi)] dmu
 ->D^(-2)<U^n phi,phi><U^n psi,psi>.                   (4.1)
```

Only ordinary twofold mixing is used: the two bracketed expressions are
fixed bounded functions and their relative shift is `d_j`.  The last
quantity is the `n`-th Fourier coefficient of

```text
nu=mu_phi_bar * mu_psi_bar.                             (4.2)
```

Fourier coefficients determine measures on the circle, so

```text
mu_(F_j)=mu_(G_j)=mu_(xi_j) ->nu weak-star.             (4.3)
```

The equality at every `j` follows from (0.3), not just in the limit.
Thus the two rerootings do not produce two different spectral
constraints.

Weak convergence `xi_j ->eta` and lower semicontinuity of norm imply, for
every trigonometric polynomial `P`,

```text
int |P|^2 dmu_eta
 =||P(U)eta||_2^2
 <=liminf ||P(U)xi_j||_2^2
 =int |P|^2 dnu.                                       (4.4)
```

Approximation of nonnegative continuous functions (or Fejer--Riesz
factorization) yields the measure inequality

```text
mu_eta<=nu.                                             (4.5)
```

Since `nu(circle)=1` and `mu_eta(circle)=theta`, the residual measure

```text
omega=nu-mu_eta                                         (4.6)
```

is positive and has mass `1-theta`.  In fact, for
`r_j=xi_j-eta`, direct expansion of Fourier coefficients gives

```text
mu_(r_j) ->omega weak-star.                             (4.7)
```

This is a clean spectral form of the strict branch: a mass-`theta` common
component sits inside the reader convolution and a mass-`1-theta`
residual escapes weakly.

No contradiction follows.  A convolution of two continuous/Rajchman
reader measures can have a nonzero submeasure belonging to the original
Koopman spectrum.  Proving that the maximal spectral type is disjoint from
the relevant convolution would close this branch, but that disjointness is
an additional spectral hypothesis, not a consequence of mixing and zero
entropy.  In particular, (4.5) gives domination, not absolute continuity
with respect to Lebesgue measure and not a compact intertwiner.

---

## 5. Two-sided zero-entropy prediction stays beside each endpoint

Let `P=sigma(phi) join sigma(psi)`.  Since `h_mu(T,P)=0`, the present
`P`-symbol is measurable from its complete `P`-past and, by invertibility,
from its complete `P`-future.  Consequently, for every fixed block length
`N` and `epsilon>0`, there is a finite `L=L(N,epsilon)` such that

```text
H(P_[0,N) | P_[-L,0))<epsilon,
H(P_[0,N) | P_[N,N+L))<epsilon.                        (5.1)
```

For an `N`-first/rows-late Schur triple one may then make every physical
gap larger than `2L+N`.  Each of the six endpoint blocks has accurate
past and future predictors, and all predictor windows remain in six
disjoint neighborhoods.  Formula (5.1) therefore explains the temporal
screening but does not merge the neighborhoods or create a dense interval
containing linearly many fresh innovations.

Iterating a finite predictor until it crosses a superlacunary row gap is
not uniform: the number of iterations grows with the gap and the error
accumulates, while zero entropy supplies no quantitative coding radius.
Using both time directions changes neither issue.

There is also an independent sequence-entropy warning.  Saleski's
`Sequence entropy and mixing` (J. Math. Anal. Appl. 60 (1977)) shows that
mixing permits sparse subsequences with full sequence entropy for finite
partitions even when ordinary Kolmogorov--Sinai entropy is zero.  This is
used here only as a firewall against the heuristic that sparse anchors
must inherit the dense-interval `o(N)` rate.  It neither proves nor refutes
the literal packet gate.

---

## 6. A global literal centered strict-tail firewall missing only mixing

The following construction keeps substantially more provenance than an
abstract information model.

Let `(X_0,nu,S)` be a mixing-of-all-orders zero-entropy system.  Such
standard systems exist; for example one may take a time-one map of the
classical horocycle flow (zero entropy, and mixing of all degrees by
Marcus).  Let `R:z ->z+1` on the four-cycle `K=Z/4Z`, and set

```text
T=R x S.                                                (6.1)
```

Because `S` is weakly mixing and `R` is ergodic, `T` is ergodic.  It has
zero entropy, but it is not mixing because of its four-cycle eigenfactor.

On `K`, choose the fair signs

```text
f=(+,+,-,-),                 g=(+,-,+,-),
h=fg=(+,-,-,+).                                        (6.2)
```

Thus `E f=E g=E h=0` and `f^2=g^2=h^2=1`.  On `X_0`,
choose sign functions `B,C` with nonzero means

```text
E B=p,             E C=q,             0<|p|,|q|<1.     (6.3)
```

Define two fixed finite-valued centered readers on `K x X_0` by

```text
phi(z,x)=f(z)B(x),                  psi(z,x)=g(z)C(x).  (6.4)
```

Both are fair signs despite the biased base readers.  Choose fully
separated superlacunary endpoints, all divisible by four; for example

```text
a_j=4*1000^j,
d_j=40*1000^j,
b_j=44*1000^j.                                        (6.5)
```

The finite factor returns exactly at every endpoint.  Hence

```text
xi_j=h(z)(U_S^(a_j)B)(x)(U_S^(b_j)C)(x).               (6.6)
```

Mixing of order three and four in the base gives

```text
xi_j ->eta=pq h weakly,
||xi_j||_2=1,
<xi_i,xi_j> ->p^2q^2=||eta||_2^2=:theta in (0,1).      (6.7)
```

The packet means tend to zero (in fact the four-cycle factor makes the
limiting mean zero), both readers are centered, all endpoints and gaps
are superlacunary, the two reroot identities (0.3) are literal, and the
one fixed finite partition still has interval complexity `o(N)` because
`h_mu(T)=0`.  Thus this is a genuine infinite strict tail for two fixed
centered readers on one ergodic zero-entropy scalar action.

It is **not** a counterexample: `T` is not mixing.  For example
`U^(4n)f=f`, so correlations on the four-cycle do not decay.  The common
packet component in (6.7) is stored in this nonmixing finite factor.  The
model proves the sharp scope statement

```text
centered fixed readers + literal separated shifts + two rerootings
+ zero entropy + strict Gram tail
    do not close G_2 without quantitatively using mixing.               (6.8)
```

Replacing the four-cycle secret by a mixing zero-entropy common process
while preserving the fixed-reader equations at every superlacunary scale
is exactly the missing global-consistency problem; doing so would amount
to constructing the forbidden strict mixing packet tail, not to a soft
firewall.

---

## 7. Exact remaining gate and status ledger

The two-reroot attack leaves the following narrow statement.

### `G_R912-centered-two-reroot-remote-to-local-deficit`

> Under (0.1)--(0.3) with **mixing** `T`, use the fact that the same two
> centered finite readers generate every superlacunary row to prove a
> uniform positive-density innovation/temporal-redundancy deficit for one
> legal moving Schur triple, such as (0.8), or an equivalent linear block
> mutual-information lower bound.

What has been settled is

```text
both rerooted shapes weakly null;                                  PROVED
fixed and own-endpoint conditional blindness;                     PROVED
simultaneous Bessel thinning of all natural families;             PROVED
macroscopic diagonal survives those Bessel bounds;                PROVED
two moving reroot projections are one conjugate projection;       PROVED
shape spectral limit = normalized reader convolution;             PROVED
mu_eta is a mass-theta submeasure of that convolution;             PROVED
two-sided zero-entropy local prediction;                           PROVED
remote-to-local transport across a moving superlacunary gap;       OPEN
uniform temporal-redundancy deficit / linear block MI;             OPEN
strict gate G_2 or triple mixing;                                  OPEN
higher gates and universal multiple mixing;                        OPEN
counterexample to mixing implying triple mixing;                   NOT CLAIMED
```

The substantive surviving input is not a second reroot, an extra Bessel
family, or ordinary spectral convolution.  It is the global compatibility
of one **mixing** scalar orbit with centered fixed readers at every row and
every scale.  No argument in R-912 turns that compatibility into the
required quantitative chronological deficit.

---

## 8. Reproducibility

Run

```bash
python3 verify_r912_centered_two_reroot_attack.py
sha256sum -c centered_two_reroot_attack_r912.sha256
```

The checker verifies the exact bilateral-shift firewall, superlacunary
arithmetic, four-cycle centered reader ledger, strict-limit formulas,
spectral convolution on finite Fourier data, conditional conjugacy in a
finite model, and all pinned dependencies.  It does not prove the open
remote-to-local deficit, `G_2`, triple mixing, or the universal theorem.
