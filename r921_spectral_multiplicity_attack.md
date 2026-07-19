# R-921: strict residual spectrum, approximate multiplicity, and the literal-reader rank barrier

## 0. Verdict

**THE STRICT RESIDUAL DOES FORCE ARBITRARILY MANY FINITE-WINDOW
ALL-SHIFT CHANNELS, AND IT FORCES COUNTABLY INFINITE SPECTRAL
MULTIPLICITY IN THE HILBERT ULTRAPOWER / THE CENTERED LITERAL REROOT
SHAPES GIVE THE SAME CONCLUSION FOR THE WHOLE READER CONVOLUTION / THIS
DOES NOT DESCEND TO SPECTRAL MULTIPLICITY OF THE ORIGINAL KOOPMAN
OPERATOR / IN FACT EVERY AUDITED COMMON-LIMIT/RESIDUAL SPECTRAL IDENTITY
HAS AN EXACT MULTIPLICITY-ONE RAJCHMAN MODEL IN WHICH THE COMMON VECTOR
AND ALL RESIDUALS GENERATE THE SAME CYCLIC SPACE / THE TWO REROOTS OF
ONE ROW ARE EXACTLY THE SAME CYCLIC CHANNEL / ALIGNING DIFFERENT
LITERAL ROWS EXPOSES A THREE-BLOCK CORRELATION WHOSE VANISHING IS A
SPECIAL CASE OF THE TRIPLE-MIXING RELEASE BEING SOUGHT / HOST ONLY
FORCES AN UNLOCALIZED AMBIENT ABSOLUTELY-CONTINUOUS BAND, AND EVEN
GENUINE COUNTABLE LEBESGUE MULTIPLICITY IS COMPATIBLE WITH ZERO ENTROPY /
NO CONTRADICTION, NO COUNTEREXAMPLE, AND `G_2` REMAINS OPEN.**

Work in the audited strict `s=2` branch of R-912/R-917.  Thus `T` is an
invertible mixing zero-entropy transformation, `U` is its Koopman unitary,
and fixed bounded centered finite-valued readers `phi,psi` give fully
separated rows `(a_j,b_j)`.  With

```text
D=||phi||_2 ||psi||_2,
xi_j=D^(-1)(U^(a_j)phi)(U^(b_j)psi),
xi_j ->eta weakly,
||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta=||eta||_2^2 in (0,1),              (0.1)
```

put

```text
r_j=xi_j-eta,
d_j=b_j-a_j,
F_j=D^(-1)phi U^(d_j)psi=U^(-a_j)xi_j,
G_j=D^(-1)(U^(-d_j)phi)psi=U^(-b_j)xi_j.              (0.2)
```

R-912 proves

```text
r_j ->0 weakly,               mu_(r_j) ->omega,
F_j,G_j ->0 weakly,           mu_(F_j)=mu_(G_j) ->nu,
mu_eta+omega=nu,
omega(circle)=1-theta>0,                                (0.3)
```

where

```text
nu=mu_phi_bar * mu_psi_bar.                             (0.4)
```

The new positive statement here is the exact finite-window/ultrapower
multiplicity consequence of (0.3).  It is the strongest conclusion one
can obtain from the common vector and strict residual without an
additional compactness or graph-release input.  The report then gives a
multiplicity-one model for the complete split `mu_eta+omega=nu`, not just
for its total masses.  Finally it computes the precise nonlinear
literal-reader coefficient which a descent to the original space would
have to control.

---

## 1. A finite-window approximate-multiplicity lemma

The following elementary lemma records exactly what weak escape plus a
nonzero limiting spectral measure supplies.

### Lemma 1.1 (arbitrarily many approximate cyclic channels)

Let `V` be a unitary on a Hilbert space and let `(v_j)` be bounded with

```text
v_j ->0 weakly,                 mu_(v_j) ->rho weak-star, (1.1)
```

where `rho` is a nonzero finite measure on the circle.  For every
`M,L>=1` and `epsilon>0`, there are distinct late indices
`j_1,...,j_M` such that

```text
|<V^n v_(j_k),v_(j_l)>|<epsilon
             (k!=l, |n|<=L),                            (1.2)

|<V^n v_(j_k),v_(j_k)>-rho_hat(n)|<epsilon
             (1<=k<=M, |n|<=L).                         (1.3)
```

**Proof.**  First go far enough that (1.3) holds for every candidate
index.  Choose the indices recursively.  Once `j_1,...,j_(k-1)` are
fixed, weak convergence of `v_j` to zero makes

```text
<V^n v_(j_l),v_j> ->0
```

for the finitely many pairs `l<k`, `|n|<=L`.  Choose `j_k` beyond their
common threshold.  Conjugacy and replacing `n` by `-n` give the reverse
orientation as well.  This proves (1.2).  `QED`

Applied to `v_j=r_j` and `rho=omega`, strictness in (0.3) makes this a
genuine nonzero family.  Applied to either literal shape `F_j` or `G_j`,
it gives the same conclusion with `rho=nu`.  The latter application uses
the fixed-reader origin in an essential but limited way: centeredness of
the two fixed readers and mixing are what proved `F_j,G_j ->0` in R-912.

Thus every prescribed finite matrix spectral test sees as many almost
orthogonal copies of `omega` and `nu` as desired.  This is stronger than
ordinary pairwise Gram orthogonality at time zero.  It is still a
finite-window statement.

### Corollary 1.2 (exact countable multiplicity in the Hilbert ultrapower)

Let `cal U` be a free ultrafilter and let `V^cal U` act on the Hilbert
ultrapower.  Choose a triangular array `j(k,m)`, `1<=k<=m`, by Lemma 1.1
with

```text
M=L=m,                    epsilon=1/m.                  (1.4)
```

For fixed `k`, put

```text
v^(k)=[v_(j(k,m))]_(m ->cal U).                         (1.5)
```

Then, for every integer `n`,

```text
< (V^cal U)^n v^(k),v^(l)> =0               (k!=l),
< (V^cal U)^n v^(k),v^(k)> =rho_hat(n).      (1.6)
```

Consequently `V^cal U` contains countably many mutually orthogonal
reducing cyclic subspaces, each unitarily equivalent to the cyclic
representation with measure `rho`.

For the actual residuals this gives countably infinite `omega`-multiplicity
in `U^cal U`.  Moreover the constant ultrapower copy of `eta` is
all-shift orthogonal to all those residual copies:

```text
<(U^cal U)^n eta,v^(k)>
 =lim_(m ->cal U)<U^n eta,r_(j(k,m))>=0.                 (1.7)
```

If `mu_eta` and `omega` overlap, (1.7) even gives infinite multiplicity on
their overlap in the ultrapower.  Applying the construction to the
literal shapes gives countably many exact `nu` channels there as well.

This conclusion is real, but it is not a conclusion about the original
separable Koopman representation.  Hilbert ultrapowers turn approximate
orthogonality into exact orthogonality.  They can increase spectral
multiplicity even when the original unitary has simple spectrum.

There is a second descent obstruction.  Although every `mu_(r_j)` is
absolutely continuous with respect to the original maximal spectral type
`sigma_U`, weak-star limits need not preserve that absolute continuity.
The measure `omega` is automatically represented by `U^cal U`; it need
not be the spectral measure of any fixed vector in the original space.
Uniform integrability of the moving Radon--Nikodym densities would repair
this particular defect, but no such estimate follows from (0.1)--(0.4).

---

## 2. Exact multiplicity-one model for the whole strict spectral split

The failure of descent is not merely a warning about ultrafilters.  The
complete spectral package has a multiplicity-one realization.

First note that `nu`, `mu_eta`, and `omega` are Rajchman measures.  The
reader measures are Rajchman because `T` is mixing, and

```text
nu_hat(n)=mu_phi_bar_hat(n) mu_psi_bar_hat(n) ->0.       (2.1)
```

The spectral measure of the centered vector `eta` is Rajchman, and
`omega_hat=nu_hat-mu_eta_hat` also tends to zero.

We use the standard band property: if `lambda` is Rajchman and
`h in L1(lambda)`, then `h lambda` is Rajchman.  Indeed approximate `h`
in `L1(lambda)` by a trigonometric polynomial.  Its Fourier coefficients
are finite linear combinations of translates of `lambda_hat`; the
approximation error bounds every Fourier coefficient uniformly.

Write

```text
p=dmu_eta/dnu,                  q=1-p=domega/dnu.        (2.2)
```

Thus `0<=p,q<=1`, `int p dnu=theta`, and `int q dnu=1-theta`.
On the multiplicity-one spectral representation

```text
H=L2(nu),                  (Vf)(zeta)=zeta f(zeta),      (2.3)
```

define, for a superlacunary sequence `N_j`,

```text
eta_0=sqrt(p),
s_j=zeta^(N_j)sqrt(q),
x_j=eta_0+s_j.                                        (2.4)
```

Then

```text
mu_(eta_0)=mu_eta,
mu_(s_j)=omega                    for every j,
s_j ->0 weakly,
x_j ->eta_0 weakly,
||x_j||_2^2 ->1,
<x_i,x_j> ->theta                 uniformly in the tail,
mu_(x_j) ->nu weak-star.                                  (2.5)
```

For example, weak nullity of `s_j` tests the Fourier coefficient at
`N_j` of an `L1(nu)` density.  Every cross term in the norm and Gram
formulas is a Fourier coefficient of one of

```text
sqrt(pq) nu,                  q nu,                       (2.6)
```

and therefore vanishes when `N_i`, `N_j`, and `N_i-N_j` escape.  The
spectral-measure assertion follows by the same calculation after inserting
one fixed power `zeta^n`.

The unitary in (2.3) has spectral multiplicity one.  More sharply,

```text
s_j=V^(N_j)s_0,
cyc(V,s_j)=cyc(V,s_0)                 for every j.       (2.7)
```

In the especially transparent proportional split

```text
mu_eta=theta nu,                 omega=(1-theta)nu,      (2.8)
```

both `eta_0=sqrt(theta)` and every `s_j` are cyclic for all of `H`.
Thus

```text
cyc(V,eta_0)=cyc(V,s_j)=H                              (2.9)
```

even though every fixed coefficient
`<V^n eta_0,s_j>` tends to zero.  Pointwise decay against the countable
orbit of `eta_0` does not imply that the norm of the projection onto its
cyclic space tends to zero; in (2.9) that projection has full residual
norm `sqrt(1-theta)`.

The two-reroot unitary ledger can also be retained.  Choose
superlacunary `M_j`, set

```text
a_j=M_j,             b_j=3M_j,             N_j=5M_j,
F_j^0=V^(-a_j)x_j,   G_j^0=V^(-b_j)x_j.                 (2.10)
```

All four exponents in the two displayed vectors escape, so
`F_j^0,G_j^0 ->0` weakly, while exactly

```text
F_j^0=V^(b_j-a_j)G_j^0,
x_j=V^(a_j)F_j^0=V^(b_j)G_j^0.                          (2.11)
```

Hence the model retains the common vector, the exact positive residual
measure, strict tail Gram geometry, both weak-null reroots, full endpoint
separation, and the exact scalar-power reroot identities, all inside a
mixing multiplicity-one unitary representation.

It deliberately does **not** realize `x_j` as the pointwise product of
two fixed probability-space readers.  It is not a Koopman counterexample
and not a counterexample to triple mixing.  Its role is exact: every
linear spectral consequence of R-912, including the entire measure split
rather than only its masses, is compatible with original multiplicity
one.  A successful descent must use the nonlinear fixed-reader
multiplication which the spectral functor forgets.

---

## 3. Why the two literal reroots do not double rank

For every actual row, bilateral cyclicity gives identically

```text
cyc(U,r_j)
 =cyc(U,U^(-a_j)r_j)
 =cyc(U,U^(-b_j)r_j).                                  (3.1)
```

The two reroots are coordinate charts of one vector, not two spectral
copies.  The same is true of `xi_j,F_j,G_j`.  Thus the strict residual
mass cannot be counted once at each endpoint.

Nor does weak orthogonality to the common vector give an orthogonal
reducing band.  From `r_j ->0` one has

```text
<U^n eta,r_j> ->0                    for every fixed n,  (3.2)
```

but passing from (3.2) to

```text
||P_(cyc(U,eta)) r_j||_2 ->0                          (3.3)
```

requires uniformity over the whole unit ball of the cyclic space.  The
simple model (2.8)--(2.9) makes (3.3) maximally false.

One can now see exactly where the literal fixed readers would have to
enter.  Align the `a` endpoints of two shapes.  For every fixed integer
`n`, direct multiplication gives

```text
<U^n F_i,F_j>
 =D^(-2) int [(U^n phi) conjugate(phi)]
              (U^(n+d_i)psi)(U^(d_j)conjugate(psi)) dmu. (3.4)
```

The first bracket is one fixed local observable.  Along superlacunary
`i<j`, its root cluster and the two centered `psi` endpoints are pairwise
far apart.  Triple mixing would make (3.4) converge to

```text
E[(U^n phi)conjugate(phi)] E[psi] E[conjugate(psi)]=0.  (3.5)
```

Twofold mixing does not control this three-block correlation: the product
of the two remote `psi` values is itself a moving test.  Thus even the
natural uniform all-shift orthogonality statement for distinct aligned
literal shapes invokes a special triple-mixing release.

The residual reroots only add the moving terms `U^(-a_j)eta` to (3.4).
Their individual fixed-vector coefficients vanish, but no norm-uniform
cyclic projection estimate follows, as (2.9) shows.  At the physical root,
coefficients such as

```text
<U^n r_i,r_j>                                           (3.6)
```

expand into four fixed-reader slots at two moving rows.  Controlling the
full late-late all-shift matrix in (3.6) is at least as strong as the
missing higher-order release; it is not a consequence of the time-zero
Schur Gram limit.

There is no contradiction between this observation and Lemma 1.1.
Recursive thinning controls every fixed finite spectral window against
previously frozen vectors.  A rank statement in the original space needs
one fixed family of mutually orthogonal **whole cyclic subspaces**, hence
all shifts simultaneously and in norm.  That is exactly the quantifier
which thinning sends into the ultrapower rather than back into `L2(mu)`.

---

## 4. Host's theorem and the entropy/multiplicity endpoint

Host's singular-spectrum theorem closes one branch cleanly: a mixing
system whose whole centered maximal spectral type is singular is mixing
of all orders.  Therefore a hypothetical strict `G_2` tail already forces

```text
(sigma_U)_ac !=0.                                      (4.1)
```

The conclusion (4.1) is ambient.  It does not imply that `mu_eta`, `nu`,
or `omega` lies in the original AC band.  In particular:

1. `mu_eta` is an original vector measure, but may live in a singular
   reducing summand of a mixed-spectrum system.
2. `nu` and `omega` are weak-star limits of moving vector measures and
   need not even be absolutely continuous with respect to `sigma_U`.
3. Spectral projections onto the AC and singular bands are not positive
   conditional expectations and are not multiplicatively closed, so the
   fixed-reader product cannot simply be projected band by band.

Thus R-912's domination `mu_eta<=nu` does not localize Host's AC output to
the strict channel.  Conversely, the ultrapower copies from Section 1 do
not let one apply Host again: they live in a generally nonseparable
operator ultrapower, not in a fixed standard probability factor to which
the original entropy and joining theorem can be transferred.

Even a successful proof of genuine countably infinite Lebesgue
multiplicity in the original Koopman operator would not by itself
contradict zero entropy.  The standard time-one horocycle example is
mixing, has zero entropy, and has countable Lebesgue spectrum on the
centered space; it is in fact mixing of all orders.  This separates three
notions which the proposed route would otherwise conflate:

```text
many orthogonal spectral channels
    != independent measurable factors
    != positive Kolmogorov--Sinai entropy.              (4.2)
```

Hence spectral multiplicity is not a branch-closing invariant here.  A
spatialization theorem turning the channels into independent finite
partitions, or a much stronger finite-multiplicity hypothesis imposed on
the original system, would be additional input.

---

## 5. Exact remaining spectral gate

The spectral attack has two separate missing arrows.

### `G_R921-original-rank-and-spatialization`

> Starting from the literal products of the same two centered readers at
> every fully separated row, first convert the finite-window/ultrapower
> copies of `omega` or `nu` into a fixed nonzero family of mutually
> orthogonal reducing channels in the **original** Koopman space, with a
> uniform all-shift estimate not equivalent to assuming the triple
> correlation release (3.4).  Then convert that rank into a forbidden
> measurable or entropy structure; spectral multiplicity alone is not
> forbidden by zero entropy.

The first arrow already fails for the exact simple-spectrum model in
Section 2 once multiplication provenance is deleted.  Attempting to use
that provenance through the most direct aligned coefficient produces
(3.4), a three-block correlation.  The second arrow fails for the
horocycle stress even if original countable Lebesgue multiplicity is
granted.

The exact ledger is therefore

```text
strict mass omega(circle)=1-theta>0;                         PROVED
arbitrarily many finite-window omega channels;               PROVED
countably infinite omega multiplicity in U-ultrapower;       PROVED
same approximate/ultrapower conclusion for literal shapes nu; PROVED
constant eta copy all-shift orthogonal to ultrapower residuals; PROVED
original spectral multiplicity greater than one;             NOT IMPLIED
two endpoint reroots give two cyclic copies;                  FALSE
aligned literal-shape release from twofold mixing;            OPEN / CIRCULAR
Host forces some ambient AC spectrum under failure;           KNOWN
Host localizes that AC band to eta, nu, or omega;              NO
countable Lebesgue multiplicity contradicts zero entropy;      FALSE
G_2 / triple mixing;                                          OPEN
universal multiple mixing;                                    OPEN
counterexample to the theorem;                                NOT CLAIMED
```

The spectral residual is therefore useful as an exact diagnosis, but it
does not currently shorten the theorem-strength bottleneck.  The missing
force remains global nonlinear compatibility of one mixing scalar orbit
with the same two centered readers at every scale.

---

## 6. Reproducibility

Run

```bash
python3 verify_r921_spectral_multiplicity_attack.py
sha256sum -c spectral_multiplicity_attack_r921.sha256
```

The checker verifies the exact multiplicity-one Haar model, the common
cyclic-space firewall, arbitrary finite-window approximate channels,
two-reroot identities with escaping supports, and a finite exact shadow of
the literal aligned coefficient (3.4).  It pins the audited R-912/R-917
inputs.  It does not prove Host's theorem, an original-space multiplicity
descent, `G_2`, triple mixing, or the universal theorem.
