# R-917: independent hostile audit of frozen R-912

## 0. Verdict

**PASS / BOTH REROOTED SHAPES ARE WEAKLY NULL FOR THE STATED AND
NECESSARY CENTERING REASONS / ONE COMMON THINNING CAN MAKE ALL FOUR
ALIGNED FAMILIES BESSEL, BUT BESSEL HAS NO MOVING-DIAGONAL TRACE
CONSEQUENCE / THE TWO CONDITIONAL RESPONSES ARE THE SAME PROJECTION IN TWO
COORDINATE CHARTS / THE FOURIER SIGNS, SPECTRAL CONVOLUTION, DOMINATION
`mu_eta <= nu`, AND POSITIVE RESIDUAL MEASURE ARE CORRECT / ZERO-ENTROPY
PREDICTION IS ONLY LOCAL AND HAS NO UNIFORM CODING RADIUS ACROSS THE
MOVING GAP / THE FOUR-CYCLE PRODUCT IS A VALID CENTERED LITERAL STRICT
TAIL AND MIXING IS EXACTLY THE MISSING HYPOTHESIS / NO COUNTEREXAMPLE IS
CLAIMED / `G_2` REMAINS OPEN.**

No substantive defect was found in frozen R-912.  Its positive content is
limited but genuine.  It eliminates the hope that the two natural
rerootings automatically provide two independent prediction energies or a
spectral contradiction.  It also gives a sharp scalar-action firewall
which retains fixed centered readers, literal fully separated shifts,
zero entropy and the strict Gram/Schur ledger, while deliberately failing
mixing.

R-912 does not prove its remote-to-local/chronological anti-screening
statement.  It therefore does not close `G_2`, triple mixing, any higher
gate, or the universal multiple-mixing problem.

---

## 1. Frozen provenance and reproduction

The primary manifest
`centered_two_reroot_attack_r912.sha256` has SHA-256

```text
6e8468cd81cc4a0db94f2e49b45b946eb43e80f749110945eb1b0dec2b44a4b5.
```

It freezes

```text
d8b61edb516b711ad6ad2c2d062326fc42a44020861c01dd5d9289dedbfedd41
  r912_centered_two_reroot_attack.md

194ebab3d5f17b0b99b44bdf8e511ac2e24dc79a79000b5be092ee62b056a278
  verify_r912_centered_two_reroot_attack.py.
```

The primary checker and every primary manifest entry pass.  This audit did
not edit any primary artifact.

The independent checker uses different rational parameters, a different
finite conditional-expectation model, an exact Gaussian-rational Fourier
calculation on fourth roots, a finite two-sided prediction shadow, and a
five-row centered four-cycle law.  These calculations audit algebra and
scope; they do not prove the open mixing deficit.

---

## 2. Weak-null reroots and the exact Bessel scope

Write

```text
F_j=D^(-1) phi U^(d_j)psi,
G_j=D^(-1) (U^(-d_j)phi)psi,
d_j=b_j-a_j.                                             (2.1)
```

For fixed `h in L2`, boundedness of the finite-valued reader `phi` makes
`conjugate(phi)h` an admissible `L2` mixing test, so

```text
<F_j,h>
 =D^(-1)<U^(d_j)psi,conjugate(phi)h> ->0                 (2.2)
```

because `E psi=0` and `|d_j|->infinity`.  Reversing the two readers gives
`G_j ->0` because `E phi=0`.  Thus both centering hypotheses are used at
the correct endpoint.  Mixing applied to the squared readers also gives
the common norm limit one.  Projection onto any fixed finite-dimensional
partition consequently converges in norm to zero.

The own-endpoint claims are also legal.  For `sigma(phi)`, integrate over
its finitely many atoms and mix the remote centered `psi`.  For the moving
`sigma(U^(d_j)psi)`, translate each of the finitely many `psi` atoms and
mix it against centered `phi`.  This proves endpoint blindness; it does
not apply to the simultaneously moving root test
`U^(-a_j)h`.

For the Bessel assertion, full separation includes

```text
|a_j|, |b_j|, |a_j-b_j| ->infinity,                     (2.3)
```

so, since `eta` is centered, mixing makes
`p_j=U^(-a_j)eta` and `q_j=U^(-b_j)eta` weakly null.
Together with (2.2), there are exactly four bounded weak-null sequences.
A single recursive choice of indices can require, at stage `m`, every
inner product between each new vector and every earlier vector from all
four families to be at most (say) `2^(-m-n)`.  The resulting Gram row sums
are finite, so all four families are Bessel simultaneously and every
cross-row family pairing is summable.

This conclusion is only along the common thinned row sequence.  It says
nothing about a moving diagonal.  In particular,

```text
<F_j,p_j>=<G_j,q_j> ->theta>0                            (2.4)
```

is compatible with all four Bessel estimates.  The independent bilateral
shift check realizes (2.4) with all cross-row inner products exactly zero.
Thus R-912 uses Bessel at precisely its valid strength and does not smuggle
in a Hilbert--Schmidt trace bound.

---

## 3. Conditional conjugacy counts one response, not two

The three identities

```text
F_j=U^(d_j)G_j,
xi_j=U^(a_j)F_j=U^(b_j)G_j,
b_j=a_j+d_j                                                (3.1)
```

give, by covariance of conditional expectation,

```text
E(F_j | U^(-a_j)Q)
 =U^(d_j) E(G_j | U^(-b_j)Q).                            (3.2)
```

Indeed `U^(d_j)(U^(-b_j)Q)=U^(-a_j)Q`.  Translating (3.2)
to the physical root yields on both sides exactly

```text
E(xi_j | Q).                                             (3.3)
```

The lower projection norms obtained from a finite partition detecting
`eta` are therefore equal copies of one energy.  Squared norms cannot be
added as independent arms: it is the same projection in two coordinate charts.
The audit checker verifies (3.2)--(3.3) on a
nontrivial cyclic probability space with a genuinely nontrivial
conditional expectation and signed `a_j`.

---

## 4. Spectral Fourier convention, domination, and residual

For the convention `U f=f o T`, direct multiplication gives, for every
fixed integer `n`,

```text
<U^n F_j,F_j>
 =D^(-2) int [(U^n phi) conjugate(phi)]
          U^(d_j)[(U^n psi) conjugate(psi)] dmu.          (4.1)
```

Twofold mixing separates the two fixed brackets.  Hence the limit of the
`n`-th spectral coefficient is

```text
<U^n phi,phi>/||phi||_2^2
 times <U^n psi,psi>/||psi||_2^2.                        (4.2)
```

With the standard coefficient convention this is exactly the Fourier
coefficient of the circle convolution

```text
nu=mu_phi_bar * mu_psi_bar.                              (4.3)
```

No reflection or conjugate measure is missing.  Because `F_j`, `G_j` and
`xi_j` differ by powers of the same unitary, their spectral measures are
equal for each `j`; Fourier uniqueness then gives weak-star convergence
to `nu`.

For every trigonometric polynomial `P`, weak convergence of `xi_j` to
`eta` and boundedness of `P(U)` imply

```text
||P(U)eta||_2^2
 <=liminf_j ||P(U)xi_j||_2^2
 =int |P|^2 dnu.                                        (4.4)
```

Fejer--Riesz (equivalently, uniform approximation of the square root of a
nonnegative continuous function) upgrades (4.4) to

```text
mu_eta <= nu.                                            (4.5)
```

This is genuine measure domination, not merely total-mass comparison.
Since the masses are `theta` and one, respectively,

```text
omega=nu-mu_eta >=0,             omega(circle)=1-theta. (4.6)
```

Expanding the four spectral terms of `xi_j-eta` shows coefficientwise
convergence to `nu-mu_eta`, so the asserted residual spectral limit is
also correct.  The independent checker tests the non-real Fourier
coefficient convention, convolution, domination against several complex
polynomials, and the exact positive residual on a four-point circle.

Domination supplies neither Lebesgue absolute continuity nor spectral
disjointness.  It therefore gives no contradiction in the strict branch.

---

## 5. What zero entropy predicts, and what it does not

For a fixed finite partition `P` in a zero-entropy invertible system,

```text
H(P | P_(-infinity,0))=0.                               (5.1)
```

Applying this successively to a fixed finite block shows that
`P_[0,N)` is measurable from the complete past.  Applying the same fact
to `T^(-1)` gives complete-future measurability.  Monotone convergence of
conditional entropy then gives, for each fixed `N,epsilon`, some finite
`L=L(N,epsilon)` with the two estimates stated in R-912.

The quantifiers matter:

```text
first N and epsilon, then L, then choose the packet rows late enough.   (5.2)
```

Full separation keeps the six predictor neighborhoods disjoint.  Zero
entropy gives no uniform coding-radius bound relating `L` to a
superlacunary endpoint gap.  Iterating a local predictor across that gap
can require an unbounded number of steps with uncontrolled accumulated
error.  Thus (5.1) explains possible screening but does not transport a
remote secret into one dense interval.

As an external scope check, Saleski's 1977 sequence-entropy theorem does
indeed state the strong sparse-subsequence entropy property used by
R-912 as a warning.  It is not used as a proof of any packet assertion.

---

## 6. The four-cycle firewall loses exactly mixing

Let `R` be rotation of `Z/4Z`, let `S` be a mixing-of-all-orders
zero-entropy automorphism, and put `T=R x S`.  Such a base exists; the
time-one horocycle map is a standard example.  Since `S` is weakly mixing
and `R` is ergodic, `T` is ergodic, and product entropy is zero.

For

```text
f=(+,+,-,-),       g=(+,-,+,-),       h=fg,
phi=f B,           psi=g C,                                    (6.1)
```

where the base signs have nonzero means `p,q` of modulus below one, the
finite-factor averages make both fixed readers centered exactly.  At the
fully separated endpoints

```text
a_j=4*1000^j,       b_j=44*1000^j,                            (6.2)
```

the four-cycle returns exactly and

```text
xi_j=h (U_S^(a_j)B)(U_S^(b_j)C).                         (6.3)
```

All endpoint and within-row differences diverge, and the gaps are
superlacunary.  Threefold mixing in the base gives weak convergence to
`eta=pq h`; fourfold mixing gives the off-diagonal Gram limit

```text
theta=p^2 q^2=||eta||_2^2 in (0,1).                      (6.4)
```

The packets have norm one, zero mean, and the Schur response is
`theta(1-theta)>0`.  The readers are fixed finite centered signs, the
reroots are literal, and the fixed partition still has `o(N)` interval
complexity.

The system nevertheless fails mixing in the most explicit possible way:

```text
U^(4n)f=f.                                               (6.5)
```

Thus the common component is stored in a periodic eigenfactor.  The model
is a valid firewall and not a forbidden mixing example.  It verifies that
mixing is exactly the missing hypothesis among the displayed assumptions;
it does not show that adding mixing is sufficient by a soft argument.

The independent five-row enumeration checks centeredness, the conditional
limit `pq h`, norms, strict Gram, Schur covariance, full separation and the
nondecaying same-reader correlation.  No counterexample is claimed.

---

## 7. Final status

The following R-912 statements survive hostile audit:

```text
both centered reroots weakly null;                         PASS
own-endpoint and fixed-partition blindness;                PASS
one simultaneous four-family Bessel thinning;              PASS
no moving-diagonal trace consequence from Bessel;           PASS
exact conditional conjugacy of the two responses;           PASS
spectral limit equals normalized reader convolution;        PASS
mu_eta <= nu and positive mass-(1-theta) residual;           PASS
two-sided zero-entropy prediction with N-first quantifiers;  PASS
centered literal strict four-cycle firewall;                 PASS
mixing remote-to-local/temporal-redundancy deficit;          OPEN
G_2 remains open;                                            OPEN
triple and universal multiple mixing;                        OPEN
```

The surviving bottleneck is unchanged: exploit global compatibility of
one **mixing** scalar orbit with the same two centered readers at every
superlacunary scale to force a positive-density chronological innovation,
or an equivalent linear moving block-information lower bound.

---

## 8. Reproducibility

Run

```bash
python3 verify_r912_centered_two_reroot_attack.py
sha256sum -c centered_two_reroot_attack_r912.sha256
python3 verify_audit_r912_centered_two_reroot_r917.py
sha256sum -c audit_centered_two_reroot_r917.sha256
```

All commands must pass.  The audit checker is a deterministic consistency
certificate, not a proof of the open remote-to-local gate.
