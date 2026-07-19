# R-923: hostile audit of frozen R-921 spectral multiplicity

## 0. Verdict

**PASS WITH ONE SCOPE QUALIFICATION / THE FINITE-WINDOW GLIDING-HUMP
LEMMA, THE HILBERT-ULTRAPOWER MULTIPLICITY CONCLUSION, ORTHOGONALITY TO
THE CONSTANT COPY OF `eta`, THE RAJCHMAN MULTIPLICITY-ONE FIREWALL, THE
REROOT IDENTITIES, AND THE LITERAL COLLISION FORMULA ARE CORRECT / NONE
OF THEM DESCENDS TO AN ORIGINAL-SPACE RANK OR CLOSES `G_2` / IN THE
GENERAL SPLIT THE COMMON AND RESIDUAL CYCLIC SPACES NEED NOT COINCIDE;
THEY COINCIDE WITH ALL OF `L2(nu)` IN THE PROPORTIONAL CASE (AND, MORE
GENERALLY, WHEN BOTH DENSITIES ARE POSITIVE ALMOST EVERYWHERE) / HOST'S
THEOREM AND THE HOROCYCLE SCOPE ARE USED CORRECTLY / NO PROOF OR
COUNTEREXAMPLE TO ROKHLIN'S PROBLEM.**

No mathematical repair to the body of frozen R-921 is needed.  The sole
qualification concerns the broad wording in its opening verdict.  For a
general prescribed split `mu_eta=p nu`, `omega=q nu`, the construction is
indeed multiplicity one, but

```text
cyc(V,sqrt(p))       =L2({p>0},nu),
cyc(V,z^N sqrt(q))   =L2({q>0},nu).                     (0.1)
```

Thus the common and residual cyclic spaces are the same whole space only
when `p,q>0` almost everywhere; the proportional split in R-921 has this
property.  Sections 2 and 5 of R-921 already make the proportional/general
distinction correctly, so this is a scope qualification rather than a
failure of the attack.

## 1. Frozen provenance

The primary manifest `spectral_multiplicity_attack_r921.sha256` has digest

```text
24ada43150e7d3af11fab5ef9edfc2550e77ca0bbdc81b42db4b063d69d36a0b.
```

It freezes

```text
8703ea2165f26019ab06e582b0771e474c0a9d9e1a034d9914282d40b0d130ae
  r921_spectral_multiplicity_attack.md
96f2cc5801022f5dabe3cd883e805a3e2a5f44faf80bd7f23cca64f2f805e768
  verify_r921_spectral_multiplicity_attack.py.
```

The primary checker and manifest pass.  This audit did not modify any
primary artifact.

## 2. Finite-window gliding hump

Let `v_j ->0` weakly and `mu_(v_j) ->rho` weak-star.  Once finitely many
indices `j_1,...,j_(k-1)` have been frozen, weak convergence gives

```text
<V^n v_(j_l),v_j> ->0
        (l<k, |n|<=L).                                  (2.1)
```

There are only finitely many tests in (2.1), so one late `j_k` handles all
of them.  The opposite orientation follows from

```text
<V^n v_j,v_(j_l)>
  =conjugate(<V^(-n)v_(j_l),v_j>).                      (2.2)
```

Weak-star convergence supplies the diagonal coefficients for the same
finite window.  The construction may additionally require every chosen
index to exceed any prescribed threshold.  In the triangular application
one should, and can, impose `j(k,m)>m`; this makes every column genuinely
late.  This harmless convention is implicit in R-921's phrase “late
indices.”

The lemma has exactly finite-window strength.  When a pair is frozen it
has not been controlled at all infinitely many shifts, so diagonalizing
the row choices does not manufacture orthogonal whole cyclic subspaces in
the original Hilbert space.

## 3. Ultrapower multiplicity and `eta` orthogonality

Choose the triangular row with `M=L=m`, error `1/m`, and all indices larger
than `m`.  For fixed `k,l,n`, every sufficiently large row simultaneously
contains both columns, includes the shift `n`, and has error tending to
zero.  Therefore in the Hilbert ultrapower

```text
<(V^U)^n v^(k),v^(l)>=0                  (k!=l),
<(V^U)^n v^(k),v^(k)>=rho_hat(n).        (3.1)
```

The finitely many undefined entries before column `k` can be filled
arbitrarily; a free ultrafilter ignores them.  Since `rho(circle)>0`, each
ultravector is nonzero.  Equation (3.1) implies

```text
< (V^U)^a v^(k),(V^U)^b v^(l)>=0
```

for every `a,b` and `k!=l`.  Hence their bilateral cyclic spaces are
mutually orthogonal, reducing, and each has cyclic spectral measure
`rho`.  This is genuinely countably infinite multiplicity in the
ultrapower.

For the actual residuals, weak nullity and the late-column convention give

```text
lim_(m->U)<U^n eta,r_(j(k,m))>=0                         (3.2)
```

for every fixed `n`.  Thus the constant copy of the whole cyclic space of
`eta` is orthogonal to every residual copy.  The same argument applies
separately to `F_j` or `G_j` with limiting measure `nu`.

Nothing here places `omega` in the spectral measure class of a vector of
the original separable representation.  Weak-star limits do not preserve
absolute continuity with respect to the original maximal type, and an
operator ultrapower can increase multiplicity.  R-921 draws no invalid
descent from (3.1).

## 4. General and proportional Rajchman firewalls

The Rajchman ledger is correct.  Mixing makes the centered reader and
`eta` measures Rajchman; Fourier coefficients of the reader convolution
are products and hence vanish.  Since `omega=nu-mu_eta` is positive, it is
Rajchman as well.  The band fact used in R-921 is valid: if `lambda` is
Rajchman and `h in L1(lambda)`, approximate `h` in `L1(lambda)` by a
trigonometric polynomial.  The polynomial-weighted Fourier coefficients
are finite sums of translates of `lambda_hat`, while the approximation
error is uniform in the Fourier index.

For the general split, write `p=dmu_eta/dnu`, `q=1-p` and use

```text
H=L2(nu),       Vf(z)=z f(z),
eta_0=sqrt(p),  s_j=z^(N_j)sqrt(q),  x_j=eta_0+s_j.      (4.1)
```

The vector measures of `eta_0` and `s_j` are exactly `mu_eta` and
`omega`.  Weak nullity of `s_j` follows because, for every `g in L2(nu)`,
`sqrt(q) conjugate(g)` is in `L1(nu)` and its weighted measure is
Rajchman.  Norm, Gram, and fixed spectral-coefficient cross terms have
density `sqrt(pq)` or `q`; superlacunarity makes `N_i`, `N_j`, and
`N_i-N_j` escape uniformly in the late off-diagonal tail.  Consequently
all limits in R-921 (2.5) are correct.

Multiplication by `z` on `L2(nu)` has multiplicity one because
trigonometric polynomials are dense.  Formula (0.1) gives the precise
cyclic support.  Thus:

```text
arbitrary prescribed split: one ambient multiplicity-one model; PASS
all residuals have the same cyclic space:                    PASS
common and residual spaces always coincide:                  FALSE
proportional split, 0<theta<1: both spaces equal H;           PASS
```

The proportional Haar instance checked by R-921 is therefore a valid
maximal firewall: pointwise decay against every fixed orbit vector does
not imply decay of the projection onto its cyclic space.

## 5. Reroot identities and the literal collision

With `a_j=M_j`, `b_j=3M_j`, `N_j=5M_j`, the two model reroots have
exponents

```text
F_j^0: -M_j and 4M_j,
G_j^0: -3M_j and 2M_j.                                  (5.1)
```

All escape, so the Rajchman band property makes both vectors weakly null.
Direct exponent arithmetic gives exactly

```text
F_j^0=V^(b_j-a_j)G_j^0,
x_j=V^(a_j)F_j^0=V^(b_j)G_j^0.                          (5.2)
```

For actual rows, translating one vector never creates another cyclic
channel, so the two endpoint reroots cannot be counted twice.

For `F_i=D^(-1) phi U^(d_i)psi`, direct expansion with the stated inner
product convention gives

```text
<U^n F_i,F_j>
 =D^(-2) int (U^n phi) conjugate(phi)
              (U^(n+d_i)psi)(U^(d_j)conjugate(psi)) dmu. (5.3)
```

At fixed `n`, superlacunary `i<j` leaves three separated blocks: the
bounded root block `(U^n phi) conjugate(phi)` and two centered remote
`psi` blocks.  Threefold mixing would release them and give zero.
Twofold mixing cannot treat the product of the two moving remote blocks
as one fixed test.  Hence R-921 correctly identifies (5.3) as a special
case of the missing triple-mixing release, not as a proved estimate.

## 6. Host and horocycle scope

Host's theorem is used only through the valid implication

```text
mixing + singular centered maximal spectral type
    => mixing of all orders.                             (6.1)
```

Thus failure at `G_2` forces the *ambient* maximal type not to be purely
singular, equivalently to have a nonzero absolutely continuous part.  It
does not locate that part in `mu_eta`, `nu`, or `omega`.  In particular,
weak-star limits of moving vector measures can leave the original
absolute-continuity class.

The historical source is B. Host, *Mixing of all orders and pairwise
independent joinings of systems with singular spectrum*, Israel J. Math.
76 (1991), 289--298, DOI `10.1007/BF02773866`.  The classical horocycle
flow is a valid endpoint firewall: it has zero entropy and Lebesgue
spectrum, and B. Marcus proved mixing of all degrees in Invent. Math. 46
(1978), 201--210.  Restricting a Lebesgue-spectrum flow representation to
time one folds the real spectral parameter modulo `2 pi`, producing
countably infinite circle multiplicity.  Hence countably infinite
Lebesgue multiplicity does not imply positive Kolmogorov--Sinai entropy.

Neither external theorem spatializes the R-921 ultrapower channels, and
R-921 claims no such implication.

## 7. Final ledger

```text
finite-window approximate channels;                         PASS
countable exact copies in the Hilbert ultrapower;            PASS
constant eta cyclic space orthogonal to residual copies;     PASS
original-space multiplicity descent;                         NOT OBTAINED
general prescribed split in multiplicity one;                PASS
common/residual cyclic equality for arbitrary split;         FALSE
common/residual cyclic equality for proportional split;      PASS
exact reroot identities and no endpoint rank doubling;       PASS
literal aligned coefficient (5.3);                           PASS
release of (5.3) from twofold mixing;                         OPEN / CIRCULAR
Host forces an unlocalized ambient AC component on failure;  PASS
countable Lebesgue multiplicity contradicts zero entropy;    FALSE
G_2, triple mixing, universal multiple mixing;               OPEN
counterexample;                                               NOT CLAIMED
```

## 8. Reproducibility

Run

```bash
python3 verify_r921_spectral_multiplicity_attack.py
sha256sum -c spectral_multiplicity_attack_r921.sha256
python3 verify_audit_r921_spectral_multiplicity_r923.py
sha256sum -c audit_r921_spectral_multiplicity_r923.sha256
```

The audit checker verifies frozen provenance, independent finite-window
and triangular-channel shadows, the proportional common-cyclic-space
firewall, the general cyclic-support qualification, signed reroot
arithmetic, and the literal collision identity.  It does not prove
Host's theorem, a spectral spatialization theorem, `G_2`, or multiple
mixing.
