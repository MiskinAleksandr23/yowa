# R-927: hostile audit of the frozen R-924 all-arity sign-cycle attack

## 0. Verdict

**PASS AFTER PRE-FREEZE REPAIR / FAIR CENTERED SIGNS LEGALLY RE-EXPOSE
THE NONZERO TOP CHANNEL AT EVERY FIXED FINITE ARITY / THE LAURENT-KERNEL
CLASSIFICATION IS EXACT / THE COFACTOR CONSTRUCTION ALWAYS GIVES A
ROOT-FREE CYCLE ON AT MOST `s+1` ROWS AND AT MOST `(s+1)s!` SHIFTED
PACKET FACTORS / ARBITRARILY WELL-SEPARATED FULL-RANK ARRAYS SHOW THAT
THE WORST-CASE ROW COUNT IS SHARP / THE SIGNED FAN, RECTANGLE, AND HYBRID
CUBE INDICES ARE CORRECT / THE REPAIRED CONDITIONAL-IID THEOREMS ARE
WELL TYPED: A ROOT-MEASURABLE MOVING FAN DEFECT COLLAPSES TWO NEW
REPLICAS, WHILE A ROOT-FREE CYCLE ON ONE ORIGINAL WEAKLY MIXING SYSTEM
MAKES A REPLICA RATIO FINITE-PERIODIC AND THEN CONSTANT / NEITHER
HYPOTHESIS FOLLOWS FROM R-883 / THE MOVING-COORDINATE, ORIGINAL-SYSTEM
REPLICA CLOSURE, EVERY `G_s`, AND UNIVERSAL MULTIPLE MIXING REMAIN OPEN.**

The frozen primary is sound.  Three issues found during the hostile audit
were repaired before its manifest was created:

1. The first sharpness example had a degenerate row and did not itself
   witness the claim inside arbitrarily separated finite arrays.  It was
   replaced by the powers-of-two construction (3.4).
2. The first version of Theorem 5.1 put every complete colored reader in
   the conditioning root while simultaneously defining each literal row
   from those readers.  That made every row root-measurable before the fan
   was used.  The frozen theorem instead uses genuinely new replica rows
   and assumes only that the moving fan defect is root-measurable; it also
   explicitly records why the old typing was tautological.
3. Theorem 5.2 was rewritten entirely on one original weakly mixing
   system and now states the final off-diagonal Gram conclusion.  Thus its
   ratio is unambiguously an original-system reader, not a reader on an
   abstract relative-product extension.

Two mechanical checker-pin defects found in the working draft were also
fixed before freezing.  No frozen primary byte was edited by R-927.

---

## 1. Frozen provenance and independent checks

The authoritative primary manifest
`all_arity_sign_cycle_attack_r924.sha256` has SHA-256

```text
ae98a2799c54121eb9502bd2ff6f0f31d4ebba17d8df0d2bef034d7c37885a2a.
```

It freezes

```text
92db705d5c2f3028d44def20bac1027c19e056ba1fba4bb8cad715a6310c64ad
    r924_all_arity_sign_cycle_attack.md
7f55ff33580d733d19bca2e8e374abaefad8117ea6ca1af20d2d53933deef3b6
    verify_r924_all_arity_sign_cycle_attack.py
```

and pins the audited R-916 and R-922 inputs.  Every primary-manifest entry
and the primary checker pass.

The independent R-927 checker freezes the primary-manifest digest and uses
different catalogues.  It checks Laurent syndromes and cofactor relations,
arbitrarily separated powers-of-two minors, signed fan/rectangle/cube
indices, every endpoint-nonzero binary recurrence through degree seven,
balanced-sign tensor ranks, and conditional-iid endpoint laws.  It prints

```text
R-927 hostile audit of R-924: PASS
All-s sign exposure and exact colored-cycle algebra: PROVED
Moving-coordinate/original-system replica closure and every G_s: OPEN
```

These are finite algebraic shadows.  The functional-analytic and ergodic
steps are audited below.

---

## 2. Fair signs expose every fixed top channel

Let `H=L2_0(mu)`.  The weakly mixing base is nonatomic unless it is the
one-point system: an atom in an ergodic system has a finite equal-mass
orbit of full measure, and a nontrivial finite cycle is not weakly mixing.
The one-point case has `H=0` and cannot carry the nonzero top channel.

On a nonatomic probability space, the complex linear span of

```text
2 1_A-1,                    mu(A)=1/2                  (2.1)
```

is dense in `H`.  The orthogonal-complement argument audited in R-922 is
valid for complex `L2`: orthogonality makes every half-set integral zero;
comparing half-sets made from equal-measure pieces shows that all
equal-measure set integrals agree; separated level sets then force the
orthogonal function to be constant, and centering makes it zero.

The algebraic tensor product of `s` dense spans is dense in the completed
Hilbert tensor power.  Therefore a nonzero bounded linear map

```text
K_top:H^(tensor s) -> H                                  (2.2)
```

cannot kill every pure tensor of `s` fair signs.  This selection occurs
after `K_top` exists and before graph rows are selected.  R-924 therefore
does not approximate or replace an already selected witness.

For the exposed signs, every literal packet has norm exactly one.  The
audited R-914/R-916 selector and norm-one exclusion may be rerun on this
fixed tensor, yielding separately for every fixed `s`

```text
0<theta<1.                                               (2.3)
```

Mixing through order `s` is used only to make the mean of the product of
the `s` centered readers vanish.  No uniformity in `s` and no unproved
`2s`-fold mixing are introduced.

---

## 3. Laurent classification, existence, and the sharp factor bound

Represent a finite set of shifts of row `j` by
`A_j in Lambda=F_2[z,z^(-1)]`.  In a product of shifted packet rows, the
parity of the colored site `F_a(u+k)` is exactly

```text
[z^k] sum_j z^(n_(a,j)) A_j(z).                         (3.1)
```

Thus `MA=0` is sufficient for cancellation.  It is also necessary as a
formal identity: if one parity in (3.1) is odd, assign `-1` to just that
formal colored site and `+1` to every other site.  This proves that
`ker_Lambda M` is precisely the module of universal finite product cycles.
Actual readers can have extra accidental relations, which the primary
correctly keeps outside this classification.

For an `s x (s+1)` monomial matrix, rank over `F_2(z)` is some `r<=s`.
Choose an invertible `r x r` minor and one further column.  The maximal
cofactors of the resulting `r x (r+1)` matrix give a nonzero kernel vector.
The relation vanishes on a basis of the row space and hence on every row.
Each cofactor has at most `r!` determinant monomials, so the complete cycle
uses at most

```text
(r+1)r! <=(s+1)s!                                      (3.2)
```

shifted packet factors.  Cancellation of coincident exponent sums can
only reduce this count.  In characteristic two the alternating cofactor
signs disappear, exactly as stated.

The repaired sharpness example is genuinely separated.  In the leading
`m x m` minor of

```text
n_(a,j)=L 2^((a-1)m+j-1)-C,             m<=s,           (3.3)
```

each determinant permutation selects a different binary subset, so all
`m!` exponent sums are distinct.  Its determinant is nonzero and the
columns have rank `m`.  All `sm` physical centres are distinct and their
minimum pairwise distance tends to infinity with `L`.  Hence the lack of
a cycle on `m<=s` rows is not caused by endpoint collisions.

This is the correct scope of sharpness: it rules out a universal formal
root-free diagram using fewer than `s+1` rows.  It does not assert that
every actual selected graph tail has full column rank.  If an actual tail
has rank `r<s`, Theorem 3.1 itself supplies the shorter `r+1`-row cycle.

---

## 4. Fan, rectangle, and hybrid-cube indices

Aligning role `alpha` of rows `i,j` at

```text
x=n_(alpha,i)+u,
v=u+n_(alpha,i)-n_(alpha,j)                             (4.1)
```

makes the two `F_alpha(x)` factors cancel.  Every remaining role `a`
occurs exactly at

```text
x+d_(a,i)^alpha,             x+d_(a,j)^alpha,           (4.2)
```

which proves the signed fan identity.  No positivity or order of centres
is used.

For a second role `beta`, putting

```text
p=d_(beta,i)^alpha,            q=d_(beta,j)^alpha       (4.3)
```

in the four factors at times `u,u+q,v,v+p` leaves
`J_(alpha,beta)(x+p)J_(alpha,beta)(x+q)`.  Every other color has precisely
the four sites listed in R-924 (4.5).  The independent symbolic parity
checker confirms these indices for both positive and negative centres.
For `s=2` the extra-color product is empty; for `s>2` it is a real defect
and cannot be discarded.

The Boolean-cube identity is also correct under its explicit hybrid-row
premise: for each color and bit the same site occurs `2^(s-1)` times.
Since `s>=2`, that multiplicity is even.  R-924 correctly does not infer
the hybrid catalogue from an arbitrary graph tail.

---

## 5. The repaired conditional collapses

### 5.1 Defect-measurable fan

Theorem 5.1 now has distinct types.  The variables `Btilde_j` are new
complete replica processes, conditionally iid over `R`; they are not
simultaneously declared to be the original literal functions of colored
readers in `R`.  Its actual extra hypothesis is

```text
Btilde_i(u) Btilde_j(v)=D_(i,j,u),       D_(i,j,u) in R. (5.1)
```

The two signs are functions of different complete rows and hence are
conditionally independent.  Since their product is an `R`-measurable
sign,

```text
1=|E[Btilde_i(u)|R]| |E[Btilde_j(v)|R]|.                (5.2)
```

Both moduli are one.  Equality of complete-row conditional kernels
transfers the point-mass coordinate law to every replica, and a countable
intersection over `u in Z` makes the full kernel Dirac.  Multiplication by
the common root sign gives conditional off-diagonal Gram one.

The frozen primary explicitly notes the otherwise fatal typing issue: if
`R` contained every complete `F_a` process and the rows were still defined
literally from those processes, the rows would already be `R`-measurable.
The repaired theorem is non-tautological, but its moving defect-measurability
hypothesis is not supplied by R-883.

### 5.2 Root-free determinant on one original system

In Theorem 5.2 all `B_j` are stationary readers on one original weakly
mixing system.  The exact cycle, after removing the common root process
`S`, has the form

```text
product_j Q_(A_j)(B_j;u)=D_u(S).                        (5.3)
```

Conditional independence gives a product of absolute conditional means
equal to one, so every nonzero pattern `Q_(A_j)` has a point-mass
conditional law.  Identical complete-row kernels transfer one such fixed
pattern to two rows `q,r`.  Their ratio

```text
R_t=B_q(t)B_r(t)                                        (5.4)
```

obeys the binary recurrence encoded by the nonzero Laurent polynomial
`A_j` at every translate.

After shifting its support, the polynomial has nonzero coefficients at
degrees `0` and `L`.  The last coefficient determines the next bit and the
constant coefficient determines the previous bit.  The companion map is
therefore a permutation of at most `2^L` states.  Every bi-infinite
solution is periodic.  Equivalently, `z` is a unit in the finite quotient
`F_2[z]/(A_j)`, so `A_j` divides `1+z^P` for some `P`.  The case `L=0`
already gives `R_t=1`.

Crucially, `R_t=R_0 o T^t` on the original system.  Periodicity makes
`R_0` invariant under `T^P`; weak mixing makes every nonzero power
ergodic, so `R_0=c` is a deterministic sign.  Two conditionally iid signs
cannot be opposite almost surely, ruling out `c=-1`.  If `c=1`, their
conditional disagreement probability `2p(1-p)` is zero, hence `p` is
zero or one.  Repeating over the countable coordinates makes the complete
kernel Dirac and gives the explicitly stated conditional Gram one.

This step would be invalid for a ratio living only on the abstract
relative-product extension: that extension need not be weakly mixing and
may carry a random periodic phase.  The repaired theorem makes no such
inference.

---

## 6. Exact remaining scope

The all-arity sign algebra is complete, but the graph-origin closure is
not.  At a finite literal stage the identities are exact and the rows are
functions of one original point; after an R-883 relative-product limit the
rows are conditionally iid only on a catalogue fixed before row selection.
The cycle-completing coordinates contain row-dependent differences and
sums of centres.  They move after the catalogue is frozen and deliberately
create endpoint collisions.  Existing fixed-window convergence therefore
does not retain them.

There are two precise sufficient targets:

1. retain the aligned two-row fan on new conditional replicas with its
   moving defect measurable in their common root; or
2. retain an `s+1`-row root-free Laurent cycle while realizing a replica
   ratio on the original totally ergodic system.

Either target would close the fixed strict sign gate.  Neither is proved.
The second target genuinely has `s`-dependent finite diagrams in the
worst case, so the `s=2` hexagon alone would address only the triple gate.
R-924 consequently proves no `G_s`, induction step, universal
multiple-mixing theorem, or same-system mixing counterexample.

