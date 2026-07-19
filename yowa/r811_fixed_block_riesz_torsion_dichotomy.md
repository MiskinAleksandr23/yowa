# R-811: fixed-block complement Riesz means have only rational point obstructions before the physical diagonal

## 0. Verdict

There is a useful positive spectral reduction for the complement-block
packet of R-804.  Let `q>=2`, let `C` be a fixed finite subset of the
nonzero integers, choose any sequence `c_i in C`, and put

```text
g_i=c_i q^i,
p_m(z)=product_(i<m)(1+z^(g_i))/2.                 (0.1)
```

If `|p_m(z)|` does not tend to zero, then `z` is a root of unity.  Hence,
for every unitary `R`,

```text
p_m(R)xi ->0                                      (0.2)
```

whenever the spectral measure of `xi` has no atoms at roots of unity.
The conclusion is deterministic and holds for every coefficient sequence
from the same finite set; no adaptive spectral choice is needed.

For consecutive ternary complement blocks of one fixed length `L`,

```text
q=3^L,
g_i=3^(iL)c_i,
c_i in C_L={sum_(r<L) epsilon_r 3^r:epsilon_r in {-1,1}}. (0.3)
```

Newest-digit domination gives `0 notin C_L`, so (0.1)--(0.2) apply.
Thus the cube-root stress in R-804 is not merely one example: before the
physical diagonal, the entire possible nondecaying spectral support of a
fixed-block complement Riesz mean is contained in the countable rational
pure-point sector.

This does **not** close the packet bridge or the multiple-mixing theorem.
R-810's exact comparison shows that the current physical barycenter is not
the pre-diagonal tensor Riesz mean and is not dominated by the R-799/R-801
crossed variance.  Multiplication on the physical diagonal is unbounded in
Hilbert tensor norm, and a same-source-fiber covariance remains even when
the crossed tensor is zero.  Therefore (0.2) can be passed to the needed
current energy only after a separately licensed physical-reader bound or
an exact same-row graph release.  Moreover actual graph origin must exclude
the rational full-top sector; proper-face productness alone does not do so.

The gain is an exact narrowing: for fixed-length complement blocks there
is no additional continuous scalar Riesz obstruction **before** the
physical diagonal.  The live conjunction is now rational-secret exclusion
plus physical diagonal/same-fiber release, together with the centered
cofinal fusion of R-803.

---

## 1. Scalar finite-state lemma

Write the circle additively as `R/Z`; let `z=exp(2 pi i theta)` and

```text
x_i=q^i theta mod 1.                               (1.1)
```

### Lemma 1.1 (finite-coefficient expanding-orbit dichotomy)

Let `q>=2`, let `C` be a finite subset of `Z\{0}`, and let
`c_i in C` be arbitrary.  If

```text
product_(i<m)|(1+exp(2 pi i c_i q^i theta))/2|     (1.2)
```

has a nonzero limit as `m->infinity`, then `theta` is rational.

#### Proof

All factors in (1.2) lie in `[0,1]`.  A positive infinite product forces
the individual factors to tend to one.  Since

```text
|(1+exp(2 pi i t))/2|=|cos(pi t)|,                 (1.3)
```

we get

```text
dist(c_i x_i,Z)->0.                                (1.4)
```

Define the finite rational set

```text
D=union_(c in C){k/|c| mod 1:0<=k<|c|}.           (1.5)
```

For every `i`, choose `y_i in D` with `c_i y_i=0 mod 1` and with
`dist(x_i,y_i)->0`, which is possible by (1.4).  Because
`x_(i+1)=q x_i mod 1`,

```text
dist(q y_i,y_(i+1))
 <=q dist(y_i,x_i)+dist(x_(i+1),y_(i+1))->0.       (1.6)
```

Both entries in (1.6) belong to the fixed finite set `qD union D`.
Distinct points of that set have a positive minimum separation.  Hence,
for every sufficiently large `i`,

```text
y_(i+1)=q y_i mod 1.                               (1.7)
```

Choose signed representatives `e_i=x_i-y_i` tending to zero.  Once they
are smaller than `1/(3q)`, equations (1.1) and (1.7) have no modular wrap,
and therefore

```text
e_(i+1)=q e_i.                                     (1.8)
```

If one sufficiently late `e_i` were nonzero, (1.8) would make its absolute
value grow geometrically while all later errors remain arbitrarily small.
Thus `e_i=0` eventually.  We have `q^i theta=y_i in D` for some `i`, so
`theta` is rational. `QED`

The proof does not require positive `c_i`, a constant coefficient, or a
periodic coefficient sequence.  Finiteness and exclusion of zero are the
only coefficient hypotheses.  If zero were allowed infinitely often, the
corresponding factors would be identically one and the conclusion would
be false.

### Corollary 1.2 (pointwise support)

For (0.1),

```text
p_m(z)->0 for every z which is not a root of unity. (1.9)
```

Indeed the moduli form a decreasing sequence.  If their limit were
positive, Lemma 1.1 would make the argument of `z` rational.  If the modulus
tends to zero, the complex product itself tends to zero.

The statement deliberately does not say that every root of unity survives.
Some rational points are killed by a finite factor.  It says that all
possible surviving points lie in the rational pure-point set.

---

## 2. Unitary consequence

Let `R` be a unitary on a Hilbert space and let `mu_xi` be the spectral
measure of `xi`.  Functional calculus gives

```text
||p_m(R)xi||^2=int_T |p_m(z)|^2 dmu_xi(z).         (2.1)
```

If `mu_xi` has no atoms at roots of unity, Corollary 1.2 holds
`mu_xi`-almost everywhere.  Since `|p_m|<=1`, dominated convergence in
(2.1) proves (0.2).

Equivalently, let

```text
K_rat=closed span{ker(R-zI):z is a root of unity}. (2.2)
```

Then every fixed finite-coefficient sequence satisfies

```text
p_m(R)xi->0 for xi perpendicular to K_rat.         (2.3)
```

This is stronger than merely excluding invariant vectors: every finite
cyclic eigenmode has to be removed.  It is weaker than a uniform estimate
over moving vectors.  The dominated-convergence threshold may depend on
the fixed spectral measure `mu_xi`; (2.3) supplies no common rate over a
late graph-row family.

There is also a law version useful for R-804.  If the coefficients are
random with values in `C`, then for every realization (1.9) holds.  Fubini
and dominated convergence give

```text
E_c ||p_m(R)xi||^2 ->0                             (2.4)
```

on `K_rat^perp`, without independence or identical distribution of the
coefficients.  Again, (2.4) concerns the pre-diagonal tensor vector.

---

## 3. Application to fixed ternary complement blocks

Take the literal ternary coordinates `s_j=3^j` and partition them into
consecutive blocks of a fixed length `L>=1`:

```text
B_i={iL,...,iL+L-1}.                               (3.1)
```

For a complement pair `b_i=1-a_i`, its oriented or unoriented difference
is

```text
g_i=sum_(j in B_i)(b_(i,j)-a_(i,j))3^j
   =3^(iL) sum_(r<L) epsilon_(i,r)3^r
   =q^i c_i,                 q=3^L.                (3.2)
```

Here each `epsilon_(i,r)` is `-1` or `1`.  The highest ternary digit has
absolute value `3^(L-1)`, while all earlier digits sum to
`(3^(L-1)-1)/2`; hence `c_i` can never vanish.  Thus the coefficient set
`C_L` in (0.3) is finite and avoids zero.

The affine endpoint tensor average has, up to unitary base and terminal
translations, the factor

```text
product_(i<m)(I+R^(g_i))/2.                        (3.3)
```

Changing the orientation of a block replaces `g_i` by `-g_i`; this only
multiplies that factor by a unitary power and leaves its norm unchanged.
Sections 1--2 therefore show that every fixed-block realization contracts
the component orthogonal to `K_rat` before the physical diagonal.

For `L=2`, one may orient the top digit positively and obtain the especially
small catalogue

```text
q=9,                       c_i in {2,4}.           (3.4)
```

R-804 already proves that these length-two blocks satisfy the required
strong separation

```text
g_i>4 sum_(h<i)g_h.                                (3.5)
```

Thus length two simultaneously gives the legal complement chronology and
the finite-state spectral dichotomy.  At a primitive cube root every
`g_i` with `i>=1` is divisible by three, so a rational mode can indeed
survive.  This verifies sharpness of the rational-sector qualification.

---

## 4. Why this still stops before the theorem

For one endpoint tensor input `Xi`, R-790 has the pre-diagonal expression

```text
(I tensor W^(C_m)) p_m(W tensor W^(-1))Xi.         (4.1)
```

Section 2 controls (4.1) in Hilbert tensor norm off `K_rat`; the terminal
unitary does not change that norm.  The physical barycenter instead applies

```text
P_0 J Delta^*,                                    (4.2)
```

where `Delta^*(F tensor G)=FG`.  On a nonatomic endpoint space this map is
unbounded from the Hilbert tensor product to `L2`.  Therefore convergence
in (4.1) cannot be passed through (4.2).

R-810 gives the same obstruction directly at finite packet level.  With
the common normalization, the current physical barycenter decomposes as

```text
B_X=P_0[Diag(S_X-E S_X)+c_X],                      (4.3)
```

whereas the controlled crossed residual is only

```text
R_X^fac=||S_X-E S_X||_2^2.                         (4.4)
```

The difference contains an indefinite diagonal norm defect, the cross term
with `c_X`, and the nonnegative same-fiber covariance norm.  Neither is
bounded by (4.4) under the frozen hypotheses.  Hence the rational reduction
does not prove a block-law current-energy release.

It also does not solve the centered cofinal fusion.  R-803 varies literal
same-sequence graph rows after a translation window has been chosen.
Corollary 1.2 concerns one fixed spectral vector and supplies no uniform
modulus over those moving rows.  A graph-origin theorem must still exclude
a rational or approximate-rational complete top while keeping frozen colors
and one cofinal literal row sequence.

The exact remaining implications are therefore

```text
fixed-length complement arithmetic
 -> only root-of-unity obstruction pre-diagonal;             PROVED

literal graph origin + all proper faces product
 -> no rational complete-top mode;                           OPEN

pre-diagonal contraction
 -> current physical barycenter contraction;                 FALSE in general

physical-reader/same-fiber graph release
 + rational-secret exclusion
 + centered cofinal fusion
 -> phase-good and energy-good subcube intersection.         CONDITIONAL
```

No universal multiple-mixing theorem and no graph-origin counterexample is
claimed.

---

## 5. Final ledger

```text
positive scalar Riesz limit
 -> dist(c_i q^i theta,Z)->0;                         PROVED

finite coefficient set + expanding orbit
 -> eventual exact finite-state orbit;               PROVED

eventual exact orbit
 -> theta rational;                                  PROVED

no root-of-unity atoms in one fixed spectral measure
 -> strong fixed-block Riesz decay;                   PROVED

consecutive fixed-length ternary complement blocks
 -> finite nonzero coefficient catalogue;             PROVED

length-two ternary blocks
 -> q=9, c_i in {2,4}, and strong separation;         PROVED

proper-face productness alone
 -> absence of rational full-top eigenmodes;           FALSE/NO ARROW

pre-diagonal tensor decay
 -> decay after physical multiplication;              FALSE in general

fixed-vector dominated convergence
 -> uniform late-row Fejer modulus;                    FALSE/NO ARROW

R-811 alone
 -> current-energy release or multiple mixing;         NOT PROVED.
```

## Frozen inputs

```text
r790_adaptive_superincreasing_riesz_diagonal_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
r804_positive_block_subcube_packet_bridge_attack.md
r806_fixed_complexity_near_invariant_descent_attack.md
r810_current_energy_crossed_variance_attack.md (active handoff)
```
