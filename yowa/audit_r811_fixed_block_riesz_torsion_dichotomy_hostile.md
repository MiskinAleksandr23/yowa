# Hostile audit of R-811: fixed-block Riesz torsion dichotomy

## 0. Verdict

**PASS, with the stated pre-diagonal scope.**  The frozen R-811 report,
checker, and manifest reproduce their advertised hashes.  No repair to the
primary bundle is required.

The scalar theorem is valid for every fixed infinite coefficient sequence
`c_i` in one finite set `C subset Z\{0}`.  Negative coefficients cause no
problem.  Its unitary and fixed-random-law consequences follow by spectral
calculus and dominated convergence.  The length-two ternary catalogue and
the factor-`4` chronology are exact.

Most importantly, R-811 does not pass its Hilbert tensor decay through the
physical diagonal.  It explicitly leaves both rational-secret exclusion
and the physical-reader/same-fiber release open.  Thus it narrows the
pre-diagonal scalar obstruction without claiming the R-803 or current-energy
gate.

---

## 1. Expanding-orbit proof

Let

```text
a_i=|(1+exp(2 pi i c_i q^i theta))/2| in [0,1].
```

Since the partial products are decreasing, failure to tend to zero means
that their limit is positive.  Hence `a_i->1`, and the cosine identity gives

```text
dist(c_i q^i theta,Z)->0.                          (1.1)
```

For a nonzero integer `c`, the kernel of multiplication by `c` on `R/Z` is

```text
D_c={k/|c|:0<=k<|c|},
dist(x,D_c)=dist(cx,Z)/|c|.                        (1.2)
```

The absolute value in (1.2) verifies the negative-`c` case as well.  Since
`C` is finite, (1.1) produces `y_i in D=union_c D_c` with
`dist(x_i,y_i)->0`, where `x_i=q^i theta`.

The finite sets `qD` and `D` have a positive minimum distance between every
unequal pair.  But

```text
dist(qy_i,y_(i+1))
 <=q dist(y_i,x_i)+dist(x_(i+1),y_(i+1))->0.
```

Therefore `y_(i+1)=q y_i` on the circle eventually.  For sufficiently
small signed errors, the congruence

```text
e_(i+1)=q e_i mod Z
```

has both sides in an interval of length less than one, so it is the literal
real equality `e_(i+1)=q e_i`.  A nonzero late error would grow by `q` at
every later step, contradicting `e_i->0`; hence the error is eventually
zero.  An iterate `q^i theta` is then in the finite rational set `D`, so
`theta` is rational.  Every step of the finite-state argument is reversible
at the point at which R-811 uses it.

Zero really must be excluded: an eventually zero coefficient sequence
would leave arbitrary `theta` unconstrained.  No positivity, periodicity,
or independence hypothesis on the nonzero coefficients is used.

---

## 2. Spectral and random-law consequences

For a unitary `R`, the atom of the spectral measure of `xi` at `z` has mass

```text
mu_xi({z})=||E_R({z})xi||^2,
range E_R({z})=ker(R-zI).                           (2.1)
```

Roots of unity form a countable set and distinct eigenspaces of a unitary
are orthogonal.  Consequently

```text
xi perpendicular K_rat
 <=> mu_xi has no atoms at roots of unity.          (2.2)
```

This verifies the equivalence used between (2.2) and (2.3) of R-811.  The
pointwise scalar limit is zero away from roots of unity and the multipliers
are bounded by one, so dominated convergence proves strong convergence for
each fixed `xi perpendicular K_rat`.

For the law version, the correct quantifier is a fixed probability law on
infinite sequences `c=(c_0,c_1,...) in C^N`; no independence or identical
distribution is needed.  On the product of coefficient space and spectral
circle,

```text
|p_m(z,c)|^2<=1,
p_m(z,c)->0 for every c and every nontorsion z.     (2.3)
```

Joint dominated convergence gives the expectation in R-811.  This does not
give a common rate over changing laws, changing spectral vectors, or late
graph rows, and the primary report makes none of those claims.

---

## 3. Ternary block arithmetic

For a block of length `L`, the top digit has size `3^(L-1)` whereas all
earlier digits have total size `(3^(L-1)-1)/2`.  Thus every signed block
coefficient is nonzero.  After orienting the top digit positively at
`L=2`, the catalogue is exactly

```text
c_i=3 plus or minus 1 in {2,4},
g_i=c_i 9^i.                                      (3.1)
```

The worst earlier sum and the smallest current generator satisfy

```text
4 sum_(h<i) 4*9^h
 =2(9^i-1)
 <2*9^i
 <=c_i 9^i.                                      (3.2)
```

This is the advertised strict factor-`4` separation for every length, not
only for the finite depths sampled by the primary checker.  Reversing a
block sends `g` to `-g`, and

```text
(1+z^(-g))/2=z^(-g)(1+z^g)/2,                    (3.3)
```

so it changes the multiplier only by a unitary monomial and preserves its
norm.  Negative block orientations therefore do not alter the conclusion.

The primitive cube-root example is also sharp: for `i>=1`, every `9^i c_i`
is divisible by three, so all late factors equal one; the first factor is
nonzero.  R-811 correctly says that rational points *may* survive, not that
all do.

---

## 4. Scope firewall

The proved implication is

```text
fixed-block scalar/tensor Riesz multiplier
 + one fixed vector off K_rat
 -> pre-diagonal Hilbert norm decay.               (4.1)
```

It is not

```text
pre-diagonal Hilbert norm decay
 -> decay after Delta^*(F tensor G)=FG,             (4.2)
```

because physical multiplication is unbounded from the Hilbert tensor
product to `L2` on a nonatomic space.  Nor does it control the same-fiber
covariance isolated in R-810.  The report explicitly stops at this
boundary and separately lists:

```text
literal graph-origin rational-secret exclusion;    OPEN
physical-reader/same-fiber release;                 OPEN
centered cofinal fusion R-803;                       OPEN.
```

There is therefore no scope jump from the scalar Riesz theorem to a
physical diagonal estimate, graph-origin release, or multiple mixing.

---

## 5. Audit ledger

```text
primary hashes and checker;                         PASS
finite-state expanding-orbit proof;                 PASS
negative coefficients and orientation;              PASS
K_rat / no-root-of-unity-atoms equivalence;          PASS
fixed random-law dominated convergence;              PASS
length-two catalogue and strict separation;          PASS
physical-diagonal and current-energy scope;           PASS

material flaw requiring primary repair;              NONE.
```

## Frozen primary bundle

```text
r811_fixed_block_riesz_torsion_dichotomy.md
verify_r811_fixed_block_riesz_torsion_dichotomy.py
fixed_block_riesz_torsion_dichotomy_r811.sha256
```
