# R-177: uniform random-walk smoothing for fixed observables, and the moving-secret boundary

## 0. Scope

Let `U` be the Koopman operator of a mixing `Z`-automorphism and fix an
integer `r>=2`.  For any `r` distinct integers `p_0,...,p_(r-1)` put

```text
A_p=(1/r)sum_i U^(p_i).
```

The fixed-stage spectral argument in R-139 gives `A_p^d f ->0` for each
fixed row `p` and centered `f`.  The decay is in fact uniform over **all**
rows of distinct integers.  Thus there is no depth/scale interchange
problem for a fixed base observable.  The interchange problem survives
only when the observable itself moves with the bad row, as does the row
secret `H_m=product_i U^(p_i(m))f`.

This note proves that exact distinction.  It does not assert uniformity
for `H_m` and does not close the multiple-mixing problem.

## 1. Uniform smoothing theorem

### Theorem 1.1

If `f in L2(mu)` is centered, then

```text
sup_{p_0,...,p_(r-1) distinct} ||A_p^d f||_2 ->0
                                                    as d->infinity. (1.1)
```

The same statement holds for any Rajchman unitary spectral measure; no
rate of mixing is assumed.

#### Proof

Let `sigma_f` be the spectral measure of `f`, normalized first so that
`||f||_2=1`.  It is Rajchman:

```text
sigmahat_f(n)->0 as |n|->infinity.                    (1.2)
```

Let `P` be uniform on the set `{p_0,...,p_(r-1)}`, let
`S_d=P_1+...+P_d`, and let `S'_d` be an independent copy.  Spectral
calculus gives the exact identity

```text
||A_p^d f||_2^2=E sigmahat_f(S_d-S'_d).               (1.3)
```

For the symmetrized increment `D=P-P'`, every atom has mass at most
`1/r<=1/2`.  Indeed, for a fixed difference `h`, each choice of the first
point determines at most one second point, so at most `r` of the `r^2`
ordered pairs realize `h`.  The Kolmogorov--Rogozin concentration
inequality therefore gives an absolute constant `C` such that, uniformly
over the distinct integer support,

```text
sup_h P(D_1+...+D_d=h)<=C/sqrt(d).                    (1.4)
```

Fix `K`.  It follows that

```text
P(|S_d-S'_d|<=K)<=(2K+1)C/sqrt(d).                   (1.5)
```

Splitting (1.3) at `K` and using `|sigmahat_f|<=1` gives

```text
||A_p^d f||_2^2
 <=(2K+1)C/sqrt(d)+sup_(|n|>K)|sigmahat_f(n)|.        (1.6)
```

The right side is independent of the row.  First choose `K` using
(1.2), then choose `d` using (1.6).  This proves (1.1).  Restoring the
norm of `f` is immediate.  QED.

### Corollary 1.2

If in addition `f in L-infinity` and `q>=2`, then

```text
sup_p ||A_p^d f||_q ->0.                              (1.7)
```

#### Proof

The averages are contractions on `L-infinity`.  Interpolate the uniform
`L2` convergence of Theorem 1.1 with
`||A_p^d f||_infinity<=||f||_infinity`.  QED.

## 2. Why this does not yet smooth the defect

For a homogeneous fair-sign bad row write

```text
H_m=product_i U^(p_i(m))f,       rho_m=int H_m dmu.
```

For each fixed `m`, R-139 applies Theorem 1.1 to the fixed centered vector
`H_m-rho_m` and yields

```text
A_(p(m))^d H_m ->rho_m 1.
```

Theorem 1.1 cannot take a supremum over `m` here: its proof uses the one
fixed spectral measure `sigma_f`, whereas the spectral measures of
`H_m-rho_m` move with `m`.  Explicitly,

```text
||A_(p(m))^d(H_m-rho_m)||_2^2
 =E[<H_m,U^(S'_d-S_d)H_m>-|rho_m|^2],                (2.1)
```

whose integrand is a moving `2r`-point correlation.  Lower-order mixing
does not control it uniformly.  A response state can store precisely the
spectral mass which escapes in this family.

Consequently the following strengthening would close the synchronized
averaging route but is not proved here:

```text
sup_m ||A_(p(m))^d(H_m-rho_m)||_2 ->0.                (2.2)
```

Treating (1.1) as (2.2) would replace a fixed test by a tuple-dependent
one and is invalid.  The useful exact conclusion is narrower: any future
depth/scale argument should localize the obstruction to the moving-secret
spectral family, rather than claiming that even fixed observables have an
uncontrolled smoothing threshold.

## 3. Quantifier audit

1. The supremum in (1.1) includes signed, interlaced, and arbitrarily
   large rows; only distinctness is used.
2. Rajchman decay is invoked after a fixed `K` is chosen.  No quantitative
   mixing rate enters.
3. The concentration estimate is uniform in the diameter and arithmetic
   relations of the row.
4. No assertion is made for a sequence of moving vectors.  In particular,
   the bad products `H_m` are not substituted for the fixed `f` inside
   Theorem 1.1.
