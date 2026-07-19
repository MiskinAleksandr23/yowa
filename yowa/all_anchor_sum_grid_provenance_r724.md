# R-724: all-anchor sum-grid Gram provenance

## 0. Verdict

Let `lambda` be a three-fold proper-product off-diagonal cluster of one
invertible transformation, witnessed by a separated signed row

```text
p(m)=(p_0(m),p_1(m),p_2(m)).                         (0.1)
```

Let `g` be a centered real sign, `g^2=1`, and put

```text
rho=int product_(i=0)^2 g(x_i) d lambda.             (0.2)
```

The number `rho` is allowed to have either sign.  For every anchor role
`i`, define the full-state conditional response

```text
h_i(x)=E_lambda[product_(k!=i)g(x_k) | x_i=x].       (0.3)
```

Form the licensed ordered R-099 square

```text
Z_(ab)^(m,n)=g(T^(p_a(m)+p_b(n))x),                  (0.4)
```

take `n` to infinity with `m` fixed, and only then take `m` to infinity.
Write

```text
r_a=product_b Z_(ab),       c_b=product_a Z_(ab)     (0.5)
```

in the limiting square.  Then all nine crossing moments are supplied
simultaneously by that one ordered law, but their licensed values are

```text
M_(ab):=E(r_a c_b)=int h_a h_b dmu.                  (0.6)
```

Thus only the three diagonal intersections are literal same-anchor R-510
deleted squares.  The other six are mixed-anchor Gram coefficients.

Since

```text
int g h_i dmu=rho,                                   (0.7)
```

write

```text
h_i=rho g+v_i,             v_i perpendicular g.     (0.8)
```

The exact matrix constraint is

```text
M=rho^2 J+Gram(v_0,v_1,v_2),                         (0.9)
M-rho^2 J>=0.                                        (0.10)
```

In particular, `M` is symmetric,

```text
M_(ii)>=rho^2,                                       (0.11)
```

and

```text
M_(ab)=rho^2  iff  <v_a,v_b>=0.                      (0.12)
```

For `a=b`, equality means `v_a=0`.  Hence one diagonal equality forces
the whole row and column through that index to equal `rho^2`, and

```text
all nine M_(ab)=rho^2
 iff M_(00)=M_(11)=M_(22)=rho^2
 iff h_i=rho g for i=0,1,2.                         (0.13)
```

The R-099 chronology therefore licenses all nine **Gram forms** at once.
It does not license the numerical specialization `M=rho^2 J` without the
additional response-purity statement in (0.13).  Conditional independence
of the two arms over the full cell state does not survive an arbitrary
coarsening of that state to the one sign `g`.

This is a provenance theorem and firewall, not a proof of response purity,
not a construction or exclusion of a bad off-diagonal row, and not a proof
of the full Rokhlin/B0 multiple-mixing problem.

---

## 1. Rerooted responses and the role convention

Reroot the finite row at role `i` by putting

```text
q_k^[i](m)=p_k(m)-p_i(m),
F_i^[m](x)=product_(k!=i) g(T^(q_k^[i](m))x).         (1.1)
```

If

```text
lambda^[i](dx,dy)=mu(dx) kappa_x^[i](dy)             (1.2)
```

is the limiting joining rerooted at role `i`, then

```text
h_i(x)=int product_(k!=i)g(y_k) dkappa_x^[i](y).     (1.3)
```

Joining convergence tested against an arbitrary fixed bounded function of
the anchor gives

```text
F_i^[m] -> h_i weakly in L2(mu).                     (1.4)
```

The role indexing in (0.4) is the following.

* `a` is the outer, `m`-scale row label.
* `b` is the inner, `n`-scale column label.
* At the cell `(a,b)`, the column arm is rooted at role `a` and has kernel
  `kappa^[a]`.
* At the same cell, the row arm is rooted at role `b` and has kernel
  `kappa^[b]`.

After translating the whole star by
`-p_a(m)-p_b(n)`, its full-state limiting law is exactly

```text
mu(dx) kappa_x^[a](dy_column) kappa_x^[b](dy_row).   (1.5)
```

This is the mixed-anchor version of the R-235/R-510 repeated-graph law.
The two arms are conditionally independent given the full state `x`; they
need not have the same rerooted kernel when `a!=b`.

For the sign projection, the conditional means of the two complete line
parities in (1.5) are

```text
E(c_b|x)=g(x)h_a(x),
E(r_a|x)=g(x)h_b(x).                                 (1.6)
```

Their conditional product is `h_a(x)h_b(x)`, which already gives (0.6).
Conditioning only on `g(x)` can mix different values of the full-state
responses and need not retain the product structure in (1.5).

---

## 2. Inner-then-outer calculation with no limit swap

At finite `(m,n)`, the intersection sign occurs twice in `r_a c_b` and
cancels because `g^2=1`.  After the same common translation as above,

```text
E[r_a^(m,n)c_b^(m,n)]
 =int F_a^[m](x) F_b^[n](x)dmu(x).                   (2.1)
```

Now keep `m` fixed.  Equation (1.4), applied only to the inner `n` row,
gives

```text
lim_(n->infinity) int F_a^[m]F_b^[n]dmu
 =int F_a^[m]h_b dmu.                               (2.2)
```

Only after (2.2) has been evaluated do we let `m` tend to infinity.  A
second use of (1.4) gives

```text
lim_(m->infinity) lim_(n->infinity)
 E[r_a^(m,n)c_b^(m,n)]
 =int h_a h_b dmu.                                  (2.3)
```

No two weak limits were exchanged and no convergence rate was used.  The
right side happens to be symmetric in `a,b`; this proves symmetry of the
cross-moment matrix, not equality of the two complete opposite-order grid
laws.

There are only nine pairs `(a,b)`.  Hence the same nested subsequence used
to construct the R-099 square evaluates all nine copies of (2.3) at once.
If an honest ordinary diagonal is desired, enumerate a countable
determining class for the chosen full grid law.  At stage `N`:

1. choose the outer index `m_N` so the outer limit is correct on the first
   `N` tests and all outer role gaps exceed `N`;
2. with this `m_N` fixed, choose the inner index `n_N` so the inner limit is
   correct on those tests and all nine moments, and so every inner role
   gap exceeds the largest outer role gap plus `N`.

Then one pair `(m_N,n_N)` realizes the same full grid cluster and all nine
limits simultaneously.  Every two distinct sum times in (0.4) are at
distance greater than `N`: if one axis label agrees this follows from its
other-axis gap, and if both differ the deliberately larger inner gap
prevents cancellation with the fixed outer gap.  Negative, interlaced, or
unordered times make no difference because only absolute gaps and
invertibility are used.

---

## 3. The exact Gram and equality ledger

Every role gives the same scalar top coefficient:

```text
int g(x)h_i(x)dmu(x)
 =int product_(k=0)^2g(x_k)d lambda
 =rho.                                                (3.1)
```

Because `g` is a sign, `||g||_2=1`.  Therefore (0.8) is the orthogonal
decomposition of `h_i` along `g`, and

```text
M_(ab)
 =int (rho g+v_a)(rho g+v_b)dmu
 =rho^2+<v_a,v_b>.                                   (3.2)
```

For every real vector `t=(t_0,t_1,t_2)`,

```text
t^T(M-rho^2J)t=||sum_i t_i v_i||_2^2>=0,             (3.3)
```

which proves (0.9)--(0.10).  On the diagonal,

```text
M_(ii)-rho^2=||v_i||_2^2.                            (3.4)
```

Thus `M_(ii)=rho^2` if and only if `h_i=rho g`.  If this holds, then
`<v_i,v_j>=0` for every `j`, proving the row/column propagation in
(0.13).  Conversely, all nine equalities include the three diagonal ones,
so all `v_i` vanish.  Off-diagonal equality alone is only orthogonality of
two residual responses and supplies no norm equality.

The distinction is already visible in the R-099 shared-edge-noise static
square.  Its three row syndrome signs and three column syndrome signs can
be labelled by the same independent noises, so

```text
M=(1-rho^2)I+rho^2J.                                 (3.5)
```

It has all six off-diagonal values `rho^2` but diagonal values one.  This
is exactly an orthogonal-residual Gram pattern.  It is a static implication
stress, not a one-transformation off-diagonal realization.

By contrast, the all-nine finite Fourier completion has `M=rho^2J` and
passes the necessary scalar Gram test.  Its finite positive feasibility
does not prove that a bad one-`T` row has the response purity (0.13).

---

## 4. Signed and complex conventions

All statements above are in the real Hilbert space `L2(mu;R)`.  The
coefficient `rho` in (0.2) may be negative.  Equations (0.9)--(0.13) then
still contain the ordinary nonnegative number `rho^2`; no orientation of a
negative sign is changed.

If the real space is merely complexified, the standard convention

```text
<f,h>_C=int conjugate(f)h dmu                           (4.1)
```

reduces to the same formulas because `g,h_i,v_i` are real.  For genuinely
complex phase observables, however, the un-conjugated moment
`E(r_a c_b)` is a bilinear form and need not be Hermitian or positive.
A separately formulated Hermitian cross `E(r_a conjugate(c_b))` would use
consistent conjugated arm responses and a `|rho|^2` Gram baseline.  R-724
does not silently assert that complex-phase variant and does not replace
the signed real `rho^2` by `|rho|^2` in the theorem above.

---

## 5. Exact scope

The proved arrows are

```text
one licensed ordered R-099 square
 -> all nine mixed-anchor star marginals in one chronology
 -> M_(ab)=<h_a,h_b>
 -> M-rho^2J is positive semidefinite;               (5.1)

all nine requested values rho^2
 <-> three diagonal Cauchy equalities
 <-> h_i=rho g for the three displayed parity tests. (5.2)
```

The missing arrow is

```text
bad one-T off-diagonal origin
 -> h_i=rho g for every role.                         (5.3)
```

Even (5.3) would purify only the displayed sign-parity response.  It need
not make every full-coalition response one-dimensional or make `lambda`
product.  Nothing here exchanges the two full grid limits, constructs a
mixing counterexample, proves that a bad row exists, or proves that none
exists.  In particular this report does not solve the B0/full
multiple-mixing problem.

---

## 6. Reproducibility

The companion checker is

```text
verify_r724_all_anchor_sum_grid_provenance.py
```

It independently verifies:

* the row/column symmetric-difference support and role orientation at all
  nine cells;
* the exact Gram decomposition for positive and negative `rho`;
* the PSD residual, diagonal equality, row/column propagation, and all-nine
  equivalence;
* the shared-edge pattern with six exact off-diagonal values and three
  diagonal excesses;
* a finite latent-state conditional-star model in which full-state
  conditional independence gives the Gram formula; and
* the no-limit-swap, same-diagonal, complex-convention, and B0/full scope
  markers in this report.

Only exact integer and rational arithmetic is used.
