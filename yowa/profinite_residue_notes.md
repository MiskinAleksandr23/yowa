# R-061: profinite thinning of homogeneous bad shapes

This note records an additional compatibility forced by the integer origin of
the cyclic-root shapes.  It is stronger than arbitrary formal
superlacunarity, but by itself still leaves a moving-quotient barrier.

## 1. Profinite Cauchy thinning

Let `v_m=(n_0(m),...,n_(r-1)(m)) in Z^r` be any sequence.  There are a
subsequence, integers

```text
1=L_1 | L_2 | L_3 | ... ,       L_j -> infinity,
```

and residue vectors `a^(j) in (Z/L_j Z)^r` such that every retained
`v_m` after the `j`th retained term is congruent to `a^(j)` modulo `L_j`.

Proof: take for example `L_j=j!`.  Successively pass to an infinite
subsequence contained in one of the finitely many residue classes modulo
`L_j`, and take the diagonal subsequence.  Divisibility makes the residue
choices compatible.  Any pre-existing pairwise-separation property and any
nonzero correlation limit survive.

## 2. Consequence for R-056 polynomials

The cyclic-root reduction uses `q=r+1` and

```text
p_m(u)=sum_(i=0)^(r-1) u^(q n_i(m)-i).                (2.1)
```

For two retained tail indices `a,b` after stage `j`, every paired exponent
difference is divisible by `qL_j`; hence over `F_2[u,u^(-1)]`

```text
p_a+p_b=(1+u^(qL_j)) Q_(a,b,j),                       (2.2)
```

where explicitly each role contributes a step-`qL_j` geometric path:

```text
Q_(a,b,j)=sum_i u^(q min(n_i(a),n_i(b))-i)
                  sum_(t=0)^(|n_i(a)-n_i(b)|/L_j-1)
                     u^(qL_j t),                      (2.3)
```

with the obvious Laurent shift if the order is reversed.  Formula (2.2) is
an exact lift, not merely a congruence modulo a cyclic quotient.  Negative
exponents are harmless after multiplying by a monomial.

For a sign configuration `x`, it gives the pointwise identity

```text
chi_(p_a)(x) chi_(p_b)(x)
 = chi_(Q)(x) chi_(Q)(T^(qL_j)x).                     (2.4)
```

Thus a product of two bad row parities is a two-point product at a lag which
tends to infinity, but the endpoint observable `chi_Q` varies with
`a,b,j` and its support normally grows.

## 3. Exact barrier

Ordinary twofold mixing applies to
`<h,U^(qL_j)h>` only for one fixed `h`.  It gives no estimate for the moving
characters `h_j=chi_(Q_(a,b,j))` in (2.4).  The geometric path lengths in
(2.3) can grow arbitrarily fast; superincreasing tuple sequences show that
profinite thinning supplies no bounded-support quotient.  Replacing `L_j`
by a multiple only subdivides or lengthens the same paths.

Consequently (2.2) is a genuine one-generator compatibility identity and a
useful target for R-059, but a proof still needs either:

1. a uniform finite-template approximation for `chi_Q`;
2. a robust nonlinear test insensitive to the quotient length; or
3. an origin-specific compactness theorem making a nonzero fraction of the
   `Q` characters precompact modulo shifts.

Asserting that the moving `chi_Q` can be frozen is exactly the uniformity
step forbidden by qualitative mixing.  The identity is therefore recorded
as a surviving lemma, not as a twofold-mixing contradiction.
