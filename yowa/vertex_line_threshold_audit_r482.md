# R-482: independent audit of the vertex-line threshold argument

## 0. Verdict

The conclusion of R-478 is valid under the certified hypotheses of
R-442, R-446 and R-459:

```text
b_(d,v) -> 0                         (2 <= v < 2r).
```

No order-`2r` moment, no mixing rate, and no interchange of the row limit
with the depth limit is hidden in the proof.  The only substantive input
beyond exact source regrouping is the joint moment theorem through
`2r-1`; multilinear uniform boundedness legitimately upgrades its
pointwise-in-the-payload conclusion to the uniform moving-payload estimate
needed after finite-`m` centering.

Two notational qualifications should be retained.

1. The constant supplied by uniform boundedness is not certified to
   depend only on `r,k`; it may depend on the fixed ordered hierarchy.
   The constants in the incidence estimate may additionally depend on the
   fixed bounded payload.  They are uniform in `d,m` and in the injection,
   which is exactly what the limiting argument needs.
2. For a nonzero payload the source-line formula is literally written for
   `h_tilde=h/||h||_2`; the omitted fixed factor is harmless.  If
   `||h||_2=0`, every pair coefficient is zero.

Neither point alters a power of `N` or the decay conclusion.

## 1. The `r`-cell product dichotomy

Let `U` consist of `r` distinct words in `[r]^d`.  Every proper subset has
product law by R-172.  For the full centered coefficient, delete successive
common coordinates until the first coordinate at which the words differ.

* If fewer than `r` symbols occur there, proper-slab productness separates
  the symbol classes, and each class contains fewer than `r` cells; R-172
  makes each class product.
* If all `r` symbols occur, every symbol occurs once.  R-442, rerooted in
  an arbitrary target orientation, annihilates the coefficient unless all
  remaining word suffixes agree.  Agreement is exactly the assertion that
  `U` is a complete coordinate-axis line.

This proves the arbitrary-centered-function version of R-478 (2.1).  It
does not come from polarization of one sign.  Expanding arbitrary bounded
functions into their means plus centered parts, using the proper-subset
product law for every non-full term, proves the full rectangular product
law off an axis.  Thus Lemma 2.1 is sound.

## 2. Source-line identity and order of limits

For `h_tilde=h/||h||_2`, the coefficient attached to a fixed incidence
pattern and injection is exactly

```text
c_d(phi(E_0),...,phi(E_(r-1)))
 = lim_m int_(eta_d) product_(a in V) J_(phi(a)) F_(a,m),

F_(a,m)=product_(i:a in E_i) h_tilde o T^(p_i(m)).
```

Indeed, unfold the definition of `eta_(d+1)` once and group the resulting
`2r` factors by their source word.  The diagonal action satisfies
`S_d^n J_u h=J_u(h o T^n)`, so there is no sign or orientation change.

The quantifiers are

```text
fix d and the finite incidence sum;
take the selected row limit m;
then let d tend to infinity.
```

Consequently finite sums commute with the `m`-limit, but no two infinite
limits are exchanged.  For `d_a<r`, the base graph joining has product
proper marginals and hence

```text
lim_m int F_(a,m)dmu=0.
```

For `d_a=r` the mean is merely bounded.  This is exactly the dichotomy
used later.  It remains correct whether the simultaneous cluster selector
is written as the ultrafilter of R-438 or as successively selected ordinary
subsequences.

## 3. Axis count at `v=r`

If the source set is not an axis line, Section 1 factorizes the integrand
in Section 2.  Since `sum_a d_a=2r`, not all `r` vertices can have degree
`r`; at least one factor has a mean tending to zero.  Hence the coefficient
vanishes.

There are `d r^(d-1)` coordinate lines.  On a fixed line, inclusion--
exclusion gives exactly

```text
A_r=sum_(j=0)^r (-1)^j binom(r,j)binom(r-j,2)^r
```

ordered role-edge tuples whose vertex union is the whole line.  Since a
unit pair-sector coefficient has modulus at most one,

```text
|b_(d,r)|
 <= d r^(d-1) A_r binom(N,2)^(-r/2)
 = O_(r)(d N^(1-r)).
```

The inclusion--exclusion signs and the power of `N` are correct.

## 4. Multilinear uniform boundedness

For fixed `k<=2r-1`, put

```text
L_d(f_1,...,f_k)=int_(eta_d) product_j A_df_j
```

on the Banach space `L_infinity,0(mu)`.  Each `L_d` is a continuous
`k`-linear form (its norm may grow with `d`).  R-446/R-459 proves
convergence, hence boundedness in `d`, for every fixed tuple.  The standard
multilinear Banach--Steinhaus theorem therefore gives

```text
sup_d ||L_d|| < infinity.
```

This is uniform over all centered payloads in the unit ball, so it applies
to the `m`-dependent centered line functions.  The theorem through
`2r-1` was independently audited in R-459 and its proof uses only moments
through `2r-2` in the heavy-role step.  Thus this invocation contains no
degree-`2r` circularity.

## 5. Partition-lattice identity

For centered `f_1,...,f_k`, Moebius inversion of the kernel partition of a
map `[k]->W_d` gives exactly

```text
N^(-k/2) sum_(phi:[k] hookrightarrow W_d)
 E product_a J_(phi(a))f_a

=sum_(pi in Pi_k) mu(hat0,pi) N^((|pi|-k)/2)
 E product_(B in pi) A_d(product_(a in B)f_a).
```

If `pi` has `p` blocks and `s` singleton blocks, and `q` factors remain
centered after expanding block-products into mean plus centered part, then
every singleton must be among those `q` factors.  Constants contribute
`sqrt(N)`, so the exact exponent is

```text
p-(k+q)/2.
```

Since `k>=2p-s` and `q>=s`, this exponent is nonpositive.  Multilinear
uniform boundedness controls the remaining `q` centered complete averages.
The case `q=0` is the scalar expectation `1` and obeys the same exponent
ledger.  Therefore the canonical injective statistic of every order
`k<=2r-1` is uniformly bounded.  No factor of `N`, factorial, or Moebius
coefficient is missing.

## 6. Moving line functions and extension count

Center every `F_(a,m)` at the finite row parameter.  After taking the row
limit, any term that scalarizes a vertex of degree `<r` vanishes.  If
`Q` is a set of `q` scalarized full-degree vertices, first inject the other
`v-q` vertices.  Every such injection has exactly

```text
(N-(v-q))_q=(N-v+q)_q
```

extensions to the scalar vertices.  The canonical statistic contributes
`O(N^((v-q)/2))`, so the unnormalized term is

```text
O(N^q N^((v-q)/2))=O(N^((v+q)/2)).
```

When `v-q=0` (possible only in the two-full-degree-vertex scalar term),
the order-zero canonical statistic is interpreted as `1`; the same count
gives `O(N^2)`.  Thus the endpoint omitted from the formal statement of
Lemma 4.1 causes no gap.

If `t` vertices have degree `r`, then `t<=2`.  The incidence ledger gives

```text
t=0: q=0;
t=1: v<=r+1;
t=2: v=2.
```

After multiplication by `M^(-r/2)=O_r(N^(-r))`, the worst powers are

```text
N^(v/2-r),
N^((v+1)/2-r),
N^(2-r),
```

respectively.  They all tend to zero for `v<2r` (and `r>=5`).  There are
only finitely many labeled incidence patterns for fixed `r`; passing from
labeled patterns to physical tuples changes only a fixed multiplicity.

## 7. Finite abstract countermodel test

The proof after the source identity can be stated without dynamics.  Any
triangular family with

```text
sup_d |E product_(j<=k) A_df_j|
 <=C_k product_j||f_j||_infinity       (k<=2r-1)
```

obeys the partition-lattice injection bound above.  Hence a fixed
`v<2r` incidence aggregate of size `N^r` cannot retain flat mass: without
full-degree vertices it is at most `N^(v/2-r)`, and each scalarized
full-degree vertex changes the exponent by exactly `1/2`, subject to the
degree ledger.  Therefore there is no finite abstract countermodel
satisfying the stated moment hypotheses and violating (5.8).

At `v=2r`, every vertex has degree one, the normalization becomes flat,
and the discrete-partition term is the mixed `2r`-th complete-average
moment.  The R-459 cyclic perturbation and other static stresses do not
contradict the result: they either occur at one finite depth or fail the
uniform hierarchy moment hypotheses.  The proof correctly stops at the
disjoint-edge sector.

## 8. Registered conclusion

R-478 survives the source-origin, quantifier, Banach--Steinhaus,
Moebius-power, moving-centering, extension-count, and normalization audits.
Its exact contribution is to eliminate every repeated-source sector in
the first unknown quadratic top moment.  It does not estimate the remaining
`2r`-distinct-source canonical statistic and therefore does not silently
claim the missing next moment.
