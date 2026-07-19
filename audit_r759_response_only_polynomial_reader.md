# Independent hostile audit of R-759B response-only polynomial readers

## 0. Verdict

**ACCEPT.**  The first-chaos projection, stationary diagonal-time kernel,
degree-one vertex-to-edge normalization, raw polynomial coefficient ledger,
conditional R-734 obstruction, and canonical-prefix no-go are all correct.

The note keeps the decisive typing boundaries explicit:

1. the grouped response square is `K^*|g><g|K`, not the bare protected
   conditional square `K^*K`;
2. raw word-polynomial `ell1` mass is neither the R-733 local-payload
   projective norm nor the R-734 full-cut Schur multiplier norm;
3. Proposition 5.1 begins only after a same-row complete-injective physical
   surrogate with the correct normalization has been supplied; and
4. the Bernoulli kernel is supported on synchronized time collisions, not
   on a separated complete-injective graph row.

Accordingly R-759B proves a conditional complexity obstruction and a sharp
soft synchronization firewall.  It does not prove that every physical
response-only reader is impossible, does not construct the origin compiler,
and proves no theorem or counterexample for multiple mixing.

Audited frozen inputs:

```text
4fa4f967164125d7c6df2143d2f175c70603c6bb71a46d3f3b14d47ab731d9d0  r759_response_only_polynomial_reader.md
164c4ea76e7ef0e94363d2f801299d2d9eb6f072160136d33b22f70785bbd4e3  verify_r759_response_only_polynomial_reader.py
```

---

## 1. First-word-span projection

Let `P_1` project onto the orthonormal word span.  Since both `v` and every
`X_w` lie in that span,

```text
<g,v>=<P_1g,v>,
<g,X_w>=<P_1g,X_w>.
```

The response scalar therefore depends only on `P_1g`.

For iid Rademacher coordinates and `g=phi(v)`, permutation symmetry makes
all coefficients `<g,X_w>` equal to a common `c`.  Since

```text
<g,v>=sqrt(N)c,
```

one obtains

```text
P_1g=<g,v>v,
E_N(g)=(N-1)|c|^2=(1-1/N)|<g,v>|^2.
```

This remains true for a finite-label Borel reader, a polynomial, or an
`L2` chaos expansion.  It says that all components orthogonal to the
collected first word chaos are invisible to this particular scalar; it does
not say that the whole nonlinear reader equals its first-chaos projection.

For `g=sgn(v)`, permutation symmetry and interpolation give the advertised
uniform bound.  Indeed `||v||_2=1`, `E v^4=3-2/N<=3`, and

```text
||v||_2<=||v||_1^(1/3)||v||_4^(2/3)
```

imply `E|v|>=1/sqrt(3)`.  For odd `N` there is no zero tie and the reader is
binary.  The primary correctly uses three values when ties are possible by
declaring `sgn(0)=0`.

If `a=<g,v>` and `b=<p(v),v>`, `L2` approximation gives `|a-b|<=epsilon`.
The difference of squares then has the exact bound

```text
||a|^2-|b|^2|
 <=epsilon(2|a|+epsilon).
```

Multiplication by `1-1/N` proves Proposition 1.2.  Constants are invisible
because every word and the flat are centered.

---

## 2. Stationary synchronization kernel

At distinct Bernoulli times, the centered reader slab and every payload
coordinate are independent, so every coefficient in the response scalar is
zero.  At equal times, Section 1 applies.  Therefore

```text
E_N^phi(j,k)
 =(1-1/N)|<g_0,v_0>|^2 1_(j=k).
```

For the degree-one reader, `<v,v>=1`, giving exactly `(1-1/N)1_(j=k)`.
For the sign reader, the diagonal value stays uniformly positive while the
off-diagonal value remains exactly zero.

This stress survives arbitrarily strong ordinary mixing because it uses a
moving synchronized reader.  Its positive entries have `j=k`, so it does
not satisfy pairwise separation and is not the complete-injective endpoint
of R-734.  The primary consistently calls it a soft implication stress.

Polynomial approximation can change the diagonal coefficient but cannot
change this time support: a polynomial of the slab at time `j` is still
independent of a payload at `k!=j` after its constant part is removed.

---

## 3. Degree-one edge normalization

For `e={u,w}`,

```text
s_e=2^(-1/2)(X_u tensor X_w+X_w tensor X_u)
```

has norm one, and different unordered edges are orthogonal.  Directly,

```text
v tensor v-N^(-1)sum_wX_w tensor X_w
 =N^(-1)sum_(u!=w)X_u tensor X_w
 =(sqrt(2)/N)sum_e s_e.
```

Since `M=N(N-1)/2`, the coefficient of the unit edge flat is

```text
sqrt(2M)/N=sqrt((N-1)/N).
```

Its squared norm is `1-1/N`.  Independent rolewise tensoring raises this
coefficient to the `t`th power; it does not create the distinct common-
vertex compiler of R-746, exactly as the primary warns.

The identity is an external Hilbert regrouping.  It neither changes the
ordered graph chronology nor identifies the response rank-one operator
with the protected bare square.  This is why the absence of a counting loss
does not close the route.

---

## 4. Polynomial coefficient and payload norm audit

A degree-`k` monomial in normalized word sums expands before collection into
`N^k` address terms of magnitude `|c|N^(-k/2)`.  Its displayed raw
coefficient `ell1` mass is exactly `|c|N^(k/2)`.  Summing over monomials
gives the upper accounting bound in the primary.  It is not a lower bound
because equal Walsh characters can collect and cancel.

The one genuine lower bound is also exact.  If

```text
P_1g=sum_w b_wX_w,
||X_w||_2^2=sigma^2,
```

then

```text
|<g,v>|
 =sigma^2 N^(-1/2)|sum_wb_w|
 <=sigma^2 N^(-1/2)sum_w|b_w|.
```

Thus response at least `rho` forces the stated `rho sqrt(N)/sigma^2` first-
chaos `ell1` mass.  In a Rademacher polynomial, collecting raw monomials to
Walsh characters can only decrease total `ell1`, so the same lower bound
holds for that particular raw representation.

None of these coefficients is a physical R-733 or R-734 norm:

- R-733 measures a bounded finite expansion of a local symmetric two-cell
  payload into centered one-cell factors;
- `Lambda_S` measures the full occurrence weight as an `S_1` Schur
  multiplier in every physical target cut.

A normalized flat address mask can absorb `Omega(sqrt(N))` word-basis mass,
and an abstract polynomial need not have complete-injective support.
R-759B makes no forbidden comparison between these norms.

---

## 5. Conditional R-734 proposition

Assume the exact hypotheses of Proposition 5.1, including one R-733 payload,
one complete-injective physical endpoint, a full occurrence-weight extension
controlled in every target cut, and

```text
D_d^inj[w_d;h_d]=c_d+o(1),
|c_d|>=rho.
```

The triangle inequality gives `|D_d^inj|>=rho/2` eventually.  Frozen R-734
then gives

```text
rho/2
 <=C_(R,payload)sqrt(d+1)e^(-kappa_R d)Lambda_S(w_d),
```

which rearranges to the exact bound in R-759B.  The power of `d+1` is
`-1/2`, and no factor of `N_d^R` is missing because that factor is already
part of the hypothesis identifying the scalar with the physically
normalized endpoint weight.

This is only an obstruction to bounded or subcritical Schur complexity.
It permits exponential-complexity survivors, non-CI support, or failure of
the physical identification.  R-734 is never used as a lower-frame theorem.

---

## 6. Canonical prefix channel

For the registered prefix face,

```text
E(v_d|A_(k,d))
 =R^(-(d-k)/2)iota_(k,d)v_k.
```

The squared norm and Cauchy--Schwarz give exactly the energy and reader
bounds stated in R-759B.  Orthogonal projection also gives the best
approximation error

```text
||v_d||_2^2-||E(v_d|A_(k,d))||_2^2
 =||q||_2^2[1-R^(-(d-k))].
```

At fixed `k`, response vanishes and error stays order one.  This closes only
the canonical prefix-factor route.  A different source-adapted graph reader
is not shown to factor through that face.

---

## 7. Final audited ledger

```text
reader -> first-word projection for the grouped response;       PROVED

degree-one external square -> unit symmetric edge flat;         PROVED

polynomial/finite-label complexity -> separated CI response;    FALSE
                                                        softly

positive o(1)-matched typed CI surrogate
 -> exponential R-734 Schur complexity;                         PROVED
                                                        conditionally

canonical fixed-prefix response surrogate;                      CLOSED NO

actual fixed marked graph origin
 -> same-row source-adapted CI compiler;                         OPEN

impossibility of every response-only physical reader;           NOT PROVED.
```

