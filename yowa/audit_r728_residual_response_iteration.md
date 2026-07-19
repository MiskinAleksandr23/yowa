# Independent hostile audit of R-728

Frozen primary artifacts:

```text
residual_response_iteration_r728.md
SHA-256 241cbcaac9a80f862ad904fb1509973e0cbd275a3b0a9945bcf452dca656998b

verify_r728_residual_response_iteration.py
SHA-256 bc8cb970e721c909c4938a83c2e71644f67b1c96e105122e6c606b68f3c82b73

residual_response_iteration_r728.sha256
SHA-256 6e695c5b920038e5f62243f17d5dac308919d7750f1484e4402d9c4f53e3478a
```

The frozen manifest is exact and the primary checker passes.

## Verdict: ACCEPT as a residual-iteration no-go

The positive residual payoff and all three firewalls are correct.

For each anchor role,

```text
h_i=Q_i F_i=rho g+v_i,              v_i perpendicular g,
sigma_i=||v_i||,
e_i=v_i/sigma_i,                                             (0.1)
```

gives the exact fixed mixed coefficient

```text
E_lambda[e_i(x_i)F_i(x_(-i))]=sigma_i.                       (0.2)
```

The literal same-anchor deleted square retains

```text
||h_i||^2=rho^2+sigma_i^2,                                  (0.3)
```

not the residual term alone.  Repeatedly subtracting only the most recent
anchor direction alternates between `g` and `e_i`; full Gram--Schmidt
exhausts the fixed response after those two vectors.  Changing the remote
word restarts the Bessel column and supplies no trace bound.

Both finite stresses survive independent reconstruction.  The strictly
positive PI density has the advertised role responses while every
all-residual top and response vanishes.  The rational two-character map is
an exact two-cycle.  The centered bent signs have exactly `N=4^m`
nonzero real Fourier coefficients, residual projective mass
`sqrt(N-1)`, and best normalized residual coefficient tending to zero.
All coefficientwise residual iterates remain constant on the same two
large sign classes, so iteration cannot create character concentration.

The conclusion is correctly scoped.  These are response/Gram and static
proper-product stresses, not off-diagonal clusters of powers of one mixing
transformation.  R-728 neither proves response purity nor resolves B0.

---

## 1. Conditional response, square energy, and the two-cycle

Because the remote marginal is product and `F_i` is a product of two unit
signs, `||F_i||=1` and conditional expectation gives `||h_i||<=1`.
Moreover

```text
<g,h_i>=E_lambda product_j g(x_j)=rho.                         (1.1)
```

Orthogonal projection therefore gives

```text
||v_i||^2=||h_i||^2-rho^2,
0<=sigma_i^2<=1-rho^2.                                       (1.2)
```

When `sigma_i>0`, (0.2) follows directly from the defining adjointness of
conditional expectation.  Centering of `e_i` follows from the centering of
`h_i` and `g`.  Since `|h_i|<=1`, the stated bound

```text
||e_i||_infinity<=(1+|rho|)/sigma_i                           (1.3)
```

is also valid; it deliberately gives no uniform bound as the residual
shrinks.

Two conditionally independent remote copies over the full anchor state
give

```text
E F_i(Y)F_i(Z)=E h_i^2=rho^2+sigma_i^2.                       (1.4)
```

Subtracting `rho g(x_i)` before squaring depends on the anchor.  Thus
`sigma_i^2` is not the same remote-only positive square.

For a fixed response `h=rho g+sigma e`, last-vector residualization is

```text
g -> sigma e -> rho g.                                        (1.5)
```

If either coefficient vanishes the procedure stops; otherwise it cycles.
Projecting against both earlier directions leaves zero.  The audit checker
verifies this at a different exact Pythagorean probe from the primary.

---

## 2. The Bessel ledger is columnwise

For one fixed remote word `F` and an orthonormal anchor family `(a_j)`,

```text
sum_j |<a_j,QF>|^2<=||QF||^2<=1.                               (2.1)
```

Replacing `F` by `F_k` gives a separate inequality for every column.  It
does not allow summation over `k`.  The identity operator on an arbitrarily
large Hilbert space maps every orthonormal input to a unit orthonormal
output and saturates all columns.  In the elementary abelian group graph,
the concrete diagonal subspace has exactly this behavior:

```text
Q(chi tensor chi)=chi.                                         (2.2)
```

Consequently contraction, positivity, and Bessel alone do not provide a
Hilbert--Schmidt, nuclear, or projective budget for moving remote words.

---

## 3. Independent audit of the full-support PI stress

Let one state contain four independent fair signs `g,e_0,e_1,e_2`, and use

```text
d lambda/d mu^3
 =1+rho g_0g_1g_2
   +sum_i sigma_i e_i(x_i) product_(j!=i)g_j.                   (3.1)
```

The strict inequality

```text
|rho|+sum_i|sigma_i|<1                                        (3.2)
```

makes every atom positive.  Every nonconstant term in (3.1) is centered in
each of the three roles, so integrating out any one role kills it.  Hence
all pair marginals are exactly `mu^2`.

Multiplying by the remote `g` word and integrating gives exactly

```text
h_i=rho g+sigma_i e_i.                                         (3.3)
```

All cross residual inner products vanish, so

```text
M=rho^2J+diag(sigma_0^2,sigma_1^2,sigma_2^2).                  (3.4)
```

On the other hand, the all-residual triple and every all-residual remote
response vanish.  In each perturbation term at least one unmatched
independent `e_j` or `g` remains centered.  Thus the nonzero mixed witnesses

```text
(e_i at anchor; g,g remotely)                                  (3.5)
```

do not form a new homogeneous residual row.  The independent checker
enumerates all `16^3` atoms and every relevant conditional table exactly.

---

## 4. Exact abelian recursion and rational cycle

On the graph `x_0=x_1+x_2` of an elementary abelian two-group, a real
Fourier expansion `f=sum c_chi chi` obeys

```text
Q(f tensor f)=sum c_chi^2 chi,
rho=sum c_chi^3,
sigma^2=sum c_chi^4-(sum c_chi^3)^2.                            (4.1)
```

The normalized residual map is therefore

```text
T(c)_chi=(c_chi^2-rho c_chi)/sigma.                             (4.2)
```

It is unit and orthogonal to its immediate predecessor.  That does not
make different iterates mutually orthogonal.  Direct rational arithmetic
gives

```text
(3/5,4/5) -> (-4/5,3/5) -> (3/5,4/5),                         (4.3)

rho_0=91/125, sigma_0=12/125,
rho_1=-37/125, sigma_1=84/125.                                 (4.4)
```

This is an exact cycle, not a numerical approximation.

---

## 5. Bent-sign Fourier and projective constants

For

```text
g_m(z,u,v)=(-1)^(z+sum_j u_jv_j),
N=4^m,                                                          (5.1)
```

the `z` factor makes the sign centered and restricts Fourier support to
characters containing the `z` character.  The quadratic part is bent, so
there are exactly `N` nonzero coefficients

```text
c_chi=s_chi/sqrt(N),                  s_chi in {+-1}.             (5.2)
```

Since `g_m(0)=1`, Fourier inversion gives `sum s_chi=sqrt(N)`, and hence

```text
N_+=(N+sqrt(N))/2,
N_-=(N-sqrt(N))/2.                                             (5.3)
```

The group response and residual constants are then

```text
rho=1/N,
||h||^2=1/N,
||v||^2=(N-1)/N^2,                                             (5.4)

d_chi=(1-s_chi/sqrt(N))/sqrt(N-1).                             (5.5)
```

Summing separately over the two sign classes gives the exact projective
mass and maximum

```text
sum|d_chi|=sqrt(N-1),
max|d_chi|=(1+1/sqrt(N))/sqrt(N-1).                             (5.6)
```

The audit checker reconstructs the Walsh transform directly for
`m=1,2,3,4`, including the class counts, response norm, residual norm,
projective mass, and best coefficient.

Every operation in (4.2) is an entrywise polynomial followed by one global
scalar normalization.  Therefore coefficients equal within either initial
sign class remain equal at every later nonzero iterate.  Any normalized
two-class vector with class sizes `N_+,N_-` obeys

```text
max coefficient <=1/sqrt(N_-),
ell1 mass >=sqrt(N_-).                                         (5.7)
```

If an iterate becomes zero, iteration stops.  Otherwise (5.7) rules out
selection of one character uniformly as `m` grows.  Since all Fourier
mass is already in one-dimensional real characters, the noncommutative
block defect is zero while the R-720 projective hypothesis fails in the
sharp diffuse direction.

---

## 6. Scope verdict

The proved negative chain is only

```text
R-724 residual Gram data
 -/-> homogeneous all-residual response
 -/-> accumulating Bessel budget
 -/-> bounded projective character mass.                         (6.1)
```

The PI density is a static full-support proper-product law.  The abelian
graph is a static proper-product group joining.  Neither is asserted to be
a separated off-diagonal cluster generated by powers of one mixing
transformation.  No grouped/interleaved limit exchange, physical address
typing, or origin-weighted localization is supplied.

Accordingly the frozen R-728 conclusion is accepted: residual normalization
does not manufacture the missing R-720 projective bound from the R-724
Gram split.  B0 remains open.  No repair of the primary is required.
