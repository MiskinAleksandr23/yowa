# Independent hostile audit of the R-763 rank-one polynomial compiler

## 0. Verdict

**ACCEPT, with two binding scope clarifications and no material defect.**

The external rank-one projection ledger, the physical polynomial
decomposition, the product and diagonal firewalls, the signed multiplier
`m_N`, its norms and coefficient budgets, and the conditional R-753
constant all check independently.

The first clarification is integrability.  The external projection requires
only `L2`, but the physical products `A_u=X_uv` and the fourth-moment kernel
require the word functions to be bounded or at least to have the relevant
`L4` integrability.  The intended finite word/cylinder setting supplies
this; it should not be inferred from bare `L2` orthogonality alone.

The second clarification is downstream typing.  R-753 groups any already
defined same-row numerical kernel and gives the constant `tau/sqrt(2)`.
It does not turn the centered polynomial into a uniformly bounded pure-pair
occurrence compiler.  That compiler, diagonal dilution, and positive excess
response are all explicit hypotheses of Proposition 4.1/`G_square-excess`.

The frozen primary correctly retains both firewalls.  It proves no new
unconditional route to `G_split` and makes no graph counterexample claim.

```text
external Hilbert rank-one compression
 -> ideal T,D ledger;                                           PROVED

external compression -> physical Markov/R-425 square;          FALSE

raw physical fourth moment
 -> positive centered excess covariance;                       FALSE
                                                   product baseline

centered polynomial -> bounded R-733 pair compiler;             NOT GIVEN
                                                   projective mass grows

G_square-excess -> Q_all>=tau/sqrt(2)+o(1);                     PROVED
                                                   conditionally

Q_all -> normalized pair/CI endpoint;                           G_split OPEN
```

---

## 1. External projection and physical typing

For centered orthogonal copies with `||X_u||_2^2=sigma^2`,

```text
v=N^(-1/2)sum_uX_u,
||v||_2^2=sigma^2,
<X_u,v>=sigma^2/sqrt(N).
```

Therefore

```text
P_vX_w=v/sqrt(N),
<X_u,P_vX_w>=sigma^2/N.
```

The normalized full flat and diagonal are respectively `sigma^2` and
`sigma^2/N`; the deleted coefficient is exactly
`sigma^2(1-1/N)`.

This is not a physical square.  Since `v` is centered, `P_v1=0`.  For two
fair signs and `f=1_(X_1=X_2=1)`, direct projection gives

```text
P_vf=(X_1+X_2)/4,
```

which is negative on `(-1,-1)`.  Thus `P_v` is neither unital nor positivity
preserving.  The signed kernel `v(x)v(y)/sigma^2` has zero row mass, not
probability row mass.

For Rademacher flats, `||v||_infinity=sqrt(N)`.  The elementary density
`1+c v(x)v(y)` is nonnegative for all sign configurations only if
`|c|<=1/N`; the all-plus/all-minus pair attains the negative extreme.  The
claimed attenuation is exact.

---

## 2. Polynomial baseline and centered diagonal

Put `A_u=X_uv`.  The identities

```text
N^(-1/2)sum_uA_u=v^2,
E A_u=sigma^2/sqrt(N)
```

give

```text
A_u=sigma^2/sqrt(N)+A_u^circ,
B_poly(u,w)=sigma^2/N+B_circ(u,w).
```

Consequently

```text
T_poly=sigma^2+T_circ,
D_poly=sigma^2/N+D_circ.
```

On independent arms every centered cross expectation vanishes.  Thus
`B_circ=0`, while the raw matrix is the constant matrix `sigma^2/N` and its
deleted coefficient remains `sigma^2(1-1/N)`.  This verifies that the whole
raw gain is a product-law baseline.

For a diagonal coupling of fair Rademacher words (`sigma=1`),

```text
E v^4=3-2/N,
T_poly=3-2/N,       D_poly=1,
T_circ=2-2/N,       D_circ=1-1/N.
```

The centered response is positive but its diagonal is not diluted.  The
product and diagonal examples therefore independently block both unjustified
implications from raw fourth-moment positivity.

---

## 3. Self-contraction, occurrence support, and `m_N`

For fair signs,

```text
X_uv=1/sqrt(N)+N^(-1/2)sum_(a!=u)X_uX_a.
```

The constant self term on each arm produces the raw entry `1/N`.  For a
nominal off-word entry `(u,w)`, this monomial contains no physical pair
occurrence joining `u` to `w`.  R-753 may group its numerical address, but
that does not repair its occurrence support.

After centering, each word contributes `N-1` pair terms, all with coefficient
`1/sqrt(N)`.  Hence its exact coefficient `ell1` mass and supremum scale are

```text
(N-1)/sqrt(N),
```

which diverges.  This violates the uniform R-733 projective budget.

The proposed signed multiplier satisfies

```text
m_N=(v^2-1)/2+1/N
   =1/N+(1/N)sum_(u<w)X_uX_w.
```

Walsh orthogonality gives, for every `u,w`,

```text
E[X_um_NX_w]=1/N.
```

Thus its matrix on the linear word span is the external constant matrix,
but it is not the same operator: `E m_N=1/N` whereas `P_v1=0`.

Writing `M=binom(N,2)`, the exact budgets are

```text
||m_N||_infinity=(N-1)/2+1/N,
pair coefficient ell1=M/N=(N-1)/2,
pair coefficient ell2^2=M/N^2=(N-1)/(2N).
```

For `N>=4`, the minimum value is negative.  The Hilbert coefficient mass
stays bounded, but positivity, the uniform factor bound, and the projective
`ell1` budget all fail.  Calling the expression rank one does not change
these cell-local requirements.

---

## 4. Conditional R-753 constant and final scope

For any real same-row kernel, R-753's finite identity is

```text
T_d-D_d=(2sqrt(M_d)/N_d)Q_(d,all),
M_d=N_d(N_d-1)/2.
```

Thus, under the actual hypotheses `T_(d,circ)>=tau` and
`D_(d,circ)=o(1)`,

```text
Q_(d,all)
 >=(tau-o(1))N_d/(2sqrt(M_d))
 = (tau-o(1))sqrt[N_d/(2(N_d-1))].
```

As `N_d->infinity`, the last factor tends to `1/sqrt(2)` from above, so

```text
liminf_d Q_(d,all)>=tau/sqrt(2).
```

No feature factorization or cross-depth branch is needed for this numerical
grouping.  But the premises do not follow from the raw fourth moment, and
the identity does not create the bounded pure-pair compiler required by the
later release.  The primary's conditional status and `G_split OPEN` ledger
are therefore correct.

