# R-182: the second outer face square kills the unmodified R-180 soft square

## 0. Result

Let `nu_rho` be the **unmodified** `3 by 3` full-support law of R-180, with
`0<|rho|<1/3`.  It satisfies all first-level arbitrary-face channel and
adjoint identities.  It cannot be the second law `eta_2` of an ordered
same-source hierarchy satisfying the next arbitrary-face identities.

R-181 later shows that the row-pair Fourier coefficients can be altered
without changing any of R-180's first-level identities; its modified law
does extend through the next face channel.  Thus the obstruction below is
a sharp audit of the particular R-180 density, not a universal soft
contradiction.

The obstruction for that density is already one-dimensional.  In the
one-row space let

```text
h(y_0,y_1,y_2)
  =(y_0y_1y_2-rho)/sqrt(1-rho^2).                     (0.1)
```

For two different outer rows `a!=b`, the row-to-row conditional operator
of `nu_rho` acts on `h` by

```text
R_(ab)h=q h,             q=-rho^2/(1-rho^2),          (0.2)
```

whereas the innermost-column cochannel acts by

```text
C_1h=tau h tensor h,
tau=-rho^3/(1-rho^2)^(3/2).                           (0.3)
```

The full second-outer-level arbitrary-face identities, in both channel
orientations, imply

```text
C_1R_(ab)=(R_(ab) tensor R_(ab))C_1.                  (0.4)
```

Equations (0.2)--(0.4) give `q tau=q^2 tau`.  For `rho!=0`, one has
`tau!=0`, `q!=0`, and `q!=1`, a contradiction.  Thus the full
second-outer-level square forces `rho=0` in the R-180 family.

This does not by itself kill an arbitrary soft bad joining: it proves that
the explicit positive first-level stress law in R-180 cannot be prolonged
by even one further same-source face layer.  It also identifies the first
genuinely effective same-source equation: transport of the parity synergy
through two different outer faces.

---

## 1. Orientation and the complete second-level identities

Put

```text
Omega_0={-1,1},
eta_0=uniform,
Omega_1=Omega_0^[3],
eta_1=P_rho,
Omega_2=Omega_1^[3],
eta_2=nu_rho.                                         (1.1)
```

We identify `Omega_2` with the array `(x_(a,j))`, where `a` is the
outer-row label and `j` is the oldest, innermost-slab label.  Thus

```text
Y_a=(x_(a,0),x_(a,1),x_(a,2))                         (1.2)
```

is outer face `a`, while

```text
Z_j=(x_(0,j),x_(1,j),x_(2,j))                         (1.3)
```

is innermost slab `j`.  Both have law `P_rho`; every proper family of the
`Z_j` has product law.

Let `H_k=L^2_0(eta_k)`.  The outer-face isometry is

```text
J_a:H_1 -> H_2,              J_af=f(Y_a).             (1.4)
```

For each target role `t in [3]`, let

```text
C_1^(t):H_1 -> tensor_(j!=t) H_1                     (1.5)
```

be the cochannel of `eta_2` when innermost slab `Z_t` is the target.  In
conditional-expectation notation,

```text
(C_1^(t)f)((Z_j)_(j!=t))
     =E_nu[f(Z_t) | (Z_j)_(j!=t)].                    (1.6)
```

This identification uses the product law of the two remote slabs.  Put
`A_1^(t)=(C_1^(t))^*`.

Now suppose that a third law `eta_3` exists with the same ordered
proper-slab structure, and denote its innermost cochannels by `C_2^(t)`
and their adjoints by `A_2^(t)`.  The complete second-outer-level
arbitrary-face identities are, for every outer face `a` and every target
role `t`,

```text
C_2^(t)J_a
  =(tensor_(j!=t)J_a) C_1^(t),                        (1.7)

A_2^(t)(tensor_(j!=t)J_a)
  =J_a A_1^(t).                                       (1.8)
```

Equation (1.7) says that a target observable in outer face `a` has no
response outside the tensor product of that same face.  Equation (1.8)
is the reverse conditional channel; it is a separate part of the
same-source R-151 conclusion and is not silently inferred from static
face consistency.

Fix `a,b` and define, with the orientation used in R-172 and R-179,

```text
R_(ab)=J_a^*J_b:H_1->H_1,
(R_(ab)f)(Y_a)=E_nu[f(Y_b)|Y_a].                       (1.9)
```

Taking the adjoint form of (1.8) gives

```text
(tensor_(j!=t)J_a^*)C_2^(t)=C_1^(t)J_a^*.             (1.10)
```

Compose (1.10), (1.7) for face `b`, and (1.9).  This yields the full
cross-face transport identity

```text
C_1^(t)R_(ab)
 =(tensor_(j!=t)R_(ab)) C_1^(t)                       (1.11)
```

for every `a,b,t`.  For three roles, the right side is
`(R_(ab) tensor R_(ab))C_1^(t)`.  Explicitly,

```text
C_1^(t)J_a^*J_b
 =(tensor J_a^*)C_2^(t)J_b
 =(tensor J_a^*)(tensor J_b)C_1^(t)
 =(R_(ab) tensor R_(ab))C_1^(t).                      (1.12)
```

This is a two-outer-level identity.  It is not among the first-level
equations verified in R-180.

---

## 2. The row cross channel on the parity synergy

Write

```text
R_a=product_(j=0)^2 x_(a,j).                          (2.1)
```

The R-180 density is

```text
D_rho=Q(C_0,C_1,C_2)(1+rho(R_0+R_1+R_2)),             (2.2)
```

where `Q` contains only column characters of degrees zero, one, and two.
Integrate out the row different from `a,b`.  Every nonconstant column
character meets that omitted row.  Multiplication by one row parity can
cancel at most two of its three omitted-row cells, because `Q` has no
degree-three column term.  Hence all such terms vanish.  The exact
two-row marginal density relative to the uniform law is

```text
1+rho R_a+rho R_b.                                    (2.3)
```

Consequently

```text
E R_a=E R_b=rho,              E(R_aR_b)=0.            (2.4)
```

More precisely, conditioning (2.3) on the whole row `Y_a` gives

```text
E[R_b|Y_a]=rho/(1+rho R_a).                           (2.5)
```

With `h` as in (0.1), the right side after centering is

```text
E[h(Y_b)|Y_a]
 =-rho^2/(1-rho^2) h(Y_a).                            (2.6)
```

Indeed, for a sign `r`,

```text
{rho/(1+rho r)-rho}/sqrt(1-rho^2)
 ={-rho^2/(1-rho^2)}{(r-rho)/sqrt(1-rho^2)}.          (2.7)
```

This proves (0.2), including that no hidden non-parity component occurs:
the full conditional expectation in (2.5) depends on `Y_a` only through
`R_a`.

---

## 3. The innermost cochannel on the same synergy

Write

```text
C_j=product_(a=0)^2x_(a,j)                            (3.1)
```

for the parity of innermost slab `Z_j`.  R-180 gives, for target `0`,

```text
E[C_0|Z_1,Z_2]
 ={rho+rho^2(C_1+C_2)
    over 1+rho(C_1+C_2)+rho^2 C_1C_2}.            (3.2)
```

The denominator is `(1+rho C_1)(1+rho C_2)`.  Subtracting `rho`, dividing
by `sqrt(1-rho^2)`, and using, for a sign `c`,

```text
c/(1+rho c)=(c-rho)/(1-rho^2),                        (3.3)
```

gives

```text
E[h(Z_0)|Z_1,Z_2]
 =-rho^3/(1-rho^2)^(3/2) h(Z_1)h(Z_2).                (3.4)
```

Thus (0.3) holds.  Equivalently, the three column parities have moments

```text
E C_j=rho,
E C_iC_j=rho^2  (i!=j),
E C_0C_1C_2=0,                                        (3.5)
```

so their normalized centered top moment is
`-rho^3/(1-rho^2)^(3/2)`.  Since every pair of complete columns is an
independent `P_rho` pair, the conditional expectation in (3.4) has zero
one-factor projections; hence it is exactly the displayed pure tensor,
not merely one matrix coefficient.

The density is invariant under column permutations, so for arbitrary
target `t` the same formula holds, with the other two roles in their
prescribed tensor order:

```text
C_1^(t)h=tau tensor_(j!=t)h.                          (3.6)
```

---

## 4. Contradiction and conditional-channel audit

Choose any two distinct outer faces `a!=b` and any innermost target `t`.
Apply (1.11) to `h`.  By (0.2) and (3.6),

```text
C_1^(t)R_(ab)h=q tau (h tensor h),                    (4.1)

(R_(ab) tensor R_(ab))C_1^(t)h
   =q^2 tau (h tensor h).                             (4.2)
```

Therefore a second-level extension must satisfy

```text
tau q(1-q)=0.                                         (4.3)
```

For `rho!=0`,

```text
tau=-rho^3/(1-rho^2)^(3/2) !=0,
q=-rho^2/(1-rho^2) !=0,
q!=1.                                                 (4.4)
```

The last assertion is immediate: `q=1` would say
`-rho^2=1-rho^2`.  Hence (4.3) is impossible.  The only member of the
R-180 family compatible with the full second-outer-level face square is
`rho=0`.

The role and orientation checks are as follows.

1. `a,b` are outer faces inside `eta_2`; `t` is the distinguished
   innermost slab in the cochannel.  No outer/inner slab exchange is made.
2. `R_(ab)=J_a^*J_b` conditions face `b` on face `a`.  Reversing the
   faces replaces it by its adjoint, but here both act by the same real
   scalar `q` on `h`.
3. Both (1.7) and the reverse identity (1.8) are used.  First-level
   channel identities alone do not yield (1.11).
4. Only one fixed target `t` and one fixed pair `a!=b` are needed for the
   contradiction.  Symmetry verifies, rather than substitutes for, all
   other target-role equations.
5. All calculations occur in finite probability spaces with strictly
   positive densities.  There is no limiting, disintegration-continuity,
   or representative-mod-null issue.

## 5. Registry verdict

R-180 survives every first-level face test because those tests see only
the cell layer.  Its first parity synergy has two incompatible scalings:
one passage between different outer rows multiplies it by `q`, while its
two-child response multiplies both remote copies and therefore scales by
`q^2`.  The nonzero response coefficient `tau` exposes the mismatch at
the next outer level.

Thus the R-180 positive soft square is not an all-depth stress model.  The
next missing issue for the general hierarchy is whether an arbitrary
nonzero base defect necessarily generates a finite-dimensional synergy
vector with both a nonzero cochannel tensor coefficient and a cross-face
eigenvalue outside `{0,1}`.  R-181 proves this mechanism completely for
the explicit row/column parity sector, but does not assume it for a
general joining.
