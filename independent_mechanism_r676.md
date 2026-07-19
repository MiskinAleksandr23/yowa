# R-676 — Flat bow-ties of adjacent ordered cuts

Status: completed/frozen duplicate algebraic corollary, 2026-07-16.  No
proof of the Rokhlin implication is claimed.

The initial R-676 checkpoint used the prefix/suffix cut identity.  That is
not new.  R-252 already carries one defect through every interval cut,
R-593 simultaneously profiles all prefix/suffix cuts and records their
nesting and cross-Gram contraction, and R-670 audits compact cut-reader
hulls and matched diffuse profiles.  Sections 1--2 below state the prior-art
ledger precisely.  R-676's additional datum is narrowly scoped: after a
lossless balanced-sign extension, the adjacent-cut recursion has an explicit
*pointwise sign-algebra* packaging in which both sides of an interior role
recover the same fixed sign and form a flat `Z/2` bow-tie.  This is an exact
nonlinear compatibility, but it is a short algebraic consequence of R-593's
cut recursion once the readers are signs; it is not a new compactness or
decay mechanism.

## 1. Least failed order, arbitrary signs, and lossless fair signs

Let `T` be an invertible probability-preserving mixing transformation and
let `r>=3` be its least failed mixing order.  There are fixed real centered
bounded readers `f_0,...,f_(r-1)`, scaled so `|f_i|<=1`, and integer rows

```
n_m=(n_(m,0),...,n_(m,r-1)),
min_(i!=j)|n_(m,i)-n_(m,j)| -> infinity,
c_m=integral product_(i<r) U^(n_(m,i))f_i dmu -> rho!=0. (1.1)
```

All orders below `r` mix in the ordinary arbitrary-signed sense.  Pass to
one of the finitely many chronological subsequences and fix `sigma` with

```
s_(m,0)<...<s_(m,r-1),
s_(m,j)=n_(m,sigma(j)),
g_(m,j)=s_(m,j+1)-s_(m,j)->infinity.                    (1.2)
```

No original time is assumed positive.

The following fair-sign reduction is exact and preserves all ordinary
limits.  Adjoin `r` independent two-sided iid `Uniform[0,1]` tracks and let
`S` shift all tracks.  On the mixing extension

```
R=T times S
```

define, for track `i`,

```
epsilon_i(x,omega)=
  +1, omega_(i,0) <= (1+f_i(x))/2,
  -1, otherwise.                                       (1.3)
```

Then

```
E(epsilon_i | x)=f_i(x),     E epsilon_i=0,
```

and track independence gives, for every subset `J`, every signed tuple
`(a_i)_(i in J)`, and with no separation assumption,

```
integral product_(i in J) epsilon_i o R^(a_i) d(mu times P)
 =integral product_(i in J) f_i o T^(a_i) dmu.          (1.4)
```

Thus `R` is mixing, all orders below `r` still mix, and the same least bad
row has the same coefficient `c_m`.  This use of the Bernoulli extension is
only a lossless randomized rounding, not an entropy or certificate
argument.  From now on write `V` for the Koopman operator of `R` and relabel
the fair signs chronologically as `e_j=epsilon_(sigma(j))`.

## 2. Prior-art cut chain (not counted as R-676 progress)

For a cut after role `q`, the anchored prefix and suffix are

```
P_(m,q)=product_(j=0)^q V^(s_(m,j)-s_(m,q))e_j,
Q_(m,q)=product_(j=q+1)^(r-1)
        V^(s_(m,j)-s_(m,q+1))e_j.                       (2.1)
```

Stationarity and literal multiplication give

```
c_m=integral P_(m,q)V^(g_(m,q))Q_(m,q),                 (2.2)
P_(m,q+1)=e_(q+1)V^(-g_(m,q))P_(m,q),                  (2.3)
Q_(m,q-1)=e_q V^(g_(m,q))Q_(m,q).                      (2.4)
```

These identities, their unit norms, the all-cut parity stress, and their
simultaneous Gram consequences belong to R-252/R-593.  They are retained
only to type-check the new bow-tie.

There was one ambiguity in the early checkpoint's weak-limit claim.  With
the anchoring in (2.1), a bounded test `h` is multiplied into the endpoint
role at time zero; it does **not** create an extra separated site.  Hence

```
P_(m,q) -> 0 weakly for 1<=q<=r-2,
Q_(m,q) -> 0 weakly for 0<=q<=r-3.                      (2.5)
```

For example `integral h P_(m,q)` has exactly `q+1<=r-1` separated
clusters, the zero cluster carrying `h e_q`, and at least one other cluster
carrying a centered sign.  Lower-order mixing gives the ordinary limit
zero.  In contrast, an *escaping* test frame can add one site; R-593's
`U`-vanishing range is only block sizes `2,...,r-2`.  R-676 uses only the
explicitly anchored/escaping configurations proved below and does not
claim endpoint `U`-vanishing.

## 3. Narrow additional invariant: the interior flat bow-tie

Fix an interior chronological role

```
1<=k<=r-2.                                               (3.1)
```

Anchor at its scalar time `s_(m,k)` and form the four adjacent half-flags

```
A_(m,k)=product_(j<=k) V^(s_(m,j)-s_(m,k)) e_j,
B_(m,k)=product_(j< k) V^(s_(m,j)-s_(m,k)) e_j,
C_(m,k)=product_(j>=k) V^(s_(m,j)-s_(m,k)) e_j,
D_(m,k)=product_(j> k) V^(s_(m,j)-s_(m,k)) e_j.         (3.2)
```

Equivalently, `A=P_k`, `B=V^(-g_(k-1))P_(k-1)`, `C=Q_(k-1)`
reanchored at its first role, and `D=V^(g_k)Q_k`.  Since every `e_j` is a
sign, cancellation is pointwise and gives the simultaneous identities

```
A_(m,k) B_(m,k) = C_(m,k) D_(m,k) = e_k,               (3.3)
A_(m,k) D_(m,k) = B_(m,k) C_(m,k) = H_m,               (3.4)
A_(m,k) C_(m,k) = B_(m,k) D_(m,k) = H_(m,-k),          (3.5)
```

where

```
H_m       =product_(j<r)V^(s_(m,j)-s_(m,k))e_j,
H_(m,-k)  =product_(j!=k)V^(s_(m,j)-s_(m,k))e_j.       (3.6)
```

Thus the two adjacent prefix cuts and the two adjacent suffix cuts recover
the *same fixed reader* `e_k`; the two crossed matchings recover the full
row twice; and the uncrossed matching deletes precisely role `k`.  This is
the flat `Z/2` square (zero multiplicative curvature) attached to an
interior vertex of the unique interval-cut path.  It is nonlinear data not
contained in the Gram matrix alone.

Every one of the four flags is a unit sign and is weakly null in the stated
anchoring:

```
A_(m,k),B_(m,k),C_(m,k),D_(m,k) -> 0 weakly,            (3.7)
||A||_2=||B||_2=||C||_2=||D||_2=1.                     (3.8)
```

This is an ordinary all-`r` limit.  For `A`, a fixed bounded test merges
with role `k`, leaving `k` remote centered roles and at most `k+1<=r-1`
clusters.  For `B`, the test is a new zero cluster and the `k` roles are
remote, again at most `k+1<=r-1`.  The proofs for `C,D` use respectively
`r-k<=r-1` clusters.  Bounded tests are dense in `L2` and the flags have
unit norm.  This proves (3.7), including the endpoint values `k=1` and
`k=r-2`, without invoking order `r`.

Taking scalar products in (3.3)--(3.5) gives the exact/ordinary ledger

```
E(AB)=E(CD)=0,                                          (3.9)
E(AD)=E(BC)=c_m -> rho,                                 (3.10)
E(AC)=E(BD)=E H_(m,-k) -> 0.                            (3.11)
```

The last limit is the ordinary separated `(r-1)`-point limit.  Consequently
the Gram matrix of `(A,B,C,D)` converges to

```
G_rho = [[1,0,0,rho],
         [0,1,rho,0],
         [0,rho,1,0],
         [rho,0,0,1]],                                  (3.12)
```

whose eigenvalues are `1+rho,1+rho,1-rho,1-rho`; here `rho` is real after
the real-reader reduction.  Positivity yields only `|rho|<=1`.  The
nonlinear identities (3.3)--(3.5), not this already-compatible Gram bound,
are the extra origin datum isolated by this audit.  They should not be
counted as independent progress beyond the adjacent-cut recursion: their
value is that they expose, pointwise, exactly what any proposed decay theorem
would have to destroy.

For `r=3` there is one interior chronological role `k=1`, so the bow-tie is
still present: `B` and `D` are escaping singletons, while `A` and `C` are
anchored two-role blocks.  Each weak-limit proof uses exactly two clusters,
which is licensed by ordinary twofold mixing.

## 4. Stress tests

### 4.1 Abstract pure-top parity (passes the entire static bow-tie)

Let fair signs `X_0,...,X_(r-1)` have

```
P(X=x)=2^(-r)(1+rho product_i x_i),  |rho|<=1.          (4.1)
```

Every proper marginal is product and `E product_i X_i=rho`.  Define
`A,B,C,D` from the four products in (3.2), omitting translations.  Then
(3.3)--(3.12) hold exactly.  Hence neither flatness, pointwise role
recovery, nor positivity of the four-flag Gram matrix excludes the parity
secret.  What this model lacks is one fixed mixing `Z`-automorphism carrying
the same translated bow-tie at infinitely many separated scales.

### 4.2 Literal finite Bernoulli hard bow-tie (passes at one shape)

Fix one ordered integer shape `t_0<...<t_(r-1)` in a fair Bernoulli shift.
For roles `j<r-1` use `e_j(omega)=omega_0` and use the fixed cylinder

```
e_(r-1)(omega)=product_(j<r-1) omega_(t_j-t_(r-1)).     (4.2)
```

At the displayed literal powers, the full product is identically one and
every proper role product is a nonconstant Walsh character, so it has mean
zero.  All bow-tie identities are literal with `rho=1`.  This is an
all-orders-mixing transformation realizing the complete finite diagram.
Its last reader has radius `t_(r-1)-t_0`; it depends on the chosen shape.
For a fixed finite-radius catalogue and a genuinely escaping later row, the
translated Walsh supports become disjoint and the full moment is exactly
zero.  Thus finite diagram realizability does not supply persistent
one-reader provenance.

### 4.3 Literal primitive Markov source (flat but contracting)

For the stationary symmetric two-state chain with stay probability `p` in
`(0,1)`, `p!=0,1`, put `lambda=2p-1`.  For centered coordinate signs at
ordered distinct times `t_0<...<t_(r-1)`, transfer-matrix multiplication
gives

```
E product_(j<r) X_(t_j)
 =0,                                      r odd,
 =lambda^[(t_1-t_0)+(t_3-t_2)+...+
           (t_(r-1)-t_(r-2))],           r even.        (4.3)
```

The bow-tie identities (3.3)--(3.5) still hold pointwise.  Pairwise
separation makes (4.3) tend to zero.  More generally, fixed-radius readers
in any primitive finite-state Markov chain obey a uniform past/future
contraction across each adjacent gap, so the crossed coefficient in (3.10)
vanishes.  Qualitative mixing of an arbitrary source has no such uniform
half-line contraction.

## 5. What the bow-tie does and does not prove

The audit adds only a pointwise sign-algebra packaging to the prior cut
checkpoint: for every finite `r`, every arbitrary signed least-bad row, and
every interior role, it displays four norm-one weakly-null literal block
readers with two synchronized factorizations of a fixed sign and two
synchronized factorizations of the bad full row.  All limits in
(3.7)--(3.11) are ordinary `m->infinity` limits justified below order `r`.

It does not yield a contradiction.  Multiplication of two weakly-null unit
vectors can be fixed even in a Bernoulli shift (for example
`omega_0 omega_m` times `omega_m` equals `omega_0`).  The extra datum here is
the simultaneous left/right square with disjoint ordered role addresses,
but pure parity and the finite Bernoulli diagram show that every static and
finite-stage consequence is compatible.

A sufficient successor would be the following **ordered flat-square decay
lemma**:

> In one fixed mixing `Z`-system, a sequence of four sign block readers
> arising from pairwise-separated fixed roles in the exact arrangement
> (3.2), with all proper role laws product in the ordinary limit, cannot
> satisfy (3.3)--(3.5) while `lim E(AD)!=0`.

This statement is deliberately not asserted.  Universally quantified over
mixing automorphisms, finite `r`, fixed readers, and arbitrary signed
separated rows, it is **equivalent to the Rokhlin target in this
representation**.  It implies the target because (1.3)--(1.4) converts every
least-order failure losslessly into precisely such a flat square; the target
implies it because multiple mixing forces `E(AD)=c_m->0`.  Thus no
"possibly theorem-strength" intermediate remains.  The bow-tie is a
duplicate algebraic corollary of R-593/R-670 rather than a separate
mechanism-family entry.  R-676 records the explicit pointwise packaging and
its stresses, then freezes the branch; it does not supply the equivalent
decay theorem.

## 6. Quantifier and provenance audit

1. Chronological sorting uses one finite permutation subsequence.  All
   original positive and negative times are allowed.
2. The fair-sign extension (1.3)--(1.4) is fixed once for all rows and is
   mixing whenever `T` is mixing.  It preserves every subset correlation
   exactly, so no limiting interchange occurs.
3. The `r-2` interior-role bow-ties are finite in number and hold
   simultaneously before taking any limit.  For `r=3` there is exactly one.
4. Every weak limit in (3.7) is tested after the explicit anchoring in
   (3.2); it uses at most `r-1` separated clusters.  No assertion of full
   frame-uniform `U`-vanishing is made at an `(r-1)`-role endpoint.
5. Equation (3.11) is the one ordinary lower-order limit of the fixed
   `(r-1)` readers obtained by deleting role `k`.
6. The abstract parity law and the fixed-shape Bernoulli realization are
   stresses, not counterexamples.  Persistent fixed-reader realization
   along one escaping row remains exactly the unresolved provenance issue.
