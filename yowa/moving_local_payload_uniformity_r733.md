# R-733: uniform decay for moving cell-local payloads

## 0. Verdict

The word ``fixed'' in the R-478/R-506/R-516 endpoint can be weakened in a
useful, but sharply limited, way.  The collision and complete-injective
estimates are uniform over a payload which changes with the hierarchy depth,
provided that the payload remains in one bounded finite-complexity cell-local
class.

More precisely, fix the arity `r>=5`, the literal ordered hierarchy
`(eta_d)`, and numbers `K,B<infinity`.  At every depth and in every role let
the symmetric pure two-cell payload be a sum of at most `K` terms

```text
xi_(i,d)(x,y)
 =sum_(a=1)^K c_(i,d,a)
   [f_(i,d,a)(x)g_(i,d,a)(y)
    +g_(i,d,a)(x)f_(i,d,a)(y)]/2,                  (0.1)
```

where all one-cell factors are centered and bounded, and

```text
sum_a |c_(i,d,a)|<=B,
||f_(i,d,a)||_infinity,||g_(i,d,a)||_infinity<=B.   (0.2)
```

The number of terms may be smaller than `K`, the factors and coefficients
may depend arbitrarily on `d`, and the target role may also depend on `d`.
Then the physical pair aggregate, split by the number `v` of distinct
source addresses, satisfies uniformly over this class

```text
sum_(2<=v<2r)|D_(d,v)(xi_(0,d),...,xi_(r-1,d))|
       ->0,                                         (0.3)

D_d^inj(xi_(0,d),...,xi_(r-1,d))->0.               (0.4)
```

The proof gives an envelope of the form

```text
|collision part| <=C_(r,K,B) r^(-d/2),

|D_d^inj|<=C'_(r,K,B)sqrt(d+1)exp(-kappa_r d),      (0.5)
```

after enlarging the constants to cover the finitely many incidence and
polarization types.  Here `kappa_r>0` is exactly the R-516 exponent.

Thus Route A in R-729 does **not** need a depth-independent choice of the
actual one-cell functions.  It is enough to localize a positive response in
a uniformly bounded finite-rank cell-local class.  The still-open statement
is the following weaker one:

> Starting from the R-445 role-top response, force positive mass into pair
> payloads whose centered cell-projective rank and factor `L-infinity`
> bounds are independent of depth.

This is a real reduction of the localization target.  It is not the missing
localization theorem.  The conclusion does not cover payloads of growing
rank, unbounded projective variation, arbitrary entangled depth-dependent
tests, or functions chosen while a currently active row parameter is still
moving.  Those are precisely the escape regimes used by R-704 and the
majority/diffuse stresses.

---

## 1. The payload class and physical coefficient

Put

```text
W_d=[r]^d,              N_d=r^d,
O=[r] times {0,1}.                                  (1.1)
```

For one elementary choice of the summands in (0.1), attach a centered
bounded one-cell function `h_x` to every occurrence `x in O`.  The
chronological coefficient at an injective occurrence map

```text
phi:O hookrightarrow W_d                             (1.2)
```

is

```text
Gamma_d(phi;h)
 =int_(eta_d) product_(x in O) J_(phi(x))h_x.        (1.3)
```

The orientation symmetrization in (0.1) makes the physical role pair
independent of the arbitrary order chosen on its two source cells.  The
complete physical aggregate is the normalized finite sum

```text
D_d(h)=N_d^(-r) sum_(phi injective)Gamma_d(phi;h).  (1.4)
```

There are at most `(2K)^r` elementary orientation/summand choices in the
multilinear expansion of (1.4).  The sum of the absolute values of their
scalar coefficients is bounded by a constant depending only on `r,K,B`.
It is therefore enough to prove a uniform estimate for (1.3) when

```text
max_(x in O)||h_x||_infinity<=B.                    (1.5)
```

No compactness of the set of functions in (1.5) is asserted or needed.

### 1.1 Pair synthesis remains isometric

Let `xi in L2(mu^2)` be symmetric and pure in the two-cell Hoeffding
sector:

```text
E(xi|x)=E(xi|y)=0.                                  (1.6)
```

For an unordered edge `e={u,v}` let `K_e xi` be its persistent copy in
cells `u,v`.  If `e!=e'`, their union has at most four cells.  Since
`r>=5`, that proper persistent cell family has product law.  If the edges
are disjoint, the inner product factors into two zero means; if they meet,
integrating a cell appearing in only one edge gives zero by (1.6).  Hence

```text
<K_e xi,K_(e')xi>=0             (e!=e'),
||K_e xi||_2=||xi||_2.                              (1.7)
```

Thus the pair synthesis used in R-457/R-506/R-516 is an isometry for every
depthwise choice of `xi`; it does not require one vector to be fixed as
`d` varies.  Role-dependent normalized payloads merely compress the one
physical cochannel by role-dependent isometries and therefore still give a
contraction and the same Hilbert--Schmidt budget.

---

## 2. Uniformity of the collision estimate R-478

R-478 does not use pointwise convergence uniformly in a moving function.
It first upgrades the already proved moment range through degree `2r-1` by
multilinear uniform boundedness.  In its notation, for every `k<=2r-1`,

```text
sup_d |int_(eta_d) product_(j=1)^k A_d q_j|
 <=C_(r,k) product_j||q_j||_infinity               (2.1)
```

for arbitrary centered `q_j`.  Its canonical injective statistic therefore
obeys

```text
|U_(d,k)(q_1,...,q_k)|
 <=C'_(r,k)product_j||q_j||_infinity,               (2.2)
```

uniformly in `d` and in the functions.  R-478 explicitly uses (2.1) for
line functions which move with an outer row parameter; a depthwise moving
choice satisfying (1.5) is weaker than that licensed use.

For a fixed source-incidence pattern with `v<2r`, R-478 gives the three
possible normalized powers

```text
N_d^(v/2-r),
N_d^((v+1)/2-r) with v<=r+1,
N_d^(2-r).                                           (2.3)
```

All exponents are at most `-1/2` for `r>=5`.  There are only finitely many
incidence patterns at fixed `r`.  Inserting (1.5) in (2.2), then expanding
the at most `(2K)^r` elementary payload choices, proves (0.3) with the first
envelope in (0.5).  Nothing in this step requires the factors selected at
depth `d+1` to equal those selected at depth `d`.

The boundedness hypothesis is essential here.  Banach--Steinhaus gives a
bound on the `L-infinity` multilinear forms, not a uniform estimate on the
unit ball of an arbitrary depth-dependent entangled `L2` pair space.

---

## 3. Uniformity of the R-506 early-separation estimate

The support theorem behind R-506 is also function-uniform in the precise
sense needed here.

At one adjacent pair of hierarchy axes, R-506 Proposition 1.1 is stated for
arbitrary bounded centered functions `f_1,...,f_t`, `t<r`, and gives the
exact projection

```text
J_a^* product_(x=1)^t J_((b_x,u_x))f_x
 =1_(b_1=...=b_t=a) product_(x=1)^t J_(u_x)f_x.     (3.1)
```

For every fixed completed depth, all still outer translates are frozen
payloads when (3.1) is applied.  The identity extends by density to every
bounded choice and has no quantitative constant depending on the choice.
It is not being applied to a function which changes with the row index
currently tending to infinity.

Consequently the R-506 four-state support automaton and its alphabet bound

```text
|S_(d,ell)|<=C_(r,ell)(d+1)(r+L_r)^(d-ell)          (3.2)
```

are identical for every occurrence family satisfying (1.5).  The pair
cochannel Hilbert--Schmidt estimate is contractive by (1.7), so its
Cauchy--Schwarz bound acquires only the factor

```text
product_(x in O)||h_x||_2<=B^(2r).                  (3.3)
```

The first-separation estimate R-506 (5.7) is therefore uniform over the
class (1.5); its constant can be chosen as a function of `r,B` and the
finitely many suffix partitions, not of `d` or of the actual functions.

---

## 4. Uniformity of the R-516 late-separation estimate

The late estimate is even more directly uniform.  R-516 pairs one already
completed physical cochannel contraction with a deterministic occurrence
mask.  For a suffix partition `pi` and first-separation length `ell`,

```text
||W_(F_(d,ell,pi))||_(S_1)
 <=r |pi|! r^(-(ell-1)/2).                          (4.1)
```

The right side contains no payload.  The target role can be chosen from
the finite physical role set separately for each `pi`; it never depends on
the digit map or on depth.  Compressing by the depthwise pair isometries
from (1.7) and applying trace duality gives

```text
|D_(d,ell,pi)(h)|
 <=2^(r/2)r |pi|! B^(2r)r^(-(ell-1)/2).             (4.2)
```

Combine the uniform R-506 early estimate of Section 3 with (4.2), sum the
fixed Bell number of suffix partitions, and choose the same balancing
parameter as R-516:

```text
theta_r=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.         (4.3)
```

This gives

```text
|D_d^inj(h)|
 <=C_(r,B)sqrt(d+1)exp(-kappa_r d)                  (4.4)
```

uniformly over (1.5).  Multilinear expansion of (0.1) proves (0.4)--(0.5).
Because every target/cut set used by the endpoint is finite and all bounds
are uniform in its members, that finite state may also vary with depth.

---

## 5. Consequence for the origin bridge

The corrected sufficient Route A is:

```text
nonzero R-445 role-top response
 -> positive response in a uniformly bounded finite-complexity
    centered cell-local pair class
 -> zero collision and injective aggregate by R-478/R-506/R-516
 -> contradiction.                                  (5.1)
```

The one-cell factors in the class may move with depth.  Therefore a proof
of the first arrow does not need compactness strong enough to select one
fixed Walsh atom.  It needs only a uniform bound on local tensor rank and
on the sum of bounded factor norms.

This removes one unnecessary compactness demand from R-719/R-729, but does
not supply the first arrow.  R-445 controls the full role-Hoeffding sector,
not cell degree or projective rank.  The majority tower R-704 has precisely
growing local support/rank, and the bent-character stress R-728 has
diverging projective mass.  Neither is covered by (0.1)--(0.2).

The natural next dichotomy is now sharper:

```text
bounded cell-projective complexity  -> Route A contradiction;
unbounded complexity                -> seek a normalized coherent
                                       projective exposure (Route B).  (5.2)
```

The second arrow in (5.2) remains open: divergence of projective mass by
itself gives concentration in the wrong direction for the strict R-720
ratio.

---

## 6. Firewalls

1. **No active moving-row substitution.**  A payload may depend on the
   completed depth `d`; it may not depend on the row parameter whose limit
   is currently being used inside that depth.  The latter would require a
   uniform mixing rate and is not licensed.
2. **No growing rank.**  `K` and the coefficient `ell1` bound in (0.2) are
   fixed before `d` moves.  Allowing them to grow can cancel either decay
   envelope.
3. **No `L2`-only extension.**  R-478's uniform-boundedness step is on
   bounded functions.  An arbitrary unit vector in a growing pair Hilbert
   space is outside the theorem.
4. **No general entangled kernel.**  A symmetric pure pair function is
   harmless for the synthesis isometry, but R-506's occurrence support
   zeros require a bounded finite/projectively summable expansion into
   one-cell factors.  Hilbert tensor rank alone is not substituted for that
   expansion.
5. **No lower frame.**  Equations (0.3)--(0.5) are upper estimates.  They do
   not show that the R-445 response has any projection into the controlled
   class.
6. **No full multiple-mixing claim.**  The classical origin bridge remains
   open.  This report only weakens the sufficient localization hypothesis.

## 7. Status

The uniformity extension follows from the already certified operator-norm
form of R-478, the arbitrary-bounded-function support identities of R-506,
and the payload-free trace-norm masks of R-516.  Subject to independent
audit, Route A should henceforth be stated with **uniformly bounded
cell-projective complexity**, not with a literally fixed dictionary of
one-cell functions.

