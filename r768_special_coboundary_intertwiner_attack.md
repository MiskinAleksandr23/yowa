# R-768A: special side-coboundary intertwiner attack

## 0. Verdict

The special form of the R-767A leaf color,

```text
d_(L,R)=U^[L]f-U^[R]f,                              (0.1)
```

does not by itself make the synchronized root-cycle coefficient decay.
It gives an exact conjugacy coboundary for the leaf-weighted intertwiner,
but that identity is a difference of two **synchronized diagonals**, not a
compact commutator estimate.

Let

```text
K_f=P_0 M_f V_kappa P_top,
calR=U_0^[tensor(r-1)].                              (0.2)
```

Diagonal invariance of `kappa` gives
`V_kappa calR^t=U_0^tV_kappa`.  Multiplication covariance then yields

```text
K_(d_(L,R))
 =U_0^L K_f calR^(-L)-U_0^R K_f calR^(-R).         (0.3)
```

For the actual weakly-null vectors `x_n,h_n` of R-767A,

```text
<x_n,K_(d_(L,R))h_n>
 =B_n(L)-B_n(R),

B_n(t)=<U_0^(-t)x_n,K_f calR^(-t)h_n>.             (0.4)
```

Ordinary mixing controls (0.3) on fixed vectors.  It gives no control on
the two moving diagonals in (0.4).  A positive proper-product parity joining
of a Bernoulli shift gives an exact value one for the left side, with the
special coboundary (0.1) and both vector sequences weakly null.  That joining
is not a separated graph cluster of the Bernoulli shift, so the calculation
is a functional-analytic stress, not a Rokhlin counterexample.

The original nested order does not repair the problem.  At one adjacent
swap, `L=a_j` and `R=b_(j+1)` are frozen while the active root-cycle sequence
moves.  Taking an outer `L` or `R` limit while holding `x_n,h_n` fixed would
exchange the very moving-test limits under attack.  Across successive swaps
the coboundaries have endpoints `(a_j,b_(j+1))`; they do not form a common
telescoping chain, and their polynomial response multipliers differ.

The exact remaining input can be written without asking for compactness:

### `G_conjugacy-diagonal-stability`

For every actual literal graph cluster and every response-weighted
root-cycle sequence furnished by R-767A,

```text
B_n(L)-B_n(R)->0                                    (0.5)
```

in the licensed nested outer-index order.

This is equivalent to decay of the special corner-defect coefficient; it is
not currently derived from mixing, graph convergence, or the intertwining
identity.  R-766B's graph-tracking lemma shows that a nonzero value in (0.5)
can still be followed by a diagonal of the original literal graph moments.

The final ledger is

```text
special leaf color U^L f-U^R f
 -> conjugacy difference (0.3)--(0.4);                       PROVED

fixed-vector outer L,R limits
 -> weak cancellation;                                      PROVED

moving root-cycle diagonal
 -> same cancellation;                                      FALSE from
                                                   intertwining/mixing alone

parity proper-product stress
 -> synchronized special-coboundary coefficient one;        PROVED,
                                                   non-graph for Bernoulli

literal one-T graph provenance
 -> G_conjugacy-diagonal-stability;                           OPEN

compactness of K_f or K_d
 -> desired decay without productness;                       NO, R766B

hard-atom previsible transfer at one fixed depth and every
prescribed finite witness swap-order family;                 CLOSED R-767.
```

No positive graph-origin counterexample and no multiple-mixing theorem is
claimed.

---

## 1. Exact covariance calculation

For the Koopman convention in use,

```text
M_(U^[t]f)=U_0^t M_f U_0^(-t).                    (1.1)
```

The centered projection `P_0` commutes with `U_0`, the remote top projection
`P_top` commutes with `calR`, and diagonal invariance gives

```text
U_0^(-t)V_kappa=V_kappa calR^(-t).                 (1.2)
```

Therefore

```text
P_0M_(U^[t]f)V_kappa P_top
 =U_0^t P_0M_fV_kappa P_top calR^(-t)
 =U_0^tK_fcalR^(-t).                               (1.3)
```

Subtracting (1.3) at `t=L,R` proves (0.3); taking a Hilbert pairing proves
(0.4).  Conjugated or oppositely oriented response arms replace `f` by its
transported conjugate and possibly reverse the overall sign.  The
conjugacy-difference structure is unchanged.

For fixed centered `x` and fixed `h`, with `f` bounded, mixing gives

```text
<x,P_0M_(U^[t]f)V_kappa P_top h>
 ->(int f dmu)<x,V_kappa P_top h>.                    (1.4)
```

One proves (1.4) first for bounded `x,V_kappa h` and then truncates their
`L2` product.  Consequently the two terms have the same limit when both
`L,R` escape against fixed vectors, so their difference is zero; if `f` is
centered, each term separately tends to zero.  Thus (0.3) is WOT-small when
the outer shifts move against fixed vectors.

The actual vectors are not fixed.  Formula (0.4) shifts `x_n` and `h_n`
by exactly the same outer parameter used to conjugate `K_f`.  Weak
convergence is invariant under each fixed unitary, not uniformly under this
moving synchronized conjugacy.

---

## 2. Exact parity stress for the special coboundary

Let `T` be the fair Bernoulli shift on `X={-1,1}^Z`, and for finite
`A subset Z` put

```text
chi_A(x)=product_(k in A)x_k.                       (2.1)
```

Let `kappa_par` be the `r`-fold parity joining: choose
`z_1,...,z_(r-1)` independently and set, coordinatewise,

```text
z_0=product_(a=1)^(r-1)z_a.                        (2.2)
```

It is positive, diagonally invariant, and every proper marginal is product.
Its conditional operator satisfies

```text
V_(kappa_par)(tensor_(a=1)^(r-1)chi_A)=chi_A.       (2.3)
```

Choose distinct fixed integers `L,R`, let `q_n` escape both, and set

```text
f=chi_{0},
d=U^[L]f-U^[R]f=chi_{L}-chi_{R},
x_n=chi_{q_n},
h_n=tensor_(a=1)^(r-1)chi_{ {L,q_n} }.             (2.4)
```

The Walsh characters `x_n` are weakly null.  So are
`chi_{ {L,q_n} }` and their remote tensors.  Equations (2.3)--(2.4) give

```text
M_dV_(kappa_par)h_n
 =(chi_L-chi_R)chi_{ {L,q_n} }
 =chi_{q_n}-chi_{ {R,L,q_n} }.                     (2.5)
```

Both terms in (2.5) are centered, so `P_0` changes nothing, and Walsh
orthogonality gives

```text
<x_n,P_0M_dV_(kappa_par)P_top h_n>=1.              (2.6)
```

This stress uses exactly one special difference, one fixed leaf color, and
the same intertwiner covariance as (0.3).  Hence neither the coboundary
identity nor weak nullness on both sides proves (0.5).

Because the Bernoulli shift mixes of all orders, its nonproduct parity
joining cannot be an off-diagonal separated graph cluster.  Equation (2.6)
leaves literal graph provenance as the essential possible source of decay.

---

## 3. Why the outer hierarchy does not telescope automatically

For the adjacent exchange `b_j <-> a_(j+1)`, the exact side factor is

```text
P(a_j)-P(b_(j+1)).                                  (3.1)
```

At the next exchange it is

```text
P(a_(j+1))-P(b_(j+2)),                              (3.2)
```

not the negative of (3.1).  The intermediate endpoints are different
replica parameters, and each factor is multiplied by a different
divided-difference response polynomial and a different marked cycle tail.
Summing adjacent-swap identities of course telescopes the *total response*
from the grouped endpoint to the interleaved endpoint, but it does not
cancel the individual error terms.

Nor may one first send `L` and `R` outward in (1.4).  The nested construction
chooses the graph row and the root-cycle payloads through those same frozen
outer histories.  Holding them fixed while moving `L,R` replaces the actual
diagonal (0.4) by a decoupled table.  This is the same fixed-test/moving-test
quantifier loss as R-766B's finite-cylinder stress.

An actual repair would have to prove one of the following origin-sensitive
statements:

1. uniform graph convergence on the conjugacy orbit occurring in (0.4);
2. diagonal stability (0.5) for the response-weighted sum only;
3. a physical cancellation coupling the `L` and `R` graph histories before
   either cluster limit is taken.

None is registered.  The second is the narrowest scalar target.

---

## 4. Scope

R-768A rules out a shortcut, not the desired graph theorem.  The parity
stress is a legal positive/proper-marginal intertwiner model but lacks the
one-T graph tag.  Conversely, R-766B shows that literal graph convergence
can be tracked after the moving test, but lower-order mixing does not control
the resulting diagonal.

Even `G_conjugacy-diagonal-stability` would settle only the finite surrogate
corner sector (and, through the unified R-767A normal form, its reverse-HA
analogue if proved at that scope).  The hard R-749 boundary transfer is
already **CLOSED** by R-767 for one freely chosen fixed-depth label and every
prescribed finite witness swap-order family.  The frozen package is

```text
r767_adaptive_quantizer_chronology_attack.md
  ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80
verify_r767_adaptive_quantizer_chronology_attack.py
  d6c3a9d6f79792b19ea8c5c60db12ff539679a62973d1395bd5cbc1f8379589a
adaptive_quantizer_chronology_attack_r767.sha256
  72d6d8e321ad7dbd2561b4564723d5a8c9f1ec112847e167e264e49f5cdacf48
```

No uniform whole-table boundary theorem is asserted.  Simultaneous
legality beyond the prescribed finite witness family, row release, and the
terminal contradiction remain separate.
