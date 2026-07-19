# Hostile audit of R-815: hard response, equality, and the PID frontier

## 0. Verdict

**PASS / HARD SATURATION AND ATTAINMENT REMAIN OPEN.**  The frozen R-815
report, checker, and manifest have their advertised hashes.  The exact
noisy-PI top-channel norm, the countable-palette norm-one/nonattainment
example, scalar multiplicative-domain claim, packet chronology bound, and
conditional reduction of attained equality to R-487 are correct.

No primary repair is required.  A persistent marked current response gives
a positive lower bound on a top channel only after the R-791 typing; it
does not make that channel norm one.  Even norm one need not be attained.
If equality is separately attained, the resulting deterministic top factor
reaches the open mixing zero-entropy perfect-secret/PID frontier after the
licensed Pinsker localization.  R-815 does not call that frontier a
contradiction and proves neither gate.

---

## 1. What a positive response does and does not imply

The R-804 frozen mark yields

```text
||B_X||_2 >= delta/||m_0||_2,
```

and its convex identity is again only a lower bound.  R-810 writes the
current vector as

```text
B_X=P_0[Diag S_X^0+c_X].                            (1.1)
```

The same-fibre covariance `c_X` can carry the entire response even when
the crossed linear tensor is zero.  Thus (1.1) is not automatically one
normalized input `h` sent through a Markov top channel.

After the R-791 leaf typing, bounded inputs and a nonzero current norm give
only

```text
||Q P_top|| >= delta/(6*2^(r-1)B^2).               (1.2)
```

The right side is positive but has no parameter tending to one.  Equality
would require the separate conditional-variance information

```text
int Gamma_Q(h_n)->0,
Gamma_Q(h)=Q|h|^2-|Qh|^2,                          (1.3)
```

for normalized top inputs in the original chronology.  Positivity of
`Gamma_Q` gives no signed control of its centered contribution against the
frozen mark.  R-815 therefore correctly separates hard saturation from
norm attainment.

---

## 2. Exact noisy proper-independent channel

At one time, with `s` remote signs and `0<rho<1`, the law

```text
P(u,a_1,...,a_s)
 =2^(-(s+1))[1+rho u product_i a_i]                 (2.1)
```

has strictly positive atoms.  Summing out any role kills the only
interaction character, so every strict marginal is uniform product.
Taking the letters iid over time gives a Bernoulli, hence mixing, joining
whose strict *process-role* marginals are products.

Let `H_t=product_i A_(i,t)`.  Conditional on the complete source process,
the remote letters remain independent over times.  A remote Walsh character
is indexed by a finite choice of roles at finitely many times.  At any used
time its conditional expectation is

```text
1                    if no remote role is used,
rho U_t              if all s remote roles are used,
0                    for a nonempty proper role set.           (2.2)
```

Consequently, for a nonempty finite time set `K`,

```text
Q product_(t in K)H_t
 =rho^|K| product_(t in K)U_t.                    (2.3)
```

The surviving remote characters and their source images are orthogonal.
Every nonconstant singular multiplier has modulus at most `rho`, and the
value `rho` is attained by `H_0`.  Moreover `H_0` belongs to the full
Hoeffding top over the `s` whole remote processes.  Hence exactly

```text
||Q||_(L2_0->L2_0)=||Q P_top||=rho.                (2.4)
```

This is an operator-norm computation, not merely one lower-bound witness.
Since the centered restriction is a strict contraction, equality in the
conditional-variance identity is possible only for constants; therefore
`MD(Q)=C1`.

For the split `F=product_(i in I)A_i` and
`G=product_(i notin I)A_i`, where `I` is nonempty and proper,

```text
QF=QG=0,                  Q(FG)=rho U.             (2.5)
```

Thus the R-810 one-leaf quantities are exactly

```text
S^0=0,        c=B=rho U,
<U,B>=rho,   ||B||^2=rho^2,
Gamma_Q(H)=1-rho^2.                                 (2.6)
```

All functions in (2.6) have unit norm.  The example therefore has no
hidden normalization loss and proves that arbitrary positive current
covariance does not force hard equality.

---

## 3. Countable palette: norm one without attainment

Give every process role the compact alphabet `{+1,-1}^N`.  Independently
over palette coordinates `k`, use (2.1) with

```text
0<rho_k<1,                 sup_k rho_k=1,           (3.1)
```

and then take time letters iid.  Every finite cylinder is positive and
every strict role-process marginal is product.  A globally bounded density
relative to the infinite product is neither asserted nor needed.

The finite Walsh characters form a complete orthonormal basis.  A character
survives precisely when, for each palette/time pair it uses, it contains
all remote roles.  If its nonempty finite support is `E`, its singular
multiplier is

```text
m_E=product_((k,t) in E)rho_k <1.                  (3.2)
```

Killed characters have multiplier zero.  Single-coordinate top characters
`H_(k,t)` have multipliers `rho_k`, so

```text
||Q P_top||=sup_k rho_k=1.                         (3.3)
```

For any nonzero centered `g`, orthogonality gives the exact defect

```text
||g||^2-||Qg||^2
 =sum_(surviving E)[1-m_E^2]|g_hat(E)|^2
  +sum_(killed E)|g_hat(E)|^2.                     (3.4)
```

Every coefficient in (3.4) is nonnegative and every coefficient attached
to a nonconstant basis vector is strictly positive.  A nonzero centered
vector has at least one nonzero Walsh coefficient, so the total is strictly
positive.  Thus no nonzero top or centered equality vector exists.  Adding
the orthogonal constant component shows again that the multiplicative
domain is exactly `C1`.

The approximate modes `H_(k,0)` escape along an orthonormal sequence as
`rho_k->1`; they converge weakly to zero and have no norm-convergent
nonzero subsequence.  This is the precise noncompactness behind the failure
of norm attainment.

---

## 4. Attained equality and deterministic common data

For an invariant joining with product remote marginal, disintegrate over
the source and let `Qg=E(g(Y)|X)`.  The identity

```text
||g||_2^2-||Qg||_2^2
 =E|g(Y)-Qg(X)|^2                                  (4.1)
```

shows that an attained equality for a nonconstant `g` gives

```text
g(Y)=f(X),                 f=Qg,                    (4.2)
```

almost surely.  Applying (4.2) to all orbit translates generates a
standard equivariant common factor.  Bounded Borel functional calculus of
the common random variable gives the associated unital algebra; boundedness
of the original `g` is not required.

If every strict role marginal of the full joining is product, the source
is independent of every proper remote coalition.  Its common factor is
therefore independent of every such coalition while being measurable from
all remotes together.  Every centered bounded observable of the factor has
zero conditional expectation onto every proper remote face, hence lies in
the pure full Hoeffding top.  Pullback is unital and multiplicative, so this
is exactly an invariant nonzero multiplicative top subalgebra.

The conclusion uses *attained* equality.  The scalar statement
`||Q P_top||=1` supplies only approximate unit vectors and Section 3 shows
why no common random variable need follow.

---

## 5. Exact R-487 scope

Before entropy localization, hard parity on a Bernoulli group shift is a
mixing positive-entropy perfect secret.  Thus mixing, homogeneous role
marginals, and hard equality do not by themselves give a contradiction.

R-658/R-597 license a different order of operations for a least failed
mixing order: first pass the retained defect to the completed Pinsker
factor, and then choose all later finite coding/readers afresh there.  The
localized base is mixing and has entropy zero.  If the attained-equality
construction were reached while preserving this provenance, its common
factor would be mixing and zero entropy and its remote pullback would be a
perfect-secret multiplicative top algebra.

That is precisely the unrestricted problem catalogued in R-487.  R-487
derives the entropy bound, spectral consequences, and a cross-splicing
reduction to a binary/PID frontier after a finite-power change of base.  It
also excludes several strengthened Latin, finite-width, medial, compact-
group, or singular-spectrum sectors.  None of those extra structures has
been extracted from the present current packet.  The unrestricted mixing
zero-entropy perfect-secret/PID problem is recorded as open.

R-815 therefore makes the valid conditional reduction

```text
attained equality + preserved Pinsker provenance
 -> mixing zero-entropy perfect-secret top algebra
 -> R-487/PID frontier,                              (5.1)
```

and does **not** append "contradiction" to (5.1).

---

## 6. Packet chronology firewall

For the split functions in (2.5), shifted to possibly different times,

```text
Q(F o W^p)(G o W^q)
 =0              if p!=q,
 =rho U_p        if p=q.                            (6.1)
```

When `p=x` and `q=C-x`, at most one distinct packet leaf solves
`2x=C`.  Therefore an `N`-leaf normalized packet has current response
vector either zero or exactly one term of norm `rho/N`.  Even a unit mark
chosen after seeing that vector has scalar response at most

```text
rho/N.                                               (6.2)
```

A genuinely frozen mark cannot do better.  Thus the iid firewall cannot
realize a phase-persistent R-804 packet whose response stays bounded below
as `N->infinity`.

The same Bernoulli marginal is mixing of all orders, so its separated
scalar-power graph rows converge to product.  The invariant noisy and hard
parity joinings are not licensed separated graph clusters.  They refute
only the soft Markov/proper-face implications, not the Rokhlin theorem.

Literal one-generator origin, the fixed cofinal sequence, complement
pairing, frozen phase/mark, triangular graph chronology, and zero-entropy
provenance are exactly the extra tags that a proof of hard saturation and
attainment would still have to use.

---

## 7. Audit ledger

```text
primary report/checker/manifest hashes;                         PASS
positive noisy PI law and strict process faces;                 PASS
complete Walsh diagonalization of Q;                            PASS
exact top-channel norm rho;                                     PASS
R-810 covariance and defect constants;                          PASS
finite-rho scalar multiplicative domain;                        PASS
countable-palette norm one;                                     PASS
nonattainment and scalar multiplicative domain;                  PASS
attained equality -> equivariant perfect-secret factor;         PASS
pure-top multiplicative-algebra inheritance;                    PASS
Pinsker-first chronology and exact R-487 scope;                  PASS
packet midpoint count and rho/N bound;                          PASS
non-graph-counterexample scope;                                 PASS

G_current-hard-saturation;                                     OPEN
G_hard-mode-attainment;                                        OPEN
unrestricted R-487/PID perfect-secret frontier;                 OPEN
multiple mixing theorem;                                       OPEN
material flaw requiring primary repair;                        NONE.
```

## Frozen primary bundle

```text
r815_hard_response_equality_pid_frontier_attack.md
verify_r815_hard_response_equality_pid_frontier_attack.py
hard_response_equality_pid_frontier_r815.sha256
```
