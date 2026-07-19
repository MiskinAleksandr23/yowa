# R-919: distinct sign readers still collapse under exact enlarged-root replicas

## 0. Verdict

**THE SINGLE-READER RECTANGLE OF R-915 HAS AN EXACT TWO-READER
REPLACEMENT / ITS DEFECT IS NOT UNCONTROLLED: FOR
`E_d(s)=F_s G_(s+d)` IT IS EXACTLY `J_(s+p)J_(s+q)`, WHERE
`J_t=F_tG_t` / THEREFORE, IF THE COMPLETE `S` AND `J` PROCESSES ARE IN
THE CONDITIONING ROOT AND THE COMPLETE PACKET-NOISE ROWS ARE
CONDITIONALLY IID ON THE ORIGINAL WEAKLY MIXING SYSTEM, THE R-915
COLLAPSE STILL APPLIES / EVERY REPLICA RATIO HAS ALL PACKET GAPS AS
PERIODS, WEAK MIXING MAKES THE RATIO CONSTANT, AND CONDITIONAL IID FORCES
THE PACKET LAW TO BE A POINT MASS, SO `theta=1` / THIS DOES NOT CLOSE
`G_2`: CONDITIONAL IID OVER A SMALLER ROOT CANNOT BE SILENTLY PRESERVED
AFTER ADJOINING `J`, AND R-883 PROVIDES ONLY ABSTRACT FIXED-CYLINDER
RELATIVE REPLICAS, NOT AN ORIGINAL-SYSTEM FULL-PROCESS REPLICA LAW ON THE
MOVING CYCLE-COMPLETING COORDINATES.**

The algebraic obstruction in R-915 was stated for one sign field at both
ends of every edge.  The active triple packet has two fixed centered
readers.  For sign readers this apparent mismatch can be removed exactly.
The rectangle leaves a two-site factor, but that factor is a fixed process
and can be placed in the root.

The resulting theorem is deliberately conditional.  It identifies the
precise strengthened replica statement which would finish the sign model;
it does not derive that statement from the strict packet tail.  No proof of
`G_2`, triple mixing, higher-order mixing, or a counterexample is claimed.

---

## 1. The exact distinct-reader rectangle

Let `(Omega,mu,T)` be an invertible probability-preserving system.  For a
reader `A`, write `A_t=A o T^t`.  Let `F,G:Omega->{-1,1}` be two fixed sign
readers and put

```text
E_d(s)=F_s G_(s+d),                  J_t=F_t G_t.          (1.1)
```

For arbitrary signed integers `p,q,s`, direct cancellation gives

```text
E_p(s) E_p(s+q) E_q(s) E_q(s+p)
 =J_(s+p) J_(s+q).                                      (1.2)
```

Indeed, the left side is

```text
[F_s G_(s+p)] [F_(s+q) G_(s+p+q)]
[F_s G_(s+q)] [F_(s+p) G_(s+p+q)].                      (1.3)
```

The factors at `s` and `s+p+q` square to one, while the two remaining
vertices are precisely `J_(s+q)` and `J_(s+p)`.  When `F=G`, `J=1` and
(1.2) reduces to the R-915 rectangle.

Choose endpoint pairs `(a_j,b_j)` and nonzero signed gaps

```text
d_j=b_j-a_j.                                             (1.4)
```

Define the literal packet rows

```text
H_j(t)=F_(a_j+t) G_(b_j+t)=E_(d_j)(a_j+t).              (1.5)
```

In (1.2), take

```text
p=d_i,        q=d_j,        s=a_i+u.                     (1.6)
```

Since `b_i=a_i+d_i`, the exact reindexed identity is

```text
H_i(u) H_i(u+d_j)
H_j(u+a_i-a_j) H_j(u+a_i-a_j+d_i)
 =J_(b_i+u) J_(a_i+u+d_j).                               (1.7)
```

No ordering, positivity, or separation was used.  In particular, (1.7)
is valid for negative anchors and negative gaps.  Notice also that the
second factor on the right is generally **not** `J_(b_j+u)`; retaining
`a_i+u+d_j` is the important reindexing audit.

---

## 2. Exact conditional-iid collapse with the enlarged root

Assume now that `T` is weakly mixing.  Let `S` be another sign reader and
write

```text
H_j(t)=S_t B_j(t),        B_j(t)=S_t H_j(t).             (2.1)
```

Let `mathcal R` be a sigma-field containing the complete fixed processes

```text
sigma(S_t,J_t:t in Z) subset mathcal R.                  (2.2)
```

Assume that, conditional on `mathcal R`, the **complete processes**

```text
B_1=(B_1(t))_(t in Z), B_2, ...                           (2.3)
```

are independent and identically distributed.  Thus functions of two
distinct complete rows are conditionally independent even when they use
different internal time coordinates.  It is enough to assume the
corresponding pairwise statement plus equality of the complete-process
conditional kernels.

### Theorem 2.1 (distinct-reader exact replica collapse)

Under (1.4)--(2.3), the conditional one-site law of every `B_j(0)` is a
point mass almost surely.  More strongly, all complete rows `B_j` agree
almost surely.  Hence for every distinct `i,j`,

```text
E[H_i(0)H_j(0) | mathcal R]=1,
E[H_i(0)H_j(0)]=1.                                      (2.4)
```

Consequently a normalized strict packet Gram parameter
`0<theta<1` is impossible under these exact hypotheses.

### Proof

Fix distinct row labels `i != j` and an integer `u`, and abbreviate

```text
v=u+a_i-a_j,
A_i=B_i(u)B_i(u+d_j),
C_j=B_j(v)B_j(v+d_i).                                   (2.5)
```

Substituting (2.1) into (1.7) gives

```text
A_i C_j=D_(i,j,u),                                       (2.6)
```

where

```text
D_(i,j,u)
 =J_(b_i+u)J_(a_i+u+d_j)
  S_u S_(u+d_j)S_v S_(v+d_i).                           (2.7)
```

By (2.2), `D_(i,j,u)` is an `mathcal R`-measurable sign.  Conditional on
`mathcal R`, `A_i` and `C_j` are independent because they are functions
of distinct complete rows.  Therefore

```text
1
 =|E[D_(i,j,u) A_i C_j | mathcal R]|
 =|E[A_i|mathcal R]| |E[C_j|mathcal R]|.                (2.8)
```

Both factors are at most one.  Equality forces both conditional sign laws
to be point masses.  This step uses `i != j`; conditional independence is
not being applied to two increments of one row.

Fix a listed gap `d_j`, a time `u`, and choose any helper row `i != j`.
The first increment in (2.5) has a point-mass conditional law.  Equality
of the complete-process conditional kernels transfers that same law to
every row `q`.  Thus there is an `mathcal R`-measurable sign
`kappa_(j,u)` such that, simultaneously for the countable family of
indices and times,

```text
B_q(u)B_q(u+d_j)=kappa_(j,u)             for every q.    (2.9)
```

For two distinct replicas `q,r`, define the original-system reader

```text
R_u=B_q(u)B_r(u)=R_0 o T^u.                              (2.10)
```

Multiplying (2.9) for `q` and `r` yields

```text
R_u R_(u+d_j)=kappa_(j,u)^2=1,
R_(u+d_j)=R_u.                                           (2.11)
```

Thus every `d_j` is a pathwise period of the fixed ratio process.  If

```text
g=gcd(|d_1|,|d_2|,...),                                  (2.12)
```

then a finite prefix already has gcd `g`; Bezout propagation in both
directions gives `R_(u+g)=R_u`.  In fact, any one nonzero `d_j` already
suffices for the next step.

Because `B_q,B_r` are readers on the original system, (2.11) makes `R_0`
invariant under a nonzero power of `T`.  Every nonzero power of a weakly
mixing transformation is ergodic, so

```text
R_0=c                         almost surely             (2.13)
```

for a deterministic sign `c`.

Let

```text
p=P[B_q(0)=1 | mathcal R].                               (2.14)
```

Conditional iid gives

```text
P[B_q(0) != B_r(0) | mathcal R]=2p(1-p)<=1/2.            (2.15)
```

The choice `c=-1` would make the left side one and is impossible.  Hence
`c=1`; then (2.15) is zero, so `p` is zero or one almost surely.  The same
argument at every integer time, followed by a countable intersection,
makes each complete conditional row a point mass and all rows equal.
Finally `H_j=S B_j` and `S^2=1`, which proves (2.4).  `square`

The proof also works if the `H_j` themselves, rather than the `B_j`, are
conditionally iid over a root containing `J`: take `S=1`.  Conversely,
multiplication by the common root-measurable process `S` preserves
conditional iid, so the two formulations are equivalent here.

---

## 3. Why adjoining `J` is a real hypothesis

Conditional independence is not monotone under enlargement of the
conditioning sigma-field.  A two-bit example is decisive.  Let `U,V` be
independent fair signs, take the initial root to be trivial, and put

```text
B_1=U,          B_2=V,          J=UV.                    (3.1)
```

Then `B_1,B_2` are iid over the initial root.  Conditional on `J=1` they
are equal, and conditional on `J=-1` they are opposite.  They are not
conditionally independent over `sigma(J)`.

Therefore the following inference is invalid:

```text
rows iid over sigma(S)
        => rows iid over sigma(S_t,J_t:t in Z).          (3.2)
```

Theorem 2.1 assumes the right-hand side directly.  Merely observing that
the rectangle defect is measurable after enlarging the root does not
license the factorization in (2.8).

There are two safe situations.

1. The replica theorem is proved from the outset over a root which already
   contains the complete `S` and `J` processes.
2. One separately proves conditional independence is retained after the
   enlargement, for example because `J` is measurable with respect to the
   old root.

Neither statement follows from conditional iid over a smaller root alone.

---

## 4. Quantitative shadow and its quantifiers

The exact conditional-product step is stable.  Work fibrewise over
`mathcal R`.  Let `Q` be the conditional law of two signs `(A,C)`, assume
`Q` is supported on `AC=D` for a root-measurable sign `D`, and let `P` be
the product of the two `Q` marginals.  If

```text
TV(Q,P)<=delta<=1/2                                      (4.1)
```

almost surely, then the event `AC!=D` has `P`-probability at most `delta`.
Consequently

```text
D E_P[A]E_P[C]>=1-2delta,
|E_P[A]|>=1-2delta,       |E_P[C]|>=1-2delta.            (4.2)
```

For two conditional iid copies `A,A'` of the first increment law,

```text
P[A!=A' | mathcal R]
 =(1-E[A|mathcal R]^2)/2
 <=2delta-2delta^2
 <=2delta.                                               (4.3)
```

Applied to (2.5)--(2.7), this says that approximate product structure on
the **cycle-completed conditional law** makes the fixed replica ratio
approximately `d_j`-periodic.  The convention in (4.1) is fibrewise.  An
averaged conditional-TV hypothesis gives the integrated version of
(4.2)--(4.3), not a pointwise conclusion.

This finite estimate is not the missing theorem.  To collapse a fixed
ratio by qualitative mixing, one needs errors tending to zero on
cycle-completed diagrams while the gaps escape, with the two replica
readers frozen before the mixing limit.  If the replicas themselves move
with the gap, qualitative mixing has no uniform rate.  If one propagates
approximate periods through a Bezout word, the error also accumulates with
the word length.  None of these uniformities follows from a fixed-window
conditional replica limit.

---

## 5. Fair centered signs are sufficient to expose a top channel

The sign theorem is relevant to the active centered witness, rather than
only to an artificial sign firewall.

### Lemma 5.1 (density of fair signs)

On a nonatomic probability space, the linear span of

```text
mathcal F={2 1_A-1 : mu(A)=1/2}                          (5.1)
```

is dense in `L2_0(mu)`.

### Proof

Suppose `h in L2_0` is orthogonal to every member of `mathcal F`.  Then
`int_A h dmu=0` for every half-measure set `A`.  If `B,C` have the same
measure at most `1/2`, the disjoint sets `B\C` and `C\B` have a common
measure `r<=1/2`.  Nonatomicity supplies a set `D`, disjoint from both, of
measure `1/2-r`.  Comparing the two half-sets

```text
(B\C) union D,                  (C\B) union D            (5.2)
```

gives `int_B h=int_C h`.

If the real part of `h` were not essentially constant, two separated
level sets would have positive measure.  Nonatomicity would provide
equal-measure subsets of them, contradicting the preceding equality of
integrals.  The same argument applies to the imaginary part.  Thus `h`
is constant, and its zero mean makes it zero.  Orthogonal-complement
density proves the lemma.  `square`

A nontrivial weakly mixing probability-preserving system is nonatomic:
an atom has a finite orbit of equal-mass atoms and hence generates a
nontrivial finite periodic factor.  The one-point case has no nonzero
centered witness.

Let `K:L2(mu^2)->L2(mu)` be the limiting top channel.  If
`K(phi tensor psi)!=0` for some centered `phi,psi`, Lemma 5.1 and
continuity imply that

```text
K(F tensor G)!=0                                       (5.3)
```

for some fair centered sign readers `F,G`: otherwise `K` would vanish on
all tensors from `mathcal F x mathcal F`, hence on the algebraic tensor
product of their dense spans, and therefore on the whole centered tensor
subspace.  If the selected pair happens to satisfy `F=G`, R-915 applies;
if it is distinct, (1.2) is the needed identity.  The already closed
norm-equality branch excludes `theta=1` for such a nonzero rank-one
witness, so it can be re-exposed in the strict sign channel.

This density lemma changes the syntax of the witness, not the replica
quantifiers.  It does not supply Theorem 2.1's enlarged-root full-process
conditional iid hypothesis.

---

## 6. Exact relation to R-883 and the active gate

R-883 proves a genuine but different statement.  For each fixed finite
number of increasingly late graph rows, it constructs a limit

```text
mu(dx) product_(ell=1)^m P_x(dy_ell),                   (6.1)
```

so the limiting remote row blocks are iid conditional on the root
coordinate `x`.  Conditioning on the full `x` does contain every fixed
root reader, including every fixed `S_t` and `J_t`.

There are nevertheless two noninterchangeable objects.

```text
R-883: abstract relative-product coordinates in a graph-cluster limit;
R-919: complete row processes, simultaneously on the original T,
       satisfying every literal moving rectangle.                       (6.2)
```

At each finite graph stage the rows are deterministic functions of the
same original point, not conditional iid.  Conditional randomness appears
only after taking the graph-joining limit.  That limit controls fixed
cylinder readers.  The identity (1.7), however, asks for offsets

```text
u+d_j,        u+a_i-a_j,        u+a_i-a_j+d_i,          (6.3)
```

which move with the selected rows.  They are not fixed cylinders during
the limiting operation.  The limiting relative-product rows therefore do
not automatically retain (1.7), while the finite literal rows which do
retain (1.7) are not conditionally iid.

Moreover, replica coordinates in the abstract relative product are not
readers on the original weakly mixing system.  Their ratio cannot be fed
into the original system's weak-mixing power argument in (2.13) without a
new realization theorem.  Calling the abstract joining a collection of
original-system iid rows would be exactly the gluing step still at issue.

If one starts instead from an iid statement over only a smaller statistic
such as `S`, Section 3 adds a further warning: adjoining the complete `J`
process can destroy iid.  R-883 is safe when it conditions on the full
root `x`; its remaining failure is then the original-system,
moving-cycle-compatible realization in (6.2), not the measurability of a
fixed `J` cylinder.

The precise residual sign gate is therefore:

### `G_R919-distinct-reader-moving-cycle-replica-closure`

> From the strict fully separated two-reader sign packet tail, produce
> two fixed replica rows whose conditional product approximation is valid
> over a root containing the complete `J=FG` process on the moving
> cycle-completing coordinates (6.3), with the replicas realized strongly
> enough that the resulting fixed ratio is controlled by the original
> mixing transformation.

Theorem 2.1 would collapse such a closure to `theta=1`.  Neither R-883,
fixed-window compactness, de Finetti, nor ordinary qualitative mixing
proves the closure.

---

## 7. Final ledger

```text
distinct-reader rectangle defect exactly J_(s+p)J_(s+q)       PROVED
row reindexing, including signed anchors and gaps              PROVED
enlarged-root exact conditional iid -> root increments         PROVED
replica ratio has every packet gap as a period                 PROVED
weak mixing on original T -> deterministic ratio               PROVED
conditional iid -> row degeneracy -> theta=1                   PROVED
fibrewise quantitative TV shadow                               PROVED
fair centered signs span L2_0 on a nonatomic base              PROVED
nonzero centered top channel re-exposed on fair signs           PROVED

iid over a smaller root survives adjoining J                   FALSE IN GENERAL
R-883 abstract replicas retain moving literal rectangles        NOT PROVED
R-883 replicas are complete readers on original T               NO
distinct-reader moving-cycle replica closure                    OPEN
strict graph gate G_2                                           OPEN
triple/higher-order mixing                                      OPEN
same-one-T graph counterexample                                 NONE.
```

R-919 removes the distinct-reader algebraic objection to the R-915 route.
The surviving obstruction is now entirely a compatibility/quantifier
problem: conditional replicas and literal rectangles are separately
available, but not jointly on the moving diagram in the original system.
