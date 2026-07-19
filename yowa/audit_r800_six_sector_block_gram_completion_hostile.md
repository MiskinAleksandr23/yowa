# Independent hostile audit of R-800: six-sector block/Gram completion

## 0. Verdict

The repaired R-800 bundle passes independent hostile type and scope checking
after two additional precision repairs requested during this audit:

1. on the uniform three-point probability space the raw atom-indicator
   coefficient is `-1/12`; the displayed `-1/4` is correct only for the
   normalized atom vectors `sqrt(3)e_1,sqrt(3)e_2`;
2. R-788 does not currently prove completed-block decay.  The primary now
   correctly says that the still-open minimal R-788 gate **would** supply
   that line after the blocks have been constructed.

The final primary bundle is

```text
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  report
a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb  checker
4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb  manifest
```

The surviving positive claims are exact but algebraic.  The six nonlocked
sectors can be packaged in one typed four-space grading commutator and one
four-square polarization.  The grading commutator equals twice the whole
off-diagonal reader block, so it gives no smallness.  The polarized squares
are coupled-law norms, not completed R-788 fixed-reader conditional squares.

The physical gate in R-800 Section 6 is a valid sufficient implication.  Its
premises--completed blocks, a same-row physical path commutator with a small
retained matrix coefficient, and registered `o(1)` releases--remain open.
No universal multiple-mixing theorem and no dynamical counterexample is
proved.

Audit status:

```text
INDEPENDENT PASS AFTER REPAIRS.                       (0.1)
```

---

## 1. Sector and provenance audit

The repaired, independently audited R-796 ledger has one surviving mirror
reader orbit

```text
{00/P,11/Q}                                         (1.1)
```

and five priority buckets.  Pre-reader terms are assigned to the R-773
release and no-free terms to the broader R-772 locked analysis.  R-800 keeps
exactly

```text
{00/P,11/Q}
 times {matching-row,protected/chart-changing,post-reader},     (1.2)
```

which has six members.  It does not silently include the pre-reader or
locked buckets, and it does not send the locked pair directly to a
heavy/thin endpoint.

The scalar ledger (R-800 (1.3)) retains separate weights, bras, inverse
shifted tails and reader maps for the two orientations.  Zero padding for a
missing member is harmless because all subsequent identities are linear on
the finite direct sum.

---

## 2. Rectangular four-space block is correctly typed

For each occurrence the actual maps have the rectangular types

```text
K^Q:D^P->O^Q,                  K^P:D^Q->O^P.        (2.1)
```

No identification of an output with an opposite tail domain is registered.
The repaired space

```text
O^Q direct-sum O^P direct-sum D^Q direct-sum D^P   (2.2)
```

therefore is necessary.  Give the output summands grade `+1`, the tail
summands grade `-1`, and let `K` have only the blocks

```text
K_(OQ,DP)=K^Q,                  K_(OP,DQ)=K^P.      (2.3)
```

Then, for arbitrary and mutually incompatible finite dimensions,

```text
Gamma K=K,                 K Gamma=-K,
[Gamma,K]=2K,              ||[Gamma,K]||=2||K||.   (2.4)
```

With the primary's convention that the scalar product is conjugate-linear
in its first slot,

```text
U=(conjugate(omega^Q)u^Q,-conjugate(omega^P)u^P,0,0),
H=(0,0,h^Q,h^P)                                  (2.5)
```

gives exactly

```text
1/2 <U,[Gamma,K]H>
 =omega^Q<u^Q,K^Qh^P>-omega^P<u^P,K^Ph^Q>.        (2.6)
```

The conjugated weights and the minus sign in (2.5) are both necessary and
are correct.  Direct summing (2.6) over occurrences and the three buckets
proves R-800 (2.7).  Equation (2.4) simultaneously proves the negative
verdict: this is a grading repackaging of the residual, not a small
reader-order commutator.

---

## 3. Polarization is exact and does not change physical type

For

```text
X=U,                      Y=1/2[Gamma,K]H,          (3.1)
```

complex polarization under the stated scalar-product convention is

```text
<X,Y>=1/4 sum_(k=0)^3(-i)^k||X+i^kY||^2.           (3.2)
```

The real-part two-square formula is also correct.  But an output component
of `X+i^kY` still has the form

```text
conjugate(omega)u+i^k K h.                         (3.3)
```

Its square contains the bra self-energy, reader-output self-energy and the
desired cross coefficient in the original coupled finite-row law.  It does
not construct the one-reader, one-payload, all-cross-terms-completed object
required by R-788.  Direct sums create no helpful cross-sector cancellation;
ordinary sums would create cross terms absent from the original residual.

The equal-reader/unequal-tail scalar stress is exact and confirms this
typing failure: `K^P=K^Q` does not identify different tails or response
weights.

---

## 4. Genuine conditional-projection stress and its normalization

For the uniform three-point space, the two partition averages in R-800
(5.5) are genuine conditional expectations.  They are self-adjoint
idempotents, preserve constants, and both contain the constant projection
as common past.  Their commutator is

```text
[P_A,P_B]=1/4 [[0,-1,1],[1,0,-1],[-1,1,0]].        (4.1)
```

On the centered plane its squared singular value is `3/16`, so

```text
||[P_A,P_B]||=sqrt(3)/4.                            (4.2)
```

The two centered one-dimensional conditional subspaces have correlation
`1/2`.  Thus projection typing and a common past do not themselves make the
commutator small.

The probability-space normalization matters.  For raw indicators `e_j`,

```text
<e_1,[P_A,P_B]e_2>_(L2(unif))=-1/12,               (4.3)
```

whereas normalized atoms `sqrt(3)e_j` give `-1/4`.  The final primary and
checker now record both values and no longer conflate a coordinate matrix
entry with the probability-space inner product.

This stress is not claimed to realize an R-800 physical sector.  It only
shows that a future common-past projection factorization would still need a
response-specific maximal-correlation decay estimate.

---

## 5. Conditional physical gate and scope

Assume the decomposition R-800 (6.1) with fixed finitely many completed
blocks, uniformly bounded marks and vectors, a genuine same-row physical
path commutator, and a registered remainder.  Cauchy--Schwarz gives exactly

```text
|R_d^(6)|
 <=sum_a |c_a| ||m_a||_2 ||b_(a,d)||_2
   +||Xi_d||_2 ||[A_d,B_d]||_op ||Psi_d||_2
   +|e_d|.                                          (5.1)
```

Consequently the decay premises in R-800 (6.2), or the stronger uniform
operator-norm version, imply `R_d^(6)->0`.  This implication is proved.
The decomposition and all three decay inputs are not.

In particular:

```text
open R-788 completed-block gate
 -/-> blocks in (6.1) have already been constructed;

R-751 conditional commutator estimate
 -/-> the R-800 reader/mark/tail residual is already a
      common-past projection commutator;

abstract chart grading
 -/-> physical path commutator decay.               (5.2)
```

The primary now states these hypotheses conditionally and does not claim
that its sufficient gate is necessary or absolutely minimal.

---

## 6. Final hostile ledger

```text
six-sector enumeration;                                      PASS

rectangular four-space block typing;                         PASS

complex weights and scalar-product signs;                    PASS

[Gamma,K]=2K and no-smallness verdict;                        PASS

complex four-square / real two-square polarization;          PASS

polarized norms are completed R-788 squares;                 REJECTED

uniform-three-point conditional projections;                 PASS

raw/normalized atom coefficient scaling;                     PASS AFTER REPAIR

R-788 block decay stated as currently proved;                REJECTED/REPAIRED

conditional estimate (6.1)--(6.3);                           PASS

premises of G_six-sector-common-row-block-commutator;         OPEN

universal multiple-mixing theorem;                            OPEN
dynamical counterexample;                                     NONE CLAIMED.
```

## Frozen bundle audited

```text
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb  verify_r800_six_sector_block_gram_completion_attack.py
4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb  six_sector_block_gram_completion_r800.sha256
```
