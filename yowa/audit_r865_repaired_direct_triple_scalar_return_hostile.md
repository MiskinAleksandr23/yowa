# R-872: re-audit of the repaired R-865 direct triple scalar-return reduction

## 0. Verdict

**PASS / R-869 SCOPE REPAIR COMPLETE / CORE REDUCTION UNCHANGED / STRICT
ZERO-ENTROPY CENTERED GRAPH GATE OPEN.**

The repaired R-865 closes every defect identified by R-869.

1. The boxed gate now explicitly assumes one invertible mixing
   **zero-entropy** transformation and fixed nonzero
   `phi,psi in L_infinity intersect L2_0`.
2. The primary checker contains the required uncentered Bernoulli firewall:
   without centeredness, disjoint literal packet rows can have norm one and
   strict crossed Gram `1/4` even in a system mixing of all orders.
3. The missing theorem is stated directly as
   `||eta||_2^2 notin (0,1)`, rather than as independence of artificial
   projection histories.
4. The fixed three-row Schur residual is exactly
   `theta(1-theta)>0` in the strict branch.
5. The growing `P/Q` tree is retained only as an equivalent algebraic
   contradiction diagnostic.  The report explicitly says that it is not a
   consequence of Hilbert projection calculus or ordinary mixing.
6. The new equations `(5.10)`--`(5.13)` are consistently numbered and
   referenced.

Pinsker-first localization, simple-tensor exposure, the single recursive
selector, the `theta=1` R-823 contradiction, and the order-three-only scope
remain valid.  The repair still does not prove the strict graph-origin gate,
threefold mixing, the arbitrary-arity bridge, or universal multiple mixing.

---

## 1. Frozen provenance

The repaired primary manifest
`direct_triple_scalar_return_reduction_repaired_r865.sha256` has SHA-256

```text
4330ebc892ba032dbbcfc89e293383c8cce4a0bcfd134cca21a2c1dd6a2233f1.
```

It freezes

```text
25d6bea0a6f6cea79727ae97401b1f135c66033c03c93315275fde84fb08bfac
  r865_direct_triple_scalar_return_reduction.md

78a040e760d2486d97d0b6ba6cec23587af3ec52cbfb843f3b49721c5d19dc72
  verify_r865_direct_triple_scalar_return_reduction.py

420a09e3e9c9633711e4ae3bcad415e33002123e76e10162573f4b92fe83deba
  audit_direct_triple_scalar_return_r869.sha256
```

and retains the audited R-819, R-823, R-864, and R-850 pins.  The repaired
manifest, its primary checker, the R-869 manifest, and the independent R-872
checker all pass.  R-872 does not edit the repaired primary artifacts.

The independent checker uses rational parameters different from both the
primary checker and R-869, and uses the asymmetric uncentered readers
`2+X` and `3+X` for its Bernoulli firewall.  These finite checks audit the
algebra and wording only; they do not prove the open ergodic gate.

---

## 2. The centered, nonzero, zero-entropy gate is now exact

The repaired Section 5.1 states:

```text
T invertible and mixing,             h_mu(T)=0,
0!=phi,psi in L_infinity(mu) intersect L2_0(mu),
xi_j=(U^(a_j)phi)(U^(b_j)psi)/||phi tensor psi||,
xi_j ->eta weakly,                   ||xi_j||_2^2 ->1.     (2.1)
```

Its open conclusion is

```text
||eta||_2^2 notin (0,1).                                  (2.2)
```

Every type in (2.1) is licensed by the preceding reduction.  The
Pinsker-factor replacement is performed before `K`, `phi`, and `psi` are
selected, so the same base on which the literal packets are evaluated is
already mixing and zero entropy.  Nonproductness gives `K_0!=0`; density of
bounded centered simple tensors gives one fixed pair with
`K(phi tensor psi)!=0`.  Consequently both factors are nonzero and

```text
||phi tensor psi||_2=||phi||_2||psi||_2>0,                (2.3)
```

so the gate's normalization is legal.

This repairs both R-869 scope defects.  Zero entropy is no longer silently
discarded in the strict branch, and centeredness is no longer left to an
implicit reference to “the family above.”  The gate is now a reusable
self-contained statement with exactly the hypotheses produced by R-865.

### 2.1 The Bernoulli firewall is present and correct

The repaired primary checker independently enumerates four fair signs for

```text
phi=psi=1+X,
xi=(1+X_a)(1+X_b)/2.                                     (2.4)
```

For disjoint packet rows it obtains

```text
||xi_j||_2^2=1,             <xi_i,xi_j>=1/4.              (2.5)
```

Thus a gate which omitted centeredness would admit a strict common constant
component on a Bernoulli shift.  This is a wording firewall, not a graph
counterexample to the repaired theorem: the readers in (2.4) are not
centered and the Bernoulli base has positive entropy.

The R-872 checker repeats the calculation with `phi=2+X` and `psi=3+X`.
Here

```text
E(phi)=2,   E(psi)=3,   ||phi||_2^2=5,   ||psi||_2^2=10,
theta=(E(phi)E(psi))^2/(||phi||_2^2||psi||_2^2)=18/25.    (2.6)
```

The different parameter confirms the structural defect rather than merely
replaying the primary arithmetic.

---

## 3. The direct `||eta||^2` statement has the right logic

From the nonzero channel selected before the dichotomy,

```text
eta=K(phi tensor psi)/||phi tensor psi|| !=0.             (3.1)
```

Weak lower semicontinuity and `||xi_j||_2^2->1` give

```text
0<||eta||_2^2<=1.                                        (3.2)
```

There are exactly two branches.

1. If `||eta||_2^2=1`, conditional Pythagoras gives the exact rank-one
   cluster decoder and weak-plus-norm convergence gives its strong graph
   approximation.  R-823 excludes it on the already localized mixing
   zero-entropy base.
2. If `0<||eta||_2^2<1`, the repaired gate (2.2) excludes it directly.

If both inputs were proved, only `eta=0` could remain, contradicting (3.1).
This is the exact conditional order-three closure.  It does not require a
claim that the `P/Q` histories are physical independent objects, and it does
not import R-860's equality secret, singular operator, or process privacy.

The gate is still clearly marked open.  Therefore the direct formulation
does not turn the normal form into a proof of threefold mixing.

---

## 4. The finite three-row Schur residual is exact

For late selected rows `i<j<k`, put

```text
C_(r,s)=<xi_r,xi_s>,
G_j=||xi_j||_2^2,
P_j=|xi_j><xi_j|/G_j.                                    (4.1)
```

Exact rank-one projection gives

```text
<xi_i,(I-P_j)xi_k>
 =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k).                        (4.2)
```

The one-selector tail-uniform Gram law gives, simultaneously on a late
triple,

```text
C_(i,k),C_(i,j),C_(j,k)->theta,       G_j->1.             (4.3)
```

Thus

```text
<xi_i,(I-P_j)xi_k> ->theta-theta^2
                    =theta(1-theta)>0.                    (4.4)
```

No growing-block limit, matrix inversion, or mixing rate is needed for this
three-row calculation.  It works equally in the real or complex Hilbert
convention because the common limiting Gram coefficient is the real number
`theta=||eta||_2^2`.

A graph theorem forcing (4.2) to zero would contradict every strict Gram
family and hence prove the repaired gate.  R-865 explicitly says that no such
theorem is currently available; ordinary twofold mixing and pairwise
separation do not prove it.  The Schur residual is therefore a sharp finite
witness of the obstruction, not a claimed release.

---

## 5. The `P/Q` tree is now only a diagnostic

The scalar projection identities remain correct.  On an ideal late block, a
word containing `p` letters `P` and `q` letters `Q` has amplitude

```text
theta^(p+1)(1-theta)^q.                                  (5.1)
```

Finite distributivity gives the coherent sum before passage to the limit,
while the binomial square sum gives

```text
sum_epsilon W_epsilon ->theta,
sum_epsilon |W_epsilon|^2
 ->theta^2[theta^2+(1-theta)^2]^(m-1)->0.                (5.2)
```

Consequently the aggregate off-diagonal cross term is algebraically forced
to tend to `theta^2`.  The repaired report now calls hypothetical vanishing
of that term a “sufficient contradiction certificate” and immediately says
that it is not an independent consequence of the projection calculus.  It
also repeats that every `P_j` is a global Hilbert projection, not a physical
event or a conditional expectation.

This is exactly the R-869 repair.  The primary no longer presents history
independence as the statement of the open gate.  The direct gate is (2.2),
the three-row residual is its finite witness, and the growing tree is an
equivalent diagnostic only.

---

## 6. Equation-number audit

The repaired insertion is internally consistent:

```text
(5.10)  fixed three-row Schur residual;
(5.11)  hypothetical P/Q cross-history certificate;
(5.12)  cyclic reroot (a',b')=(b-a,-a);
(5.13)  rerooted packet times equal a,b.
```

The only prose references to `(5.10)` and `(5.11)` correctly say that
ordinary mixing does not prove either one.  The prose calling `(5.11)` a
sufficient certificate cites `(5.5)--(5.6)`, which are exactly the coherent
sum and strict contraction identities needed to force its left side to
`theta^2`.  The reroot formulas cite their new labels.  No stale use of the
old `(5.10)` label remains.

---

## 7. The core reduction and global scope are unchanged

The repair is confined to the strict-gate presentation and its checker.  A
fresh audit of the complete route gives the same ledger as before:

```text
failure of triple mixing
 ->nonproduct Pinsker-factor cluster on a mixing zero-entropy base; PASS

pair-product nonproduct cluster
 ->K|_(H tensor H)!=0;                                    PASS

nonzero top channel
 ->one fixed bounded centered simple tensor with Kv!=0;    PASS

literal graph pullbacks
 ->weak limit eta, norm one, one fully separated
   tail-uniform Gram selector;                              PASS

||eta||_2^2=1
 ->strong bounded rank-one attained decoder
 ->R-823 contradiction;                                    PASS

0<||eta||_2^2<1
 ->three-row residual theta(1-theta) and P/Q diagnostic;    PASS
 ->centered zero-entropy same-one-T exclusion;              OPEN

R-813 and compiler C1--C4 for order three;                 BYPASSED
arbitrary-arity bridge C5;                                 OPEN
threefold mixing from currently proved inputs;             OPEN
universal multiple mixing;                                 OPEN
same-one-T graph counterexample;                            NONE.
```

The bypass remains conditional and order-three only.  At arity `r>3`, a
pure top simple tensor has `r-1` remote packets, and no frozen theorem reduces
that literal chronology to the two-packet triple gate.  The repaired R-865
therefore neither silently proves C5 nor upgrades its conditional triple
normal form to universal multiple mixing.

The final R-872 verdict is **PASS**: the exact scope defect found by R-869 is
repaired, the new finite witness and diagnostic are correctly separated, and
the honest remaining theorem is the centered zero-entropy same-one-`T`
strict-common-component exclusion.
