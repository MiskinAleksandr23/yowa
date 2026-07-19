# R-876: independent re-audit of repaired R-871

## 0. Verdict

**PASS / R-873 WORDING DEFECT REPAIRED EXACTLY / PROPER-FACE CHANNEL IS
EXPECTATION ONTO CONSTANTS / ALL MATHEMATICAL REDUCTIONS UNCHANGED / STRICT
MULTI-PACKET GRAPH GATE OPEN.**

The repaired R-871 implements exactly the correction required by R-873.
For every proper remote face `A subsetneq {1,...,s}`, the joining marginal
on the root and that face is product, so the conditional operator is

```text
K_A g(x_0)=int g dmu^A.                                      (0.1)
```

Thus `K_A 1=1`; the channel is not the zero Markov operator.  Its
restriction to `L2_0(mu^A)` is zero, and in particular it kills every
nonempty centered Hoeffding sector and every centered/full-top response
missing at least one remote role.  The repaired passages in Sections 0 and
7 now say precisely this.

The repair surface is independently byte-audited.  Replacing only the two
new prose blocks by the two sentences quoted as defective in R-873 recovers
the original report hash

```text
29fd88960133f078e736fada210b537253b755d8fd52fc46abb4e65dcb02264d.
```

Removing only the three new required scope anchors and the two new
forbidden-regression anchors recovers the original checker hash

```text
7928aa04c5157e240fba1c603fb2b471e3920ed493996d9b4ef94e3c1930a136.
```

Therefore no other byte of the primary report or checker changed.  In
particular, the full-top equivalence and simple-tensor exposure, the signed
tail selector, the arbitrary-arity `theta=1` Haar-coset exclusion, and the
strict scalar Schur tree have not been altered by the repair.

The substantive status is consequently unchanged.  R-871 reduces every
least failed finite order to one literal `s`-packet scalar normal form and
excludes its norm-one edge.  For `0<theta<1` it still leaves the unproved
gate

### `G_graph-origin-s-packet-scalar-Schur-release`, `s>=3`.

Neither R-871 nor this re-audit proves that gate, the arbitrary-arity
induction step, universal multiple mixing, or Rokhlin's theorem.

---

## 1. Frozen provenance and exact repair boundary

The repaired primary manifest
`arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256` has
SHA-256

```text
00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254.
```

It freezes the repaired report and checker as

```text
bb604bcb749e3786cef81bb54552dd29d85e6d5921a156388d1029136a740d5d
  r871_arbitrary_arity_direct_scalar_return_reduction.md

3a5e69cd7ecf8ba1d9ecb6cb6b0f0fbe99d3d5243bdcc7910d1f1328104dff19
  verify_r871_arbitrary_arity_direct_scalar_return_reduction.py
```

and pins the R-873 audit manifest, the audited repaired R-865 bundle, and
the audited R-823 bundle.  All direct manifest entries pass.  The repaired
primary checker, the independent R-823 audit checker, and the independent
R-872 audit checker of repaired R-865 pass.

The older R-871 manifest intentionally records the pre-repair report and
checker.  Because the same filenames were repaired in place, recursively
executing that historical manifest against the current files is not the
right comparison.  R-876 instead reconstructs the old bytes in memory and
checks them against the hashes in that historical manifest.  This proves
the exact delta without modifying either artifact.

The independent R-876 checker uses a different rational noisy-parity
parameter, reconstructs both old hashes, tests the proper-face conditional
operator on point-mass and Walsh bases, and separately checks finite Haar
coset stabilizers, signed full separation, and the strict Schur algebra.
These finite checks do not prove the imported ergodic theorems or the open
same-one-`T` gate.

---

## 2. The proper-face correction is mathematically exact

Let `A` be a proper subset of the remote roles.  Least-order minimality
gives

```text
lambda_(0,A)=mu tensor mu^A.                                 (2.1)
```

For `g in L2(mu^A)` and every bounded root test `f`,

```text
int bar f(x_0) g(x_A) dlambda
 =int bar f dmu int g dmu^A.                                 (2.2)
```

Equation (2.2) identifies the conditional operator uniquely as (0.1).
Consequently

```text
K_A(C1)=C1,                 K_A|_(L2_0(mu^A))=0.              (2.3)
```

This is stronger and cleaner than merely checking simple centered
products.  Any proper-face response decomposes into its mean plus a
centered part; the channel retains exactly the mean.  A nonempty Hoeffding
sector is centered, so it is killed.  A full-top tensor with one role
deleted is also centered because all selected `phi_a` are centered.

The repaired Section 0 now says that every proper-face channel is
expectation onto constants and only then concludes that centered/full-top
responses using fewer than all roles vanish.  Repaired Section 7 makes the
same distinction in the noisy-parity firewall.  Section 6 already contained
the correct formula

```text
E_lambda[product_(a in A) g_a(x_a)|x_0]
 =product_(a in A) int g_a dmu.                              (2.4)
```

so no downstream proof step needed alteration.

The independent finite audit confirms both sides of the distinction.  In
the noisy `s`-parity law, for every proper face and every root sign `x`, the
conditional law of that face is uniform.  Hence the constant function has
conditional output `1`, while every nontrivial centered Walsh character and
every explicitly centered point-function have output zero.  The full top
character still has response `rho x`, so proper-face expectation and a
strict top channel coexist exactly as claimed.

---

## 3. Full-top equivalence and simple-tensor extraction are unchanged

The inverse byte reconstruction shows that Sections 1--6 are unchanged,
apart from no lines at all in these reductions.  Their relevant ledger is
still:

```text
every proper marginal of lambda is product
 ->K kills every nonempty proper remote Hoeffding sector;       PROVED

K_top=0 as well
 ->K is product expectation on algebraic rectangles
 ->lambda=mu^(s+1);                                             PROVED

lambda nonproduct
 ->K_top!=0
 ->one fixed bounded centered simple tensor v has Kv!=0;        PROVED.
```

The correction from “zero channel” to “expectation onto constants” is
exactly what this decomposition always used: constants map to constants,
proper nonconstant sectors map to zero, and only the full remote top can
carry nonproductness.  Hence the correction strengthens the typing ledger
without changing the equivalence or the density argument.

---

## 4. Signed selector and same-row norm are unchanged

For the fixed simple tensor, the literal packets remain

```text
xi_j=product_(a=1)^s U^(n_(a,j))phi_a / product_a||phi_a||_2.
                                                                    (4.1)
```

Known `s`-fold mixing of the fixed squared readers gives the same-row norm.
Graph convergence gives `xi_j ->eta` weakly.  The recursive selector then
controls each finite old Gram block while also avoiding the finite list of
old physical packet times.  It imposes no positivity or order on the signed
times, and it invokes no unproved `2s`-fold mixing.

Neither repaired prose block touches this construction.  The primary and
independent checkers retain arbitrary-signed full-separation firewalls.

---

## 5. The arbitrary-arity norm-one edge is unchanged

The `theta=1` proof remains exactly the R-873-audited proof.  Conditional
Pythagoras gives the simple-product decoder and strong graph convergence.
Conditioning its squared modulus on all but one remote role forces every
factor modulus to be a positive constant.  For normalized phase processes,
each split

```text
C=A_i B_i,                   B_i=product_(a!=i) A_a             (5.1)
```

is a pairwise-independent product triple.  R-823's Haar-coset lemma gives a
closed subgroup `L_i`; because the law of `C` is common, its exact
translation stabilizer gives

```text
L_i=Stab(law(C))=L                                             (5.2)
```

for every role.  The compact-group mixing/zero-entropy theorem forces `L`
trivial, and stationary Dirac phase processes contradict the nonzero
centering of the `phi_i`.

R-876 independently enumerates finite coset models for every split and
checks that all see the same exact stabilizer.  This only audits the
algebraic common-subgroup step; the compact-group theorem remains the
already audited R-823 input.  Since Section 4 is byte-unchanged, the repair
does not alter or broaden the norm-one conclusion.

---

## 6. The strict scalar residual and its scope are unchanged

For `0<theta<1`, the unchanged rank-one calculation gives

```text
<xi_i,(I-P_j)xi_k>
 ->theta-theta^2=theta(1-theta)>0.                            (6.1)
```

The longer `P/Q` path amplitudes and simultaneous old-span residual remain
the same scalar Hilbert identities.  They are arity-free algebraically, but
their literal carriers contain all `s` moving packets.  Proper-face
expectation cannot delete a role while retaining a centered response;
inserting nonconstant readers retains the moving packet, and grouping roles
changes the carrier or makes an observable row-dependent.  Thus the repair
does not create a descent to the two-packet R-870 syntax.

The primary checker now contains a regression firewall requiring the
correct phrases and forbidding both old false sentences.  It also continues
to forbid claims that R-870 proves the gate, grouping closes it, or R-871
proves universal multiple mixing.

---

## 7. Final re-audit ledger

```text
repaired manifest and direct dependency hashes                         PASS
exact two-block report repair, reconstructed old report hash            PASS
exact five-anchor checker repair, reconstructed old checker hash         PASS

proper-face Markov channel sends constants to constants                 PASS
proper-face restriction to centered/full-top sectors is zero            PASS
noisy parity proper-face/full-top distinction                            PASS

full-top equivalence and bounded simple exposure unchanged               PASS
same-row norm, weak Gram selector and signed quantifiers unchanged       PASS
n-ary modulus normalization and Haar-coset exclusion unchanged           PASS
strict Schur/P-Q/old-span algebra unchanged                              PASS
fixed-observable descent from s packets to two                            NO ARROW

G_graph-origin-s-packet-scalar-Schur-release                             OPEN
least-order induction step / universal multiple mixing                    OPEN
same-one-T counterexample                                                  NONE.
```

The R-873 repair request is fully discharged.  The repaired R-871 may be
used as an audited arbitrary-arity reduction, but only conditional on its
explicit strict multi-packet graph-origin gate.
