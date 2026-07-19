# R-891: independent re-audit of repaired R-879/R-889

## 0. Verdict

**PASS / R-885 QUANTIFIER DEFECT REPAIRED EXACTLY IN SUBSTANCE / ROW-AVERAGE,
ENTROPY-RELATIVE FANO, AND `(s-1)`-PRIVACY CORE RETAINED / FIXED AND MOVING
ANCHOR QUANTIFIERS NOW DISJOINT / EXACT SIGN DECODER VERIFIED / ALL SCHUR
RELEASES AND MULTIPLE MIXING REMAIN OPEN.**

The R-889 repair discharges every defect identified by R-885.  The repaired
R-879 still proves the useful hardening statement

```text
H(C_[0,N) | all s m_N finite remote role names)=o(H_N),
H_N=H(C_[0,N))->infinity,                    H_N=o(N),    (0.1)
```

and still proves lower-order privacy only for coalitions of at most `s-1`
remote roles.  It makes no claim that this privacy extends to the growing
`s m_N`-role reconstructing coalition.

The repaired anchor discussion has the two legally different quantifier
types required by R-885:

```text
one fixed triple and fixed quantizers, N_l->infinity,
but no unbounded below-gap window sequence;                         (0.2)

moving below-gap triples and moving quantizers,
requiring a separately proved uniform H((X_N,Y_N)_[0,N))=o(N).      (0.3)
```

Pointwise zero KS entropy proves the zero-rate conclusion in (0.2), but it
does not prove the moving uniform estimate in (0.3).  The report now says
this explicitly in Sections 0, 3, 6.2, 8.2, 8.3, and 9.

The repair also removes the false implication from strict Gram geometry to
positive finite-decoder error.  Its replacement firewall is exact:

```text
eta=(4/5)S,              xi_j=(4/5)S+(3/5)R_j,
theta=||eta||_2^2=16/25, sign(xi_j)=S=sign(eta).          (0.4)
```

Thus a strict common-plus-wanderer Gram family may decode a coarse binary
quantizer with zero error.  This soft model is correctly labelled non-graph
and is used only to refute the positive-error arrow.

No Schur release, threefold-mixing theorem, induction step, or universal
multiple-mixing theorem follows.  No same-one-`T` counterexample is claimed.

---

## 1. Frozen provenance and the historical-manifest boundary

The repaired primary manifest
`entropy_schur_gate_direct_attack_repaired_r879.sha256` has SHA-256

```text
071ac22420565b10f13eff3f282fa1f955fa1ae7ea743fa88d340a2a514e234f.
```

It freezes

```text
4c8787dc6635e2ac1a43267c21525c9cfefeb1ddb7e4edff6d20d3b416a488ef
  r879_entropy_schur_gate_direct_attack.md

07227981202fad6b144860466ec53c822d019e27d217aa29880c0c100b9a94c1
  verify_r879_entropy_schur_gate_direct_attack.py.
```

It also pins the R-885 audit manifest

```text
26240294307b4cdabd0b26ea51cc82b09964523f1b2f6decc2844397fd4477d1
  audit_entropy_schur_gate_direct_r885.sha256
```

and, importantly, the combined audited R-875 bundle

```text
6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126
  arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256.
```

The repaired primary manifest, the R-885 audit manifest, the combined R-875
manifest, and both direct R-875/R-878 manifests pass.  The repaired primary
checker and the independent R-875/R-878 checkers pass after compilation.

The older manifest `entropy_schur_gate_direct_attack_r879.sha256` is a
historical pre-repair freeze.  It records the former report/checker hashes
`af8283...` and `cc0449...`; R-889 repaired those same filenames in place.
Consequently, recursively applying that old manifest to the present files
would compare pre-repair hashes with repaired bytes and is intentionally not
a valid current-state check.  R-885's checker likewise contains those
historical primary pins.  R-891 instead pins both historical manifest and
audit bytes, checks that their old hashes differ from the repaired hashes,
and independently reruns the accepted mathematics and every repaired
regression.  This is the same historical-boundary discipline used by earlier
re-audits of in-place repairs.

---

## 2. The accepted row-average and Fano core remains correct

On the strict selected tail, write `w_j=xi_j-eta`.  Weak convergence and the
tail-uniform crossed Gram law give

```text
||w_j||_2^2 ->1-theta,
<w_i,w_j> ->0 uniformly for distinct late i,j.            (2.1)
```

Indeed, each crossed term is

```text
<xi_i,xi_j>-<xi_i,eta>-<eta,xi_j>+||eta||_2^2,            (2.2)
```

and the two one-index terms converge uniformly after deleting a finite
prefix.  Hence, for a frozen finite set of `m` sufficiently late rows,

```text
||m^(-1) sum_l xi_(j_l)-eta||_2^2
 <=(1-theta)/m+epsilon.                                   (2.3)
```

A continuity-threshold binary quantizer of the bounded nonconstant `eta`
is therefore decoded with arbitrarily small one-coordinate error.  Finite
quantization of the bounded packet readers changes (2.3) by an arbitrarily
small amount uniformly in each row; averaging does not introduce a factor
`m`.

The nontrivial binary process `C` is a mixing factor.  Recursively sparse
translates give finite joins of arbitrarily large entropy, all contained in
some contiguous interval, so `H_N->infinity`.  Zero entropy gives
`H_N/N->0`.  Choosing

```text
h_2(delta_N)<=sqrt(H_N)/N                                 (2.4)
```

and then choosing `m=m_N` gives

```text
H(C_[0,N)|all finite remote names)
 <=N h_2(delta_N)<=sqrt(H_N)=o(H_N).                      (2.5)
```

Accuracy is purchased by extra packet rows rather than by a temporal
localization radius.  The repaired report retains the legal order

```text
N ->delta_N ->m_N and finite quantizers ->tolerances
 ->late rows with gaps >3N ->freeze ->run N anchors.       (2.6)
```

There is no exchanged infinite limit or hidden fixed-catalogue assertion.

---

## 3. The privacy threshold remains exactly `s-1`

At each fixed `N`, the root word, every finite reader alphabet, and every
finite coalition are frozen before the physical centers are sent apart.
Mixing through order `s` controls a root together with `q` remote role words
only when

```text
1+q<=s,                    equivalently q<=s-1.           (3.1)
```

Finite-alphabet entropy continuity then yields any prescribed error for all
finitely many such coalitions.  A complete packet contains `s` remote roles;
with the root it is the uncontrolled `s+1`-coordinate marginal.  The growing
hard decoder contains `s m_N` roles and is further outside the hypothesis.

The exact orthogonal-array and Shamir firewalls confirm that threshold
privacy and exact reconstruction coexist.  Neither Shearer, Fano, nor a
fixed-channel SDPI can promote (3.1) to full-coalition privacy without a new
graph-specific premise.  The repaired report continues to label
`G_entropy-relative-growing-coalition-release(s)` open.

---

## 4. Fixed and moving anchor gates are now correctly separated

### 4.1 One fixed triple

Freeze one late Schur triple and fixed finite quantizers `X,Y,Z`.  These are
fixed finite factors of the same zero-entropy transformation, so

```text
H(X_[0,N))/N ->0,
I(X_[0,N);Y_[0,N))/N ->0,
I(X_[0,N);Y_[0,N)|Z_[0,N))/N ->0.                        (4.1)
```

The MI and CMI statements follow by bounding them by `H(X_[0,N))`.  Thus a
linear lower bound along an unbounded `N_l` would contradict zero entropy.
But the physical gaps of this one triple are finite.  No unbounded `N_l`
can remain below all those gaps, and the repaired fixed-triple gate makes no
such assertion.

### 4.2 Moving below-gap triples

To retain gaps greater than `3N`, the triple and generally the exposing
quantizers must move with `N`.  Pointwise zero entropy for every frozen
finite partition does not imply a diagonal estimate for `(X_N,Y_N)`.  A
de Bruijn-labelled Rokhlin tower gives moving binary partitions with
length-`N` entropy `N-o(N)` although each one frozen partition has zero
asymptotic entropy rate.

Accordingly, the repaired moving gate separately assumes

```text
I((X_N)_[0,N);(Y_N)_[0,N))>=cN-o(N),
H((X_N,Y_N)_[0,N))=o(N).                                 (4.2)
```

The second line is explicitly an independent graph-specific uniform
moving-partition theorem, not a consequence of `h_mu(T)=0`.  No residual
sentence in the report silently derives it from zero entropy.

---

## 5. The exact-sign repair is exact and narrowly scoped

Let `S,R_1,R_2,...` be independent fair signs and set (0.4).  Since the
`R_j` are orthonormal and orthogonal to `S`,

```text
xi_j ->eta weakly,
||xi_j||_2^2=16/25+9/25=1,
<xi_i,xi_j>=16/25=theta              for i!=j.           (5.1)
```

For `S=1`, `xi_j` equals `7/5` or `1/5`; for `S=-1`, it equals `-1/5` or
`-7/5`.  Therefore `sign(xi_j)=S=sign(eta)` pointwise and the sign decoder
has exactly zero error.  The wanderer nevertheless has squared norm `9/25`.

The report uses only the valid conclusion: strict scalar Gram data do not
force positive error for every finite quantizer.  It does not claim that
this soft family is a graph-origin packet family, a stationary graph
counterexample, or a same-one-`T` construction.  The conditional positive-
error branch and the exact-decoder branch are both listed in the Fano fork.

---

## 6. Final re-audit ledger

```text
repaired R-879/R-889 manifest and direct entries                    PASS
R-885 audit manifest and historical boundary                       PASS
audited R-875 provenance pin                                        PASS
R-875 primary and R-878 audit checkers                              PASS

row-average L2 hardening                                             PASS
entropy-relative Fano schedule                                       PASS
no decoder-radius circularity                                        PASS
privacy only for coalitions |A|<=s-1                                PASS

fixed triple/fixed partitions -> pointwise zero MI/CMI rate          PASS
fixed triple -> unbounded windows below fixed gaps                     FALSE
moving below-gap family -> zero-rate by h_mu(T)=0 alone                NO ARROW
moving below-gap gate separately assumes uniform o(N) complexity      PASS

eta=(4/5)S, xi_j=(4/5)S+(3/5)R_j, theta=16/25                       PASS
strict Gram -> every finite decoder has positive error                FALSE
residual positive-error overclaim                                     NONE

G_entropy-relative-growing-coalition-release(s)                       OPEN
G_fixed-triple-anchor-information-tensorization(s)                     OPEN
G_moving-below-gap-anchor-tensorization-with-uniform-complexity(s)     OPEN
G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release(s)            OPEN
threefold mixing / universal finite-order mixing                       OPEN
same-one-T graph counterexample                                       NONE.
```

The R-885 repair request is fully discharged.  Repaired R-879 may be used
as an audited entropy obstruction and decoder-hardening result, but not as
a proof of any remaining graph Schur gate or of multiple mixing.
