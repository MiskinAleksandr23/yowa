# R-866: repair audit of response-minimal strict spectrum R-859

## 0. Verdict

**PASS / R-863 ENDPOINT DEFECT REPAIRED / NO NEW GAP.**

The repaired R-859 bundle correctly removes the false Moore--Penrose
endpoint passage found by R-863.  It now splits before simultaneous-range
projection:

```text
S_d has eigenvalue 1
 -> a bounded fixed-depth global equality vector is already attained;

no attained equality
 -> 0<S_d<=rho_d I with rho_d<1;
 -> ordinary inverse continuity gives the N-range Schur formulas.
```

This dichotomy excludes the R-863 counterexample from the branch where
`D_N(S_d)` and `R_N(S_d)` are asserted.  The graph quantifiers are also
legal: depth `d` is fixed first, then block size `N`, then the finite graph
catalogue is chosen accurate relative to `1-rho_d` and the `O(N dim E_d)`
entry-to-operator-norm cost.  A final diagonal choice may let `N` grow.

No later section uses the invalid endpoint projection formula.  The
operator-valued `P/Q` paths use only stable individual-row inverses
`G_j^(-1)->I`; the common/private construction is explicitly an ideal
dilation; and the final ledger labels the eigenvalue-one simultaneous-span
formula false.

The repaired primary checker is correspondingly restricted to strict
spectral values, checks the attainment/strict-gap dichotomy, and includes
scope assertions excluding Moore--Penrose endpoint continuity.  The repaired
manifest pins the R-863 hostile-audit manifest.

The R-859 open conclusion is unchanged: the fixed-payload spectral-edge
release and C3 saturation remain open.

---

## 1. Frozen repaired provenance

The repaired manifest
`response_minimal_strict_spectrum_repaired_r859.sha256` has SHA-256

```text
6f0cf3b03b3467af5b29f6046e81b5e26533a581f43ff88a72616e42d40174b8.
```

It freezes

```text
5ed9d5d639f876819f70c098e1da015131a388b096f33e097f0497ce5313db59
  r859_response_minimal_strict_spectrum_attack.md

1c52e44e11cc8057c7eb42b7a9b036eb91bcda89bf0a879466c523a4b7535998
  verify_r859_response_minimal_strict_spectrum_attack.py
```

and explicitly pins

```text
ac3caaf76813b09ba212306383ab6d4d35a2a9a4e80c6a87cad5d59619722314
  audit_response_minimal_strict_spectrum_r863.sha256.
```

The repaired manifest and primary checker pass.

The independent R-866 checker initially has SHA-256

```text
01f01868707eec14f057e785656b97acfa59ecf9c987d93299a9d0470e80310f
  verify_audit_r859_response_minimal_strict_spectrum_repair_r866.py
```

and independently reproduces the strict Schur formulas, error budget and
excluded endpoint counterexample.

---

## 2. Eigenvalue one now exits to attainment

Suppose `0!=h in E_d` and the finite compression satisfies `S_dh=h`.
Because `h in E_d`,

```text
<h,Sh>=<h,S_dh>=||h||^2.                               (2.1)
```

Since `0<=S<=I`,

```text
||(I-S)^(1/2)h||^2=0,
Sh=h.                                                   (2.2)
```

Thus compression eigenvalue one is a genuine global equality direction,
not merely a compression artifact.

The space `E_d` is the finite span of bounded admissible fixed-depth leaves,
so `h` is itself a fixed bounded admissible tensor.  Moreover

```text
J_jh ->Qh weakly,
||J_jh||->||h||=||Qh||.                                (2.3)
```

Weak convergence plus norm convergence gives strong convergence in (2.3).
Hence this is not only abstract channel attainment: it is the literal fixed
bounded graph decoder needed by the attained branch.  No fixed mark is
needed after a nonzero pure-top equality vector has appeared.

The R-863 construction has `S=diag(1,t)`.  It therefore falls exactly into
this attained branch and is no longer used to justify a simultaneous-span
limit.

---

## 3. Strict upper gap and inverse continuity

Assume no nonzero attained equality exists.  Then no `S_d` has eigenvalue
one.  Response minimality already gives `S_d>0`; finite dimensionality now
gives

```text
0<S_d<=rho_d I,                   rho_d<1.              (3.1)
```

For `N` old rows the ideal Gram is

```text
G_N=I_N tensor(I-S_d)+11^* tensor S_d.                 (3.2)
```

On the difference directions its spectral values are `1-t`, bounded below
by `1-rho_d`; on the common direction they are `1+(N-1)t>=1`.  Consequently

```text
G_N >=min(1-rho_d,1)I=(1-rho_d)I                     (3.3)
```

for every `N`.  The inverse norm is at most `(1-rho_d)^(-1)`, uniformly in
`N` at fixed depth.

For fixed `d,N`, the selected finite graph block converges entrywise to
(3.2), hence in matrix norm.  If `r=dim E_d` and every block entry has error
at most `eta`, a crude row-sum bound is `O(Nr eta)`.  The licensed quantifier
order chooses graph rows only after `d,N` are fixed, so one may impose

```text
Nr eta <<1-rho_d.                                      (3.4)
```

Equations (3.3)--(3.4) give ordinary Neumann/inverse continuity.  The old
span projection therefore has the asserted fixed-`N` limit

```text
D_N(S_d)=NS_d^2[I+(N-1)S_d]^(-1),                     (3.5)
```

and residual

```text
R_N(S_d)=(I-S_d)(I+NS_d)[I+(N-1)S_d]^(-1).            (3.6)
```

To let `N` grow, first choose `N`, list its finite matrix catalogue, and then
select a tail with accuracy satisfying (3.4).  This triangular diagonalization
does not require a mixing rate uniform in `N` or `d`.

For every spectral value `0<t<=rho_d`,

```text
D_N(t)->t,
R_N(t)->1-t.                                           (3.7)
```

Finite-dimensional dominated convergence yields

```text
Tr[K_dR_N(S_d)]->Tr[K_d(I-S_d)]=delta_d.              (3.8)
```

Thus the repaired growing-N conclusion is valid precisely in the stated
no-attainment branch.

---

## 4. The R-863 endpoint counterexample is correctly retained

R-863 used

```text
e_j=alpha_jc+beta_jv,
g_j=sqrt(t)(-beta_jc+alpha_jv)+sqrt(1-t)r_j,
S=diag(1,t).                                           (4.1)
```

Every same Gram is `I` and late cross Grams tend to `S`.  Any two distinct
`e_i,e_j` span `{c,v}`, so they capture squared norm `t` from a later strict
column.  For `N=2`,

```text
t>D_2(t)=2t^2/(1+t).                                   (4.2)
```

This still disproves endpoint Moore--Penrose continuity.  The repaired text
does not dispute or hide it: Section 5 explicitly cites the rational R-863
counterexample, forbids the endpoint extension, and sends eigenvalue one to
attainment before (3.5) is asserted.

---

## 5. No downstream endpoint use

The remaining multirow constructions separate into three types.

1. Fixed `P/Q` path formulas use
   `Pi_j=J_j(J_j^*J_j)^(-1)J_j^*`.  Here each same-row Gram tends to `I`, so
   the inverse is uniformly stable even when `S_d` has eigenvalue one.  No
   singular simultaneous Gram is inverted.
2. Weighted Hilbert--Schmidt path integrals are spectral identities after
   the fixed path limits.  Their statement that the individual-path energy
   retains the atom at `t=1` is valid and does not assert convergence of old
   range spans.
3. The common/private family is labeled the **ideal** ledger.  In that model
   all equality-sector row images coincide exactly, so its Moore--Penrose
   endpoint behavior is a property of that construction, not a consequence
   of graph pairwise limits.

The verdict summary and final ledger condition the Schur residual on
`max spec(S_d)<1` and explicitly label the eigenvalue-one span formula
false.  No downstream endpoint use remains.

---

## 6. Checker scope and final status

The repaired primary checker now:

- evaluates `D_N/R_N` only on values strictly below one;
- contains `check_attainment_or_strict_gap`;
- requires the report to state that Moore--Penrose endpoint continuity is
  forbidden and to cite R-863;
- continues to test the unaffected empirical spectral, path, dilation and
  mark formulas.

The independent checker additionally verifies an explicit growing-N error
budget and replays the inequality `D_2(t)<t` from the endpoint firewall.

Final repair ledger:

```text
attainment-or-strict-gap dichotomy;                      PASS

endpoint counterexample excluded from Schur claim;       PASS

ordinary inverse continuity at fixed d,N;                PASS

growing-N triangular quantifiers;                         PASS

no downstream endpoint use;                              PASS

primary checker scope and R-863 audit pin;                PASS

fixed-payload spectral-edge release;                      OPEN

C3 saturation / multiple mixing;                          OPEN.
```

R-866 therefore accepts the repaired R-859 bundle.
