# Frozen audit of R-750: two-arm flat-energy retention

## 0. Verdict and frozen package

**Verdict: ACCEPT.**  The frozen R-750 report correctly separates the
bilinear physical coefficient from the grouped conditional square.  Its
Hilbert--Schmidt dilution theorem is valid only under the explicitly open
feature-provenance hypothesis `G_feat`; neither that hypothesis nor
`cross-FER` is inferred from an arbitrary polarization.

The audited primary package is

```text
78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3
  two_arm_flat_energy_retention_r750.md

a5e642b6e8bd10d524a7293bc9e3038387f620c2a2562af7421feb7bb85ec0e3
  verify_r750_two_arm_flat_energy_retention.py

64698af89c446605e3901a54d7a44864e3c21a35a764ccee1986ab77aa208b51
  two_arm_flat_energy_retention_r750.sha256
```

The two scoped supporting memos are

```text
f51a749768b9d4a5c549310caa27fa1533ed4abb2f3a2febd8f67defe8d63018
  r750_swap_norm_attack_memo.md

da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559
  r750_cross_fer_shortcut_audit.md
```

The manifest contains exactly the report and primary-checker hashes.  This
audit did not edit any frozen input.  The primary checker was rerun and
prints

```text
R-750 two-arm flat-energy retention audit: PASS
two-arm bilinear and common-label ledgers: PASS
conditional G_feat -> HS/diagonal and recursive Gram ledgers: PASS
nested-order and Bernoulli stresses: PASS
verdict: G_feat, cross-FER, AFS, graph+chron and split remain OPEN
```

The checks below independently rederive the mathematical claims.

---

## 1. Bilinear typing and the provenance condition

For a factorization of the actual finite word kernel

```text
B(u,w)=<A^L delta_u,A^R delta_w>,
```

direct summation with `e=N^(-1/2)1` gives

```text
N^(-1)sum_(u,w)B(u,w)=<A^Le,A^Re>,
N^(-1)sum_w B(w,w)=N^(-1)<A^L,A^R>_HS.
```

Thus the two-arm formula (1.6) is exact, including its real part in the
complex case.  It does not make either term positive.  A general finite
kernel has an algebraic Hilbert factorization, but its minimal dimension is
the rank of the kernel and can be `N`.  Consequently such a factorization
does not supply a fixed atom catalogue, bounded reader energy, or the
canonical grouped metric.

R-750 handles this correctly: `G_feat` explicitly assumes a common coupling
space, literal reader features, `m_d=o(N_d)`, uniformly bounded word Gram,
and entrywise representation of the actual physical kernel.  Every theorem
using Bessel dilution is conditional on this premise.  The premise remains
open.

---

## 2. Trace and recursive Gram ledgers

For normalized atom indicators `h_gamma`, the analysis map `C` satisfies

```text
C^*C=P_Gamma,             A=CJ.
```

Since `JJ^*` is positive and has operator norm `||J^*J||_op`, cyclicity of
the finite trace gives

```text
||A||_HS^2
 =tr(P_Gamma JJ^*)
 <=rank(P_Gamma)||J^*J||_op.
```

For nonorthogonal nearby readers the same proof uses
`tr(C^*C)=sum_gamma||h_gamma^#||_2^2`, proving (2.6).  Therefore, under
`G_feat`, each arm has Hilbert--Schmidt norm `O(sqrt(m_d))`, and

```text
N_d^(-1)|<A_d^L,A_d^R>_HS|=O(m_d/N_d)=o(1).
```

The normalized Hilbert--Schmidt differences from the embedded grouped map
are also `o(1)` by the triangle inequality; this does not imply flat-vector
closeness.

The finite one-`T` Gram recursion is also correct.  Once the lower stage is
fixed, all offsets `s_v-s_u` form a finite set.  Pairwise row separation and
mixing of centered payloads allow every entry of an off-diagonal `n x n`
block to be bounded by `eta_d/n`.  Its row and column sums are at most
`eta_d`, so its operator norm is at most `eta_d`.  The `r x r` block Schur
bound then yields

```text
||G_d||_op<=||G_(d-1)||_op+(r-1)eta_d.
```

A summable choice of `eta_d` gives the asserted uniform Gram bound.  The
argument uses only finitely many centered cross-tests at each recursive
choice and claims no uniform mixing rate.

---

## 3. Cross-FER reduction and common labels

The exact subtraction identity is

```text
E_d^int-E_d^g
 =Re<A_d^Le_d,A_d^Re_d>-||A_d^ge_d||_2^2
  -Re D_d^int+D_d^g.
```

Under `G_feat`, Section 2 makes both diagonal terms `o(1)`.  Hence AFS is
equivalent, up to `o(1)`, to the stated one-sided `cross-FER` inequality.
For merely producing a positive coefficient, a positive lower limit of the
flat cross response is sufficient.  Without `G_feat`, no result in R-750
controls the physical diagonal, so the reduction is unavailable; the
report states this limitation throughout.

The common-label lemma is exact but conditional.  If both marked one-arm
marginals equal the same law `theta`, every conditional-mean feature entry
is the same marginal integral, and therefore

```text
A^L=A^R=A^g.
```

This proves equality in `cross-FER` only when those features also factor the
actual interleaved kernel.  Separate isomorphic label alphabets or matching
marginal catalogues do not supply a common label coupling.  R-750 does not
claim that R-425/R-749 supplies one after the first adjacent exchange.

---

## 4. Chronology and cross-energy stress

R-726's finite transpose identity swaps both the arms and the two row
parameters.  Passing to limits therefore relates opposite nested orders,
not the two same-order physical readers.  The report also correctly keeps
R-438 outside the marked, word-masked tensor and uses R-512/R-519 only for
nonnegativity, not for a positive lower frame.

The two-dimensional stress is exact.  With

```text
x_(M,N)=e_0  (N>M),       x_(M,N)=e_1  (N<M),
y_(M,N)=x_(N,M),
```

both same-order iterated limits exist and are orthogonal.  Making all `K`
columns equal to `x/sqrt(K)` and `y/sqrt(K)` gives side Hilbert--Schmidt
norm one, vanishing normalized diagonal scale, exact swap covariance, and
zero cross response.  Thus rank one, equal arm norms, diagonal dilution and
opposite-order symmetry do not imply `cross-FER`.  The report explicitly
types this as an abstract implication stress, not a graph construction.

---

## 5. Bernoulli majority stress

For `N` odd independent signs, let `S=sum_wX_w`, `L=sign(S)` and

```text
beta_N=E|S|/N,             c_N=E|S|/sqrt(N).
```

Permutation symmetry gives `E(X_w|L)=beta_N L`.  The two atom feature
columns are all `2^(-1/2)(beta_N,-beta_N)`, so exactly

```text
||A^ge_N||_2^2=c_N^2,
||A^g||_HS^2=c_N^2,
D_N^g=c_N^2/N,
E_N^g=c_N^2(1-1/N).
```

For a disjoint label block and payload block, centering and independence
make every feature entry zero.  Hence the rectangular arms can have zero
cross response while the synchronized grouped response tends to `2/pi`.
Likewise, two separately completed blocks have identical numerical
two-label feature matrices but response functions `c_NL_j,c_NL_k` with
zero ambient inner product.  This verifies the common-coupling firewall.

The construction is a legitimate one-`T` Bernoulli local stress with the
declared word times, but it is not identified with the literal first R-425
exchange.  Since the Bernoulli shift mixes of all orders, the report
correctly calls it neither an AFS counterexample nor a multiple-mixing
counterexample.

---

## 6. Frozen scope verdict

The accepted conclusions are exactly

```text
G_feat -> sidewise HS/diagonal dilution;                  PROVED
common-label shortcut under physical provenance;         PROVED
G_feat;                                                   OPEN
G_cross-FER;                                              OPEN
G_AFS;                                                    OPEN
G_graph+chron;                                            OPEN
G_split;                                                  OPEN.
```

R-750 is therefore a valid conditional reduction and firewall report.  It
does not prove or disprove the classical Rokhlin multiple-mixing theorem.
