# R-911 final audit of repaired R-908

## 0. Verdict

**PASS / THE UNLICENSED CONDITIONAL-IID LIMIT IS REMOVED / THE REPLACEMENT
USES ONLY PAIR MOMENTS SUPPLIED BY TWOFOLD MIXING / THE ONE-SITE MI AND
MOVING `o(N)` FIREWALLS NEED NO CONDITIONAL INDEPENDENCE / NO CLAIM OR
OPEN-STATUS BOUNDARY IS ENLARGED.**

This is the final audit of

```text
block_mi_screening_countermodels_repaired_r908.sha256
```

whose SHA-256 is

```text
da38a889de7fcfb59483987b410e723261d6e5310aa65694fa78446ca9f74987
```

The repaired primary report and checker are frozen at

```text
8abdb3a516dd3317715e7d79675f6b6637e52d54a643a54c75da48f500348699  r908_block_mi_screening_countermodels.md
121c15ad99950c188fd83599667c73c457fbacca7ed4f0c1578275079be02fb9  verify_r908_block_mi_screening_countermodels.py
```

R-911's original `FAIL AS WRITTEN` audit remains frozen and is correctly
pinned as the provenance of the repair.

## 1. The failed inference is gone

The old assertion that three remote `B` coordinates are iid conditional on
`S` has been replaced by

```text
E(zeta_i zeta_k) ->rho^2=theta,
E(zeta_i zeta_j) ->rho^2=theta.                         (1.1)
```

Together with the already proved vanishing means, (1.1) gives

```text
Cov(zeta_i,zeta_k-theta zeta_j)
 ->theta-theta^2=theta(1-theta)>0.                     (1.2)
```

Only two-coordinate correlations occur.  They follow from ordinary
twofold mixing because all relevant shifts and differences escape.  The
report now explicitly says that no joint iid limit is asserted.

The repaired primary checker uses a non-iid biased-sign triple whose every
pair marginal is product.  Its positive Schur covariance therefore no
longer assumes the conclusion rejected by the first R-911 audit.

The independent final checker below goes one step further.  It uses a
four-variable perturbation

```text
p(s,b_i,b_j,b_k)
 =q_S(s) q(b_i)q(b_j)q(b_k)
  [1+epsilon s(b_i-rho)(b_j-rho)(b_k-rho)].            (1.3)
```

All six pair marginals are product, but `S` is not jointly independent of
the `B` triple and the conditional triple is not iid.  Nevertheless (1.2)
and positive one-site mutual information still hold exactly.  This
confirms that the repaired proof has no hidden conditional-independence
dependency.

## 2. The entropy firewall is unchanged

For every moving row triple, the length-`N` Schur output is a deterministic
function of four translated length-`N` names of `P=sigma(S,B)`.  Thus

```text
H(W_[0,N))<=4H(P_[0,N))=o(N),
I(X_[0,N);Y_[0,N))<=H(W_[0,N))=o(N).                  (2.1)
```

Neither inequality uses the conditional law of the remote coordinates.
The positive one-site covariance in (1.2), bounded fixed alphabets, total
variation and Pinsker still yield a tail-uniform `I(X;Y)>=gamma>0`.

All other R-911 checks are unaffected: the mixing BSC and additive
firewalls, centering collapse, repeated first endpoint, exact sign-cycle
identity, and raw below-gap matching lemma remain valid.

## 3. Scope audit

The repaired report continues to state that

```text
centered fully separated packet bounded reuse             OPEN
R-904 linear block MI / conditional innovation            OPEN
G_2 and triple mixing                                     OPEN
universal finite-order mixing                             OPEN
same-one-T graph counterexample                           NONE
```

It neither upgrades the near-literal model to an active packet tail nor
claims a counterexample.  The added closing paragraph accurately records
the original R-911 failure and says only that the scoped firewall was
repaired.

Final verdict: **PASS**.
