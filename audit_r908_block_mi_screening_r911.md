# R-911: hostile audit of the R-908 block-MI screening firewalls

## 0. Verdict

**FAIL AS WRITTEN / ONE HIGHER-ORDER-INDEPENDENCE ASSERTION IS NOT
LICENSED BY TWOFOLD MIXING / THE PRIMARY CHECKER ASSUMES THE SAME
UNLICENSED IID LIMIT / ALL CORE ZERO-RATE, CENTERING, FULL-SEPARATION AND
RAW-MATCHING CONCLUSIONS SURVIVE AFTER A TWO-SENTENCE REPAIR / NO
COUNTEREXAMPLE TO `G_2` OR TO TRIPLE MIXING IS PRODUCED.**

The frozen R-908 manifest and its checker both execute successfully, but
this is not enough for a hostile pass.  Lines 360--363 of the primary
report assert that, in the limiting one-site law, the three remote
`B`-coordinates are iid conditional on the common sign `S`.  Ordinary
twofold mixing does not imply that statement.  In fact it asks for a
higher-order product limit of the four coordinates

```text
S, U^(c_i)B, U^(c_j)B, U^(c_k)B,
```

along a fully separated triangular array.  Establishing all such product
limits would contain the very higher-order-mixing issue under study.

The defect is narrow and nonessential to the firewall.  Pairwise mixing
alone gives the required Schur covariance, and nonzero covariance on a
fixed finite alphabet gives uniform positive mutual information.  The
moving `o(N)` entropy estimate is a deterministic four-interval coding
bound and uses no conditional independence.  Accordingly this audit does
not reject the main negative lesson of R-908; it rejects the report **as
written** until the circular iid sentence and the matching checker comment
are repaired.

---

## 1. Frozen artifact and automation ledger

The audited primary files are frozen at

```text
f5323914e149f8987b981c71c3f6646e59d5a29bdb893b86bc12d2c587d3115c  r908_block_mi_screening_countermodels.md
5c0d0d76e0a61009299d95f051120f0a1f8210743be1a0d49ddc9cb1b64821e2  verify_r908_block_mi_screening_countermodels.py
``` 

and the primary manifest is

```text
block_mi_screening_countermodels_r908.sha256
```

with SHA-256

```text
90fde1a1d8e424b51883012151549f8a6a8c18c97446e006420862b5fe54c835
```

At audit time both

```text
python3 verify_r908_block_mi_screening_countermodels.py
sha256sum -c block_mi_screening_countermodels_r908.sha256
```

return successfully.  The first command is not an independent proof of
the disputed limit: its lines 137--142 explicitly construct `B_i,B_j,B_k`
as iid and then check consequences under that extra assumption.

---

## 2. Exact higher-order gap

For a twofold-mixing transformation and bounded readers `F,G`,

```text
<F,U^n G> -> E(conjugate(F)) E(G).                     (2.1)
```

If `0,c_i,c_j,c_k` become pairwise separated, (2.1) proves that every
two-coordinate marginal of

```text
(S,U^(c_i)B,U^(c_j)B,U^(c_k)B)                         (2.2)
```

tends to its product marginal.  It does not prove that the four-coordinate
law is product, nor that the three `B` coordinates are conditionally iid
given `S`.  A subsequential limit is only known to be pairwise independent.
Promoting a pairwise-independent limiting joining to a product joining is
exactly a higher-order step.

There is also a purely finite witness to the logical gap.  Let a biased
sign have law `q(b)=(1+rho b)/2`, and for sufficiently small nonzero
`epsilon` put

```text
p(b_i,b_j,b_k)
 =q(b_i)q(b_j)q(b_k)
  [1+epsilon (b_i-rho)(b_j-rho)(b_k-rho)].             (2.3)
```

This is positive, has exactly the three product pair marginals, but has a
nonzero centered third moment and hence is not iid.  Taking `S` independent
of this triple leaves all pair marginals in (2.2) product while the remote
`B` variables remain non-iid conditional on `S`.  Formula (2.3) is not
claimed to be a graph limit of a mixing `Z`-action; it only demonstrates
that the pairwise information supplied by twofold mixing cannot justify
the inference made in R-908.

Thus the sentence at primary lines 360--363 and the comment at checker
lines 137--138 are unproved.  Calling the constructed iid table "the"
limiting law makes the finite verification circular.

---

## 3. The near-literal firewall does not need iid

Let

```text
zeta_l=S U^(c_l)B,
theta=rho^2,
E S=0, E B=rho, S^2=B^2=1.                             (3.1)
```

For pairwise-separated indices, twofold mixing alone gives

```text
E zeta_l ->0,
E(zeta_i zeta_j) ->rho^2=theta,
E(zeta_i zeta_k) ->rho^2=theta.                        (3.2)
```

No triple moment occurs.  Consequently, with

```text
X=zeta_i,                 Y=zeta_k-theta zeta_j,
```

one has

```text
Cov(X,Y) ->theta-theta^2=theta(1-theta)>0.             (3.3)
```

The values of `X` and `Y` lie in fixed finite bounded alphabets.  If `mu`
is their joint law and `nu=mu_X tensor mu_Y`, then

```text
Cov(X,Y)=integral xy d(mu-nu).
```

Hence a tail-uniform lower bound on (3.3) gives a tail-uniform positive
total-variation distance, and Pinsker gives

```text
I(X;Y)>=gamma>0.                                       (3.4)
```

This proves the R-908 one-site conclusion without any conditional-iid
claim.  The independent audit checker also evaluates (3.3)--(3.4) on the
non-iid pairwise-product law (2.3).

Nor is conditional independence hidden in the block upper bound.  For a
moving triple the complete length-`N` pair output is a deterministic
function of the four names

```text
P_[0,N), P_[c_i,c_i+N), P_[c_j,c_j+N), P_[c_k,c_k+N),
P=sigma(S,B).
```

Therefore entropy subadditivity and zero KS entropy give directly

```text
H((X,Y)_[0,N)) <=4H(P_[0,N))=o(N),                    (3.5)
I(X_[0,N);Y_[0,N))<=H((X,Y)_[0,N))=o(N).              (3.6)
```

There is no estimate through `H(S_[0,N))` and no conditional-independence
step.  The central zero-rate firewall therefore survives intact.

---

## 4. Independent audit of the remaining examples

### 4.1 Mixing zero-entropy BSC

On an atomless standard probability space one may choose independent signs
`S,B` with `S` fair and `E B=rho`.  Then `X=S`, `Y=SB` has

```text
P(X=x,Y=y)=1/4(1+rho xy)
```

with fair marginals, full support and positive mutual information.  As a
finite factor of the given mixing zero-entropy transformation, its vector
process is mixing and has entropy rate zero.  The displayed R-908 block
bound follows from `I(X^N;Y^N)<=H((X,Y)^N)<=H(Q^N)=o(N)`.  This section is
correct and makes no higher-order-mixing inference.

The odometer alternating-bit and Sturmian `N+1`-word examples are also
correctly scoped as nonmixing preliminaries.  The Sturmian coding is
aperiodic and has block entropy at most `log(N+1)`.

### 4.2 Additive reused root

For

```text
zeta_j=sqrt(theta)S+sqrt(1-theta)U^(c_j)R,
```

mixing and the escape of `c_j` and all differences give the claimed weak
limit, norm limit and tail Gram.  A length-`N` Schur pair reads one `S`
interval and three `R` intervals, so the uniform `4H(P_[0,N))` bound is
valid.  The report correctly says that this is additive and repeats the
same physical `S` endpoint.

### 4.3 Centering and full separation

For `B_0=B-E B`, mixing gives

```text
S U^(c_j)B_0 ->0 weakly,
<S U^(c_i)B_0,S U^(c_j)B_0>
 =<B_0,U^(c_j-c_i)B_0> ->0.                            (4.1)
```

Thus centering removes the elementary constant spectral source.  The
near-literal rows all have first endpoint zero, so three rows cannot have
six pairwise-separated physical centers.  These are genuine and explicitly
recorded failures; R-908 does not claim that repairing both retains a
strict tail.

The four-edge sign identity in primary (3.13) is an exact pointwise
identity.  Its validity does not repair the two failed active hypotheses.

### 4.4 Raw below-gap incidence

If the six endpoint centers are pairwise more than `3N` apart, the six
length-`N` physical intervals are disjoint.  Equality `c+t=c'+t'` would
give `|c-c'|<N`, a contradiction.  Hence the `3N` packet occurrences use
`6N` different raw sites and form a matching.  Every direct endpoint
alignment requires a center-difference shift of magnitude greater than
`3N`, outside the observed anchor block.  The primary matching lemma and
its warning about exchanging the block/gap limits pass the hostile audit.

---

## 5. Minimum repair prescription

The smallest sound repair is:

1. Replace primary lines 360--363 by the pairwise calculation (3.2)--(3.4),
   explicitly saying that no joint iid limit is asserted.
2. Replace checker lines 137--161 by either a symbolic pair-moment check or
   the non-iid pairwise-product perturbation (2.3).  The iid table may remain
   only if labelled an auxiliary example, not the dynamical limit forced by
   mixing.

No other proof step needs to change.  After that repair the natural audit
verdict for the scoped R-908 firewall would be `PASS`.  Since the primary
files are frozen and were not modified under this task, the present formal
verdict remains **FAIL AS WRITTEN**.

---

## 6. Final ledger

```text
primary checker and manifest execute                              PASS
mixing zero-entropy BSC firewall                                  PASS
odometer and Sturmian scope                                       PASS
additive fixed-reader reused-root firewall                        PASS
near-literal weak limit and strict tail Gram                      PASS
near-literal Schur covariance from pair moments                   PASS
uniform positive one-site MI without conditional independence     PASS
four-interval moving o(N) entropy bound                           PASS
exact scalar sign-cycle identity                                  PASS
centering collapse                                                PASS
repeated-endpoint/full-separation failure                         PASS
below-gap raw matching lemma                                      PASS
all no-counterexample/open-gate reservations                      PASS

conditional iid remote-B limit from twofold mixing                FAIL
primary checker as verification of that dynamical iid limit        FAIL

R-908 as written                                                   FAIL
R-908 core firewall after the minimum repair                       PASS
G_R908 centered-separated-packet bounded reuse                     OPEN
G_2 / triple mixing                                                OPEN
universal finite-order mixing                                      OPEN
same-one-T graph counterexample                                    NONE
```
