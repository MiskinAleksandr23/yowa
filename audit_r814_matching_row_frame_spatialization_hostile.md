# Hostile audit of R-814: matching-row frame spatialization

## 0. Verdict

**PASS / FRAME NORMALIZATION CLOSED, PHYSICAL PATH OPEN.**  The frozen
R-814 primary report, checker, and manifest have their advertised hashes.
The current-mass orthogonalization, multiplier estimate, scaled Naimark
block, fixed-catalogue common law, Bernoulli response `2`, finite-row
commutator `0`, and conditional-correlation jump `0 -> 1` are correct.

No primary repair is required.  R-814 removes the frozen/current atom-mass
mismatch for one already frozen finite continuity-set catalogue.  It does
not give moving-table uniformity, identify the selected mirror residual
with an actual conditional-projection commutator, control the covariance,
completion, or later-tail errors, prove response-specific `rho->0`, close
the matching-row sector, or prove multiple mixing.

---

## 1. Current masses and exact frame repair

For disjoint current atoms of masses `q_(gamma,d)>0`, set

```text
e_(gamma,d)=chi_(gamma,d)/sqrt(q_(gamma,d)),
h_(gamma,d)=chi_(gamma,d)/sqrt(p_gamma^g).
```

The `e_gamma` are orthonormal and

```text
h_gamma=sqrt(q_gamma/p_gamma^g)e_gamma.
```

Therefore, in this orthonormal basis,

```text
E_d=sum_gamma |e_gamma><e_gamma|,
S_d=sum_gamma (q_gamma/p_gamma^g)|e_gamma><e_gamma|,
||S_d-E_d||=max_gamma |q_gamma/p_gamma^g-1|.        (1.1)
```

If `p_gamma^g>=delta` and
`eta_d=max_gamma|q_(gamma,d)-p_gamma^g|`, then (1.1) is at most
`eta_d/delta`.  Portmanteau supplies `eta_d->0` only after the finite atoms
have been fixed as continuity sets on the already chosen common row
subsequence.  Finiteness turns the individual convergences into a maximum.
Nothing here licenses a supremum over marks, rows, or tails chosen later.

For a single normalized multiplier, late rows have `q>=delta/2`, and the
derivative of `t^(-1/2)` gives

```text
|p^(-1/2)-q^(-1/2)|
 <=sqrt(2) delta^(-3/2)|p-q|.                      (1.2)
```

Telescoping a fixed ordered monomial and summing a fixed finite weighted
catalogue yields `o(1)` with every phase, inverse shift, reader order, and
tail left in place.  The needed uniform operator/vector bounds are part of
the frozen bounded catalogue.  R-814 does not apply this estimate to a
catalogue selected after `d`.

---

## 2. Naimark and conditional-expectation typing

Put

```text
c_d=max(1,||S_d||),              A_d=S_d/c_d.
```

On the atom span, `0<=A_d<=E_d` and

```text
1<=c_d<=1+eta_d/delta.
```

Since `A_d` and `E_d-A_d` commute, the block

```text
Pi_d=[ A_d                    sqrt(A_d(E_d-A_d)) ]
     [ sqrt(A_d(E_d-A_d))     E_d-A_d             ]          (2.1)
```

is self-adjoint and idempotent.  For the first-copy isometry `J`,

```text
J^*Pi_dJ=A_d,                 S_d=c_d J^*Pi_dJ.     (2.2)
```

For one atom with eigenvalue `a in [0,1]`, its `2 x 2` block is

```text
[ a              sqrt(a(1-a)) ]
[ sqrt(a(1-a))   1-a          ].                  (2.3)
```

In the standardized indicator basis of a two-point fibre with probabilities
`(a,1-a)`, (2.3) is the conditional expectation which forgets that fibre.
Taking the direct sum over atom labels proves the stated CE realization of
`Pi_d` (with the evident degenerate interpretation when `a` is `0` or `1`).

There is an important scope point, already present in R-814.  The
first-copy compression isometry `J` is not asserted to be a unital Markov
factor embedding, the scalar `c_d` is retained, and the ancillary fibre is
not a literal unweighted graph row.  Thus (2.2) is an exact *scaled
Naimark compression whose dilating projection is a CE*; it is not the
missing common physical reader path.  Nor is `Pi_d` either of the two
reader-order projections.  With these qualifications the primary
"Markov/Naimark" wording is mathematically sound.

---

## 3. The fixed decorated common law

Before taking either marginal reader limit, both orientations are functions
of one physical source point.  After freezing all finitely many bounded
coordinates used by the two responses, the pushforward

```text
Lambda_d=(Id,G_d^P,G_d^Q)_*mu                     (3.1)
```

is a canonical same-source joint law.  Compact ranges, or tight compact
models followed by fixed truncation, give a common subsequential limit.
By recording the bounded response values themselves as decorated
coordinates, every fixed mixed response monomial is continuous on that
finite decoration and passes to the limit.  Finite discrete hard labels,
or their already fixed continuity-set approximants, pass at the same time.

The quantifier order is essential:

```text
freeze bounded finite P/Q decorations
 -> choose one common subsequence
 -> pass fixed mixed moments.                       (3.2)
```

It supplies no single subsequence uniform over a normalized tail or
catalogue chosen after the matching row.  Separate WOT limits of the two
marginals also do not determine (3.1): different couplings have the same
marginals and different full-top covariance.  A relative product keeps
only the conditional-mean term and can delete
`E[m Cov_C(X,Y)]`.  Hence the available common probability law does not
yet give the response-preserving pair of conditional projections demanded
by R-751.

---

## 4. Literal finite graph projections

On a finite graph law `(Id,G_d)_*mu`, the complete anchor determines the
remote tuple.  Its sigma-field is the full sigma-field on that graph, so
the anchor conditional expectation is the identity.  On the joint finite
graph law, two projections defined only from these complete invertible
anchors both collapse to `I`; their commutator is zero and their residual
conditional maximal correlation over the anchor is zero.

This does not kill a selected first-order mirror coefficient.  The latter
keeps only two corners of a complete sorting zero-loop and generally has
different output vectors and normalized tails.  Turning it into
`P_AP_B-P_BP_A` requires the omitted intermediate vertices.  Conditional
expectations and their operator-norm correlations are also not continuous
under weak graph convergence, so the finite identity cannot simply be
passed through the synchronized moving response.

---

## 5. Bernoulli matching-row firewall

Let `T` be the two-sided Bernoulli shift on independent sign tracks `d,f`.
For

```text
D_n=U^n d,                   u_n=U^n f,
h^P=df,                      h^Q=-U^(-1)(df),

K_n^P=P_0 M_(D_n)U^nP_top,
K_n^Q=P_0 M_(D_n)U^(n+1)P_top,                     (5.1)
```

the tails are centered, norm one, and full top.  Direct substitution gives

```text
K_n^P h^P=u_n,              K_n^Q h^Q=-u_n,
<u_n,K_n^P h^P>-<u_n,K_n^Q h^Q>=2.                (5.2)
```

The four-valued current hard label has exact mass `1/4`, so the frame
normalization defect is zero.  Meanwhile the complete-anchor projections
on the finite graph path are identities, hence their commutator is zero.
This proves that the selected two first-order coefficients are not a soft
algebraic rewriting of the completed projection commutator.

For the common law

```text
Lambda_n=(Id,T^n,T^(n+1))_*mu,
```

mixing applied to `F . U^n(G . UH)` gives

```text
Lambda_n -> mu(dx)(Id,T)_*mu(dy,dz),     z=Ty.      (5.3)
```

Each reader marginal is product.  In the common limit, however,
`sigma(x,y)=sigma(x,z)` because `T` is invertible.  With
`R=sigma(x)` and these two equal full fields `A=B`,

```text
rho(A,B|R)=||I-P_R||=1,              [P_A,P_B]=0.  (5.4)
```

At every finite graph row `sigma(x)` is already full, so both conditional
residual spaces vanish and `rho_n=0`.  Thus the claimed jump

```text
rho_n=0 for all n,                  rho_limit=1      (5.5)
```

is exact.  It shows that product one-reader marginals and finite-row anchor
degeneracy do not imply the response-specific decay required on the common
limit.

The construction matches the analytic operator shape
`P_0 M_D V P_top h`, uses literal powers and fixed bounded colors, and
tests the proposed soft inference.  It does not realize the incidence,
critical-matching, persistence, hard-mark chronology, or complete response
catalogue of R-767.  R-814 explicitly calls it an analytic typing stress,
not a realization of the full compiler and not a graph counterexample.

---

## 6. Audit ledger

```text
primary report/checker/manifest hashes;                         PASS
finite continuity-set mass convergence and quantifiers;        PASS
exact frame spectrum and eta/delta bound;                       PASS
individual multiplier and finite response error;               PASS
scaled Naimark projection block;                                PASS
CE realization on atom-dependent ancillary fibres;              PASS
nonliteral/non-Markov-compression caveat;                        PASS
fixed decorated common same-source law;                         PASS
moving-tail/common-subsequence limitation;                      PASS
finite graph anchor projection degeneracy;                      PASS
Bernoulli selected response 2 versus commutator 0;               PASS
joint limit z=Ty and conditional rho 0 -> 1;                     PASS
R-767 analytic-stress-only scope;                               PASS

whole moving-table normalization;                              OPEN
response-preserving P/Q projection path;                        OPEN
covariance/completion/later-tail release;                       OPEN
response-specific rho decay;                                   OPEN
matching-row sector / multiple mixing;                          OPEN
material flaw requiring primary repair;                        NONE.
```

## Frozen primary bundle

```text
r814_matching_row_frame_spatialization_attack.md
verify_r814_matching_row_frame_spatialization_attack.py
matching_row_frame_spatialization_r814.sha256
```
