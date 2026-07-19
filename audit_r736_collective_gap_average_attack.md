# Hostile audit of R-736: collective one-`T` gap averages

## 0. Verdict

**ACCEPT, with one binding notation qualification.**  The frozen R-736
Blum--Hanson estimate, compact-family uniformity, Bernoulli moving-test
stress, operator-norm claim, and R-445 scope ledger are correct.

The qualification concerns the overloaded symbol `H_d` in Section 5.2.  To
type that section literally, write

```text
mathcal H_d =the depth-d hierarchy Hilbert space,
h_d in mathcal H_d =the selected response vector,
I_d:mathcal H_d ->mathcal H_infinity,
C=closure{I_d h_d:d>=1}.                             (0.1)
```

The compact set in R-736 (5.4) is the closure of the displayed **response
vectors**, not the closure of the images of the entire spaces
`I_d(mathcal H_d)`.  The proof immediately following (5.4), the lower bound
(5.6), the stress comparison, and Section 5.3 all use the vector-family
reading (0.1).  With this harmless but mandatory disambiguation, the
compactness/tightness argument is sound.

The theorem does not close the origin bridge.  It proves

```text
fixed or uniformly Rajchman moving tests -> collective average decay;
arbitrary bounded moving tests           -/-> uniform decay;
R-445 beta -> compact/tight typed CI family remains OPEN.       (0.2)
```

The Bernoulli construction is an exact one-transformation implication
stress, not a nonproduct PI cluster and not a counterexample to multiple
mixing.

---

## 1. Frozen inputs

The audited frozen files are

```text
42d9c7d0d30f4186e2c541a04b0a4f754a4b7d2f039440bcf3e940d1ed2a5804
  collective_gap_average_attack_r736.md

67100fcaf437f5dd3553bf5fc13cc0d8814fedea3994c5c44262b0c954cd6f04
  verify_r736_collective_gap_average_attack.py

8a8c83b3db4a04112d67e6f7d2edc42c1cd8e4fad78d879911d37b28471defab
  collective_gap_average_attack_r736.sha256
```

The R-736 manifest/checker and the frozen R-730, R-732, and R-733
primary/audit dependencies all pass.  This audit leaves the frozen R-736
files untouched.

---

## 2. The Blum--Hanson split is exact

R-730 supplies distinct word times and the signed-gap multiplicity

```text
M_d(g)=#{(u,v):s_v-s_u=g}<=N_d,
N_d=r^d.                                              (2.1)
```

For

```text
A_d=N_d^(-1)sum_u U^(s_u)                            (2.2)
```

and `f` in the centered Koopman space, unitarity gives

```text
||A_df||_2^2
 =N_d^(-2)sum_g M_d(g)<U^g f,f>.                    (2.3)
```

Taking absolute values only for the estimate, the at most `2H+1` signed
gaps with `|g|<=H` cost

```text
[(2H+1)/N_d]||f||_2^2.                              (2.4)
```

The remaining multiplicities have total at most `N_d^2`, so they cost the
displayed far autocorrelation supremum.  This proves frozen (0.2).  No
positivity of individual correlations and no mixing rate are used.

For one fixed centered `f`, mixing first chooses `H` and then `d`; hence
`A_df->0`.  This is strong operator convergence, not norm convergence.

For a bounded family `K`, the same proof is uniform precisely when

```text
omega_K(H)
 =sup_(f in K,|g|>H)|<U^g f,f>| ->0.                (2.5)
```

A finite norm net in one fixed Koopman Hilbert space gives (2.5), because

```text
|<U^g f,f>-<U^g h,h>|
 <=||f-h||(||f||+||h||)                             (2.6)
```

uniformly in `g`.  Therefore the uniform compact-family conclusion and the
compact-operator consequence `||A_dL||->0` are correct.

---

## 3. Majority anti-concentration and telescoping

Let `I` and `I+t` be odd intervals of length `L`, with `k=|t|<=S<L` and
overlap length `n=L-k`.  Write their sums as `C+B_0` and `C+B_1`.  If the
two majority signs differ, then `|C|<=k`.  The overlap walk has at most
`2k+1<=2S+1` relevant lattice values, each of probability at most
`n^(-1/2)`.  Hence

```text
P(M_(I+t)!=M_I)
 <=min(1,(2S+1)/sqrt(L-S)),                          (3.1)

||U^tM_I-M_I||_2
 <=2 sqrt((2S+1)/sqrt(L-S)).                        (3.2)
```

The central atom bound is safe for every parity of the overlap length; the
oddness is needed only to remove ties in each full majority block.

For `q` disjoint original blocks, multiplication by all the other sign
factors preserves `L2` norm.  The deterministic telescoping identity gives

```text
||U^t product_a M_(I_a)-product_a M_(I_a)||_2
 <=2q sqrt((2S+1)/sqrt(L-S)).                       (3.3)
```

No independence of the shifted blocks is used.  Original disjointness is
used only to make the product centered with norm one.

The length condition

```text
sqrt(L-S)>=4q^2(2S+1)/eta^2                         (3.4)
```

makes (3.3) at most `eta`, exactly as claimed.

---

## 4. Exact high Walsh degree and the operator norm

Each centered block-majority sign has a Walsh expansion with no constant
term.  Since the `q` original blocks are disjoint, every monomial in their
product meets every block and has degree at least `q`.  Therefore

```text
P_(<=K)F_(q,L)=0                       when K<q.     (4.1)
```

For an arbitrary finite time set `{n_1,...,n_N}`, anchor at `n_*` and put
`S_*=max_j|n_j-n_*|`.  Equations (3.3)--(3.4) give

```text
sup_j||U^(n_j)F-U^(n_*)F||_2<=eta.                  (4.2)
```

The average has positive coefficients summing to one, so

```text
||N^(-1)sum_j U^(n_j)F-U^(n_*)F||_2<=eta,
||N^(-1)sum_j U^(n_j)F||_2>=1-eta.                  (4.3)
```

As `eta` is arbitrary and the average is a contraction, its operator norm
is exactly one.  Choosing `q>K` proves the same norm-one statement after
restricting the domain to the orthogonal complement of every fixed Walsh
degree-`<=K` sector.

There is no conflict with Section 2: the almost invariant `F` is freshly
chosen from the finite time set and changes with depth.  The family is
bounded in both `L2` and `L-infinity`, but it is not norm precompact and has
no uniform Rajchman autocorrelation envelope.

The companion checker independently enumerates the small majority cases,
computes the Walsh transform of a product of disjoint majorities, and tests
the exact telescoping/length constants.

---

## 5. Normalization firewalls

R-736 uses the convex average

```text
N_d^(-1)sum_u U^(s_u),                              (5.1)
```

whose coefficient `ell1` mass is one.  It does not estimate the hierarchy
CLT synthesis `N_d^(-1/2)sum_u`, and it does not directly estimate the
physical pair endpoint with normalization `N_d^(-R)`.  Multiplying (5.1) by
`sqrt(N_d)` would destroy the asserted contraction and the right side of the
Blum--Hanson bound.  The frozen report states this distinction explicitly.

---

## 6. Exact relation to R-445

For one fixed clipping level, R-445 proves

```text
||Pi_(role-top)H_d||_2>=tau^2/(4sigma),              (6.1)
<H_d,Y_d>>=tau^2/2,
Y_d=B_[d]y.                                          (6.2)
```

The second inequality follows from R-445's projection coefficient
`a_(d,L)>=1/2` and `||Y_d||_2^2=tau^2`.  Thus R-736 correctly distinguishes
the full ledger from its coarser Hilbert/top/bounded consequences.

The direction `Y_d` repeats one word address across all remote roles.  It is
a common-word collision/diagonal statistic, not a complete-injective pair
arm with `2R` distinct occurrences.  The base payload `y=Cf` also need not
have bounded local tensor/projective complexity.  Therefore (6.2) does not
enter R-733.

The Bernoulli product

```text
R_d(x_1,...,x_s)=product_j F_d(x_j)                 (6.3)
```

shows only that a bounded unit full role-top vector can have arbitrarily
large cell degree in every role.  It uses product role copies of the same
Bernoulli system; it is not asserted to be the actual regression of a bad
marked row.  Since the Bernoulli shift mixes of all orders, this is not a PI
off-diagonal counterexample.  The frozen report keeps both firewalls.

Accordingly the exact status is

```text
R-445 positive common-word diagonal slice:             PROVED;
R-445 positive bounded-complexity CI pair slice:        OPEN;
bounded role-top norm alone -> bounded cell degree:     FALSE. (6.4)
```

---

## 7. Compactness, degree tightness, and equivariance

Use the notation repair (0.1).  If `P_K->I` strongly on the common
inductive-limit space and `C=closure{I_dh_d}` is norm compact, a finite-net
argument gives

```text
sup_(h in C)||(I-P_K)h||_2->0.                       (7.1)
```

If `||h_d||>=c`, one fixed `K` then retains norm at least `c/2`.  This is
uniform cell-degree tightness.  The high-degree Bernoulli sequence is a
bounded noncompact family for which (7.1) fails.

If nested physically typed local-projective dictionaries are norm dense in
the selected degree-`K` sector, compactness of `P_KC` lets one approximate
the entire family at one finite dictionary index.  A contractive quadratic
arm form on the unit ball changes by at most `2delta`.  This correctly yields
a depth-independent complexity bound **after** positive physical arm
provenance and CI typing have separately been supplied.

Cross-depth compactness yields uniform Rajchman control only under an
additional representation type:

```text
I_d U_d=U I_d                                        (7.2)
```

for one common mixing Koopman unitary `U` on the common centered space.
Then the compact embedded response family is a compact subset of one fixed
mixing representation and Section 2 applies.  Without (7.2), arbitrary
isometric identifications transport neither spectral measures nor Fourier
indices; uniform Rajchman decay remains a separate hypothesis.  R-736
states exactly this equivariance firewall.

Compactness cannot create a complete-injective rectangle, repair the
common-word collision in `Y_d`, or supply the physical `N_d^(-R)` arm
normalization.  Hence the five-item package in frozen (5.9) is sufficient
but is not derived from `beta`.

---

## 8. Reproducibility and final scope

The hostile checker verifies:

1. frozen hashes, manifests, and upstream R-730/R-732/R-733 audits;
2. the exact signed-gap near/far Blum--Hanson ledger;
3. compact-family finite-net autocorrelation control;
4. majority anti-concentration for positive and negative shifts;
5. product telescoping, exact centering, and the high-degree Walsh support;
6. the norm-one finite-average conclusion and fixed-degree restriction;
7. convex versus CLT/pair normalization;
8. the notation repair (0.1), common-space projection tightness, and
   Koopman-intertwining firewall;
9. the exact R-445 diagonal-versus-CI scope markers.

Status: hostile audit completed; R-736 accepted with the notation
qualification (0.1).  Collective decay is proved for fixed/uniformly
Rajchman tests, while `beta`-to-compact/tight physically typed localization
remains open.
