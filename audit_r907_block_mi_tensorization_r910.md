# R-910: independent hostile audit of frozen R-907

## 0. Verdict

**PASS AS SCOPED / THE TOTAL-CORRELATION IDENTITY AND ALL SIGNS ARE
CORRECT / A FROZEN STRICT TRIPLE REALLY HAS BLOCK MUTUAL INFORMATION
TENDING TO INFINITY, BUT AT ZERO RATE / THAT ERGODIC ARGUMENT HAS NO
LEGAL UNIFORM MOVING-TRIPLE DIAGONAL / THE COUNTABLE-PRODUCT FIREWALL IS
A MIXING ZERO-ENTROPY SCALAR SYSTEM AND DOES SATURATE THE REDUNDANCY
BOUND / ITS ROW INDEX IS NOT A POWER OF THE SCALAR GENERATOR / THE
FIXED-READER TEMPORAL-REDUNDANCY DEFICIT, `G_2`, TRIPLE MIXING, AND THE
UNIVERSAL ROKHLIN IMPLICATION REMAIN OPEN.**

This audit independently checked the frozen R-907 report and checker.  It
did not edit either primary file.  The report is mathematically sound with
the scope it explicitly states.  In particular, R-907 is a reduction and a
firewall, not a proof of its displayed gate (0.8) and not a counterexample.

The only positive theorem new to R-907 is the fixed-process statement

```text
for every sufficiently late fixed triple with nonzero Schur covariance,
I(X_[0,N);Y_[0,N)) -> infinity, but I(X_[0,N);Y_[0,N))/N -> 0.          (0.1)
```

It does not provide a lower rate uniform over triples whose physical gaps
grow with `N`.

---

## 1. Frozen provenance and executable checks

The primary manifest
`block_mi_tensorization_attack_r907.sha256` has SHA-256

```text
846790ebca0506ff32303468e07c68a6764008b6f1c4e48ef41b64c0c645a37b.
```

It freezes

```text
7d77caaf6c2fdbf1c74da041883ea1bbf54bd4994fdd34f773d040b81181f8d2
  r907_block_mi_tensorization_attack.md

e03f5b135afcfdd73eae366a08e2d274fef0ff2b3d751a4544a822e7c1af4bb3
  verify_r907_block_mi_tensorization_attack.py.
```

The primary manifest and every direct dependency in it pass
`sha256sum -c`.  The primary checker prints

```text
R-907 exact finite checks: PASS
Fixed-triple MI divergence without a rate: PROVED analytically
Moving fixed-reader redundancy deficit: OPEN.
```

The independently audited R-904 dependency also remains frozen: its R-906
audit manifest has SHA-256

```text
e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5.
```

The R-910 checker does not call the primary Python checker as a substitute
for an audit.  It separately tests a nonuniform rational block law, the
total-correlation formula and its data-processing bounds, the causal
chain inequality, an iid correlated-pair KL family, the exact common-root
Schur moments and screening inequality, and the six-role proper-face code.

---

## 2. Exact total-correlation identity

For finite-alphabet words `X^N`, `Y^N`, and `W_t=(X_t,Y_t)`, let

```text
TC_N(Z)=sum_(t<N) H(Z_t)-H(Z^N).                         (2.1)
```

Direct expansion gives

```text
I(X^N;Y^N)
 =sum_(t<N) I(X_t;Y_t)-TC_N(X)-TC_N(Y)+TC_N(W).          (2.2)
```

There is no independence assumption in (2.2).  For a stationary frozen
triple the synchronous mutual information is constant, so with

```text
Omega_N=TC_N(X)+TC_N(Y)-TC_N(W)                          (2.3)
```

one obtains exactly

```text
I(X^N;Y^N)=N I(X_0;Y_0)-Omega_N.                         (2.4)
```

The signs in R-907 are correct.  Also, the relative-entropy form of total
correlation and coordinatewise projection imply

```text
TC_N(W)>=TC_N(X),
TC_N(W)>=TC_N(Y),
Omega_N<=min(TC_N(X),TC_N(Y)).                           (2.5)
```

Nonnegativity of the left side of (2.4) gives the sharp general bound

```text
Omega_N<=N I(X_0;Y_0).                                  (2.6)
```

Thus R-907 correctly identifies the missing assertion as a linear deficit
from (2.6), not as a generic Shannon inequality.

The causal estimate in R-907 is also valid.  Writing
`W_<t=(X_<t,Y_<t)`, the chain rule and projection give, term by term,

```text
I(X^N;Y_t|Y_<t)
 >=I(X_t;Y_t|X_<t,Y_<t),

I(X^N;Y^N)
 >=sum_(t<N) I(X_t;Y_t|W_<t).                           (2.7)
```

The interaction-information identity

```text
I(X_t;Y_t)-I(X_t;Y_t|W_<t)
 =I(X_t;W_<t)-I(X_t;W_<t|Y_t)                           (2.8)
```

has no useful fixed sign.  Hence unconditional one-site information does
not imply a positive density of conditional innovations.

---

## 3. Frozen-triple KL divergence

Fix a late triple for which the Schur covariance is nonzero.  Let `Q` be
the stationary joint law of `(X,Y)` and let

```text
R=Law(X) tensor Law(Y).                                  (3.1)
```

Both laws are mixing and therefore ergodic: `Q` is a factor of the mixing
scalar action, and `R` is the product of two mixing marginal factors.  A
bounded one-site covariance score has different expectations under `Q`
and `R`.  Birkhoff's theorem therefore produces first-`N` events `E_N`
with

```text
q_N=Q_N(E_N)->1,               r_N=R_N(E_N)->0.          (3.2)
```

Because `R_N` is exactly the product of the two `N`-block marginals,

```text
I(X^N;Y^N)=D(Q_N||R_N)
            >=d_bin(q_N||r_N).                          (3.3)
```

The final quantity tends to infinity.  One clean bound is

```text
d_bin(q||r)
 >=q log(1/r)-h_bin(q),                                  (3.4)
```

whose right side diverges under (3.2).  This validates the full-sequence
claim in R-907.  Monotonicity of finite-block relative entropy under
deletion is true as stated, although (3.2)--(3.4) already prove the limit.

At the same time, all three finite processes `X`, `Y`, and `(X,Y)` are
factors of a zero-entropy action, and hence

```text
N^(-1) I(X^N;Y^N)
 =N^(-1)[H(X^N)+H(Y^N)-H(X^N,Y^N)] ->0.                 (3.5)
```

There is no contradiction: a nonnegative sequence may diverge
sublinearly.

The hypothesis "fixed late triple" matters.  R-904 chooses, for each
block length `N`, a later triple whose six physical reader intervals are
separated on the `N` scale.  Birkhoff's threshold in (3.2) depends on the
frozen joint law.  Freezing a triple and taking `N` to its threshold can
violate the below-gap condition; replacing it by a later triple replaces
the joint law and its threshold.  Qualitative ergodicity provides no
uniform diagonal.  R-907 handles this quantifier correctly.

The phrase "no uniform rate is available" must be read in this precise
sense: no such rate follows from the audited qualitative inputs.  R-907
does not claim an impossibility theorem after adding the still-unused
literal fixed-reader graph provenance.

---

## 4. Zero entropy, prediction, pairwise mixing, and finite codes

For any fixed finite-alphabet factor `W` of a zero-entropy invertible
system,

```text
h(W)=H(W_0|W_-1,W_-2,...)=0.                             (4.1)
```

Finite conditional entropy zero makes `W_0` measurable with respect to
the full process past, and finite-past martingale predictors converge to
it.  R-907 is correct that this points toward screening, not toward a
uniform positive innovation.  Nothing in zero entropy supplies a
prediction radius uniform over the moving family of triples.

For fixed `N`, twofold mixing does make every selected pair among the six
finite role blocks arbitrarily close to product when their physical
centres separate.  It does not control their six-way law.  The code in
R-907 is exact: for five independent uniform vectors in a binary linear
code `C_N`, defining the sixth as their sum makes every five-role face
product-uniform, preserves one constraint at every coordinate, and has
joint entropy only `5 dim(C_N)`.  Taking `dim(C_N)=o(N)` therefore defeats
any inference from proper-face independence to linear joint entropy.

The rectangle-cycle calculation is likewise correct.  For sign
coboundary edges `E_q(t)=C_t C_(t+q)`, all four-edge rectangle products
are one, while

```text
H((E_q)_[0,N))<=2H(C_[0,N))=o(N)                        (4.2)
```

uniformly in `q`.  This only blocks a cycle-identity-only proof; the model
does not have the strict Gram tail, exactly as R-907 says.

Section 7.1 is appropriately limited.  The superlacunary thinning and raw
matching observation obstruct bounded-reuse endpoint packings; they are
not presented as a theorem ruling out every unbounded adaptive packing.

---

## 5. Countable-product scalar firewall

Let `(Z,nu,S)` be an atomless mixing zero-entropy system and let

```text
T=product_(r>=0) S                                      (5.1)
```

on the countable Cartesian product.  This is one scalar `Z` action.
R-907's two structural claims about it are valid:

1. `T` is mixing.  First prove mixing on finite-coordinate cylinder
   events using a finite product of copies of `S`, then approximate
   arbitrary measurable events by cylinders.

2. `T` has zero entropy.  Every finite measurable partition can be
   approximated in Rokhlin entropy metric by a finite-coordinate cylinder
   partition.  Such a cylinder partition lives on a finite product of
   zero-entropy systems and has entropy rate zero; the entropy-metric
   continuity bound then gives zero for the original partition.

Choose a fair sign `A` on coordinate zero and iid coordinate copies of a
biased sign `B_l`, `E B_l=rho`, for `l>=1`.  With

```text
zeta_l=A B_l,                   theta=rho^2,              (5.2)
```

one has exactly

```text
E zeta_l=0,
||zeta_l||_2=1,
<zeta_l,zeta_m>=theta                         (l!=m),
zeta_l ->rho A weakly,
||rho A||_2^2=theta.                                    (5.3)
```

The weak convergence follows because the bounded sequence
`A(B_l-rho)` is orthogonal in `L2`.

For distinct `i,j,k`, put

```text
X=zeta_i,
Y=zeta_k-theta zeta_j.
```

The exact covariance is

```text
Cov(X,Y)=rho^2(1-rho^2)=theta(1-theta)>0.                (5.4)
```

For every block length, conditioning on `A^N` separates the coordinate
sets used by the two sides:

```text
X^N independent Y^N given A^N.                          (5.5)
```

The Markov chain `X^N--A^N--Y^N` therefore yields

```text
I(X^N;Y^N)<=I(X^N;A^N)<=H(A^N)=o(N),                    (5.6)
```

uniformly in distinct row labels.  Since the one-site law is the same for
all distinct triples and (5.4) is nonzero, its one-site MI is one fixed
positive number.  Combining (2.4) with (5.6) gives

```text
Omega_N=N I(X_0;Y_0)-o(N),                              (5.7)
```

so the generic redundancy bound is asymptotically saturated.

This firewall is not a counterexample to the graph problem.  The label
`l` chooses an independent product coordinate; it is not a scalar time of
`T`, and no fixed centered readers `phi,psi` at fully separated scalar
powers are produced.  R-907 explicitly preserves this firewall.

The near-literal common-endpoint model in section 8.1 is also correctly
labelled.  Its Gram and Schur formulas are asymptotic along separated
shifts, not asserted to be exact at finite rows.  It uses a biased second
reader and repeats the first endpoint, so it violates centeredness and
full physical separation.  It is diagnostic only.

---

## 6. Final dependency ledger

The audited implications are

```text
R-904 fixed finite palette + six-interval moving o(N) bound;       PASS
exact total-correlation identity and sharp redundancy ceiling;     PASS
fixed strict triple -> block MI diverges sublinearly;               PASS
generic scalar firewall -> no law-only linear release;              PASS
literal fixed-reader, fully separated chronology ->linear release; OPEN
linear release ->strict G_2 contradiction;                          CONDITIONAL
strict G_2, triple mixing, higher gates, universal theorem;         OPEN
```

Accordingly, the correct audit verdict is **PASS**, with no upgrade of the
global theorem status.
