# Independent R-756 audit: endpoint tightness and projective response

## 0. Verdict

**ACCEPT the corrected snapshot.**  The summable-total-variation fusion
criterion is valid with the memo's convention

```text
||alpha-beta||_TV=sup_A |alpha(A)-beta(A)|.
```

Its limiting marginals are honest probabilities, are projectively
compatible, and give a countably additive law supported on natural legal
branches.  The expectation loss is `2B` times this version of total
variation, and the event constant `c/(4B-c)` is correct after the retained
mean has been reduced from `c` to `c/2`.

Proposition 2.2 is also valid.  On each countable discrete prefix space,
uniform tightness gives a total-variation convergent subsequence; a nested
diagonal extraction gives simultaneous convergence at every fixed prefix.
Compatibility and every fixed-depth response inequality then pass to the
limit.

The compact binary spike has mean one under its separately chosen depth
laws, total-variation projection defect one, and no branch can meet its
support twice.  The Bernoulli majority kernel and the superincreasing
additive construction are exact.

Two scope corrections were required before acceptance.  The construction
proves the R-730 **signed-gap capacity for the main word row** on one fixed
binary additive tree; it does not prove a full R-730 proper-face-legal
hierarchy for the auxiliary payload.  Also, although the main word times
are mutually distinct, `q_d` can collide with other word histories away
from the displayed constant-one spike.  The corrected memo now says this
explicitly.  Neither fact changes

```text
s_(1^d)(epsilon)=q_d
 iff epsilon=(0,...,0,1),
```

or the finite scalar `K_d=gamma_N J_d`; both facts prevent promotion of that
scalar to the genuine deleted R-425/R-749 endpoint.

No proof or counterexample for multiple mixing follows.

Audited snapshots:

```text
900c6679217b5f9a64e88233264ad704a56775f76d380e667dddf7abdf312696  r756_endpoint_tightness.md
7d5557e6538d71a94fd85b5012d1ed5aef59bc9c2b16e5d27952d05d02f5b2c3  verify_r756_endpoint_tightness.py
```

---

## 1. Summable-TV projective fusion

For `ell>j`, write

```text
rho_(ell,j)=(pi_(d_j))_*mu_ell.
```

Pushing the adjacent defect at level `i` down to `d_j` contracts total
variation.  Hence

```text
||rho_(ell+1,j)-rho_(ell,j)||_TV<=epsilon_ell
```

and the triangle inequality gives the displayed tail bound in the primary
memo.  Summability makes `(rho_(ell,j))_(ell>j)` Cauchy in total variation.
The space of finite signed measures is complete in that norm, total mass is
continuous, and the positive cone is closed, so its limit `nu_j` is a
probability.  The same estimate gives

```text
||nu_j-mu_j||_TV<=sum_(i>=j)epsilon_i.
```

Finite-level projection identities are exact before the limit and pushforward
contracts total variation, so the `nu_j` are compatible.

The coordinate spaces are countable discrete, hence standard Borel.
Kolmogorov extension therefore gives a probability on `N^N`.  At every
selected depth its prefix belongs to `L_(d_j)` almost surely; the intersection
of these countably many probability-one events still has probability one.
Prefix closure then puts every intermediate prefix in its legal set.  This
justifies the claimed support on infinite legal branches.

For the stated convention and `|f|<=B`, the sharp general estimate is

```text
|int f d(alpha-beta)|<=2B||alpha-beta||_TV.
```

Since the defect tail tends to zero, the limiting response is at least
`c/2` for all large `j`.  If `X=Re K`, `X<=B`, and `E X>=c/2`, then for
`E={X>=c/4}`,

```text
c/2 <= B P(E)+(c/4)(1-P(E)),
```

so

```text
P(E)>=c/(4B-c)>0.
```

Every tail union of the selected events has at least this mass.  Continuity
from above gives the same lower bound for their limsup.  No independence or
interchange of limits is used.

---

## 2. Finite simultaneous response and diagonal tightness

For a fixed prefix length `k`, let `rho_L^k` be the `k`-marginal of
`theta_L`.  Uniform tightness on the countable discrete space `L_k` makes
this family relatively compact in total variation: select pointwise limits
on its atoms, use one common finite set carrying all but `eta` mass, and
then let `eta` tend to zero.  This also proves that the limit has mass one.

Extract successively at `k=1,2,...`, and take the usual diagonal subsequence
with its `n`-th member lying in the first `n` nested subsequences.  For every
fixed `k`, the resulting marginals converge in total variation.  Projection
identities pass to their limits, so the limits are compatible.  For a fixed
selected depth `d_j`, eventually `L>=j`; boundedness of `K_(d_j)` lets (2.9)
pass through the total-variation limit.  The Kolmogorov and limsup argument
from Section 1 then applies.

The simultaneous-response hypothesis is essential here.  Tightness alone
does not control a cylinder function whose depth changes with the measure.

---

## 3. Compact spike and maximal projective defect

At depth `d`, the only point where

```text
J_d(epsilon)=1_(epsilon_1=...=epsilon_(d-1)=0, epsilon_d=1)
```

is one is `0^(d-1)1`.  Thus `mu_d=delta_(0^(d-1)1)` has mean one.  The
projection of `mu_(d+1)` to depth `d` is `delta_(0^d)`.  Two distinct point
masses have total-variation distance one under `sup_A`, proving the exact
defect.

Along a fixed infinite branch, `J_d=1` precisely when the first `1` occurs
at coordinate `d`.  There is at most one such coordinate.  Hence the limsup
is empty even though all prefix alphabets are finite and all depth laws are
tight.  This independently separates tightness from simultaneous or
projective response.

---

## 4. Majority kernel and one-transformation typing

For odd `N`, write `S=sum_w X_w`, `L=sign(S)`, and
`v=N^(-1/2)S`.  Permutation symmetry and sign symmetry give

```text
E(X_w|L)=beta_N L,       beta_N=E|S|/N,
E(v|L)=c_N L,            c_N=E|S|/sqrt(N).
```

At different Bernoulli time blocks the centered payload is independent of
the label, so both conditional projections vanish.  At the same block,

```text
||P v||_2^2-N^(-1)sum_w||P X_w||_2^2
 =c_N^2-beta_N^2
 =c_N^2(1-1/N)=gamma_N>0.
```

The labels and payloads are shifts of fixed bounded readers on finitely many
independent tracks of one Bernoulli transformation.  This verifies the
finite same-`T` claim, not endpoint provenance.

---

## 5. Superincreasing row, exact gaps, and collision scope

Fix a branch and abbreviate `P_j=P_j(epsilon_j)`.  If two signed
digit-difference vectors `delta,delta'` have the same gap, let `j` be their
largest differing coordinate.  The contribution there has magnitude at
least `P_j`, while all lower contributions have magnitude at most

```text
2(r-1)sum_(i<j)P_i
 <=2(r-1)sum_(i<j)max_epsilon P_i(epsilon)
 <P_j.
```

This is impossible, so the signed vector is uniquely recoverable.  For one
fixed vector, coordinate `j` has exactly `r-|delta_j|` ordered role pairs.
Consequently every realized gap has exact multiplicity

```text
product_j(r-|delta_j|)<=r^d.
```

The zero gap comes only from the zero difference vector, so the `r^d` main
word times are mutually distinct.  The role row itself is pairwise separated
because every nonzero role difference is an integer multiple of
`P_j(epsilon)`, which tends to infinity along `m=2j+epsilon`.

For the constant-one history, cancellation of the common `C_j` terms reduces
`s_d=q_d` to

```text
sum_(j<=d)2^(j-1)epsilon_j=2^(d-1).
```

Uniqueness of the length-`d` binary expansion proves exactly the spike
condition.

This says nothing about collisions between the auxiliary `q_d` and the
other main words.  Such collisions really occur.  With the checker's
canonical recursion at `r=2`,

```text
(C_1,C_2,C_3,C_4)=(1,5,19,65),
epsilon=(1,0,1,1),
q_4=98=s_(1,0,1,1),
s_(1,1,1,1)=103.
```

Thus the spike equivalence for the distinguished constant-one history is
still exact, while a full enlarged-family collision ledger is absent.  The
corrected primary memo now uses only the R-730 signed-gap capacity of the
main word row and explicitly refuses full proper-face legality.

---

## 6. Provenance firewall and checker coverage

The positive scalar is created by comparing a depth-dependent label time
`s_d` with an auxiliary depth-dependent payload time `q_d`.  That payload
has not been obtained from the collision-free deleted R-425 endpoint, the
completed R-749 label catalogue, or one common proper-face compiler.
Therefore the example is a finite-stage moving-reader implication stress.
The underlying Bernoulli shift mixes of all finite orders.

`verify_audit_r756_endpoint_tightness.py` independently checks:

1. the frozen corrected primary hashes and scope guards;
2. summable-TV fusion on exact rational projective laws, including the TV
   convention, tail estimate, compatibility, support, and limsup response;
3. a countable-prefix tight family with simultaneous responses and an exact
   total-variation limit;
4. the binary spike by exhaustive enumeration;
5. the majority conditional kernel by exhaustive Bernoulli enumeration;
6. actual ordered-pair gap multiplicities on nontrivial additive trees,
   the binary equality `s_d=q_d`, and an explicit off-spike auxiliary
   collision.

The checker cannot establish the open future-reader estimate,
uniform-prefix endpoint extension, CEPM, or DER.
