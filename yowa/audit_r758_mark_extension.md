# Independent R-758 hostile audit: matching marks and the protected source

## 0. Verdict

**ACCEPT after material algebraic and scope corrections.**  The corrected
memo separates the three relevant probability laws correctly:

```text
unweighted independent anchors + pair matching mark W;
the W-weighted common-label law;
one exact shared anchor with conditionally iid remote arms.
```

Only the second and third laws have immediate marked exchangeable
extensions, and they have different arm operators.  The second has
`K_d^*P_dK_d`; the third has `K_d^*K_d`.  The first gives a natural
exchangeable **edge-marked array**, not one mark fixed under all arm
permutations.  None of these identities transports the R-749 response to
the completed protected R-519 plane with the required physical payload
provenance.

The original primary had a genuine complex-orientation error in
(1.4)--(1.5): its integral was linear in the opposite variable from the
displayed Hilbert product.  The corrected report declares
`<f,g>=int conjugate(f)g` and conjugates the first factor consistently.
The ordered off-word sum is unchanged after the same correction because
the catalogue contains both `(u,w)` and `(w,u)`.

The original fixed-mark theorem treated only one rank-one atom summand.
The corrected result now covers the actual full matching kernel by a
finite `q+1`-arm obstruction and every nonempty retained matching
subkernel by a countable-extension obstruction.  It also makes explicit a
soft step which must not be hidden: posterior conditioning always absorbs
the matching factors into arm-local functions on the independent
two-anchor law.  That valid identity changes neither the law nor the
chronology; moving it to the protected exact-anchor plane is precisely the
old `G_anchor/G_chron` and payload-stability gate.

The exact majority model and all finite normalizations check out.  Its
stationary Bernoulli lift is correctly labelled an implication stress: the
same-site conditional square is not a pairwise-separated graph cluster of
the all-orders-mixing marginal.

`G_match-plane` is a convenient sufficient input for the present protected
PSD route.  It is not proved necessary and is not proved from the current
one-`T` ledger.  No proof or counterexample for the Rokhlin
multiple-mixing problem is certified here.

Corrected audited snapshots are recorded in the accompanying manifest.

---

## 1. R-749 formulas and complex orientation

Let

```text
lambda_d(dx,dy)=nu_d(dx)kappa_x(dy),
(K_df)(x)=int f(y)kappa_x(dy),
P_d=E(.|sigma(L_d)).
```

For the full finite partition, direct expansion gives

```text
rho_(d,L)=sum_gamma p_gamma
                 bar(kappa)_gamma tensor bar(kappa)_gamma,

int conjugate(f(y^0))g(y^1)d rho_(d,L)
 =<K_df,P_dK_dg>

 =int W_d(x_0,x_1)conjugate(K_df(x_0))K_dg(x_1)
       dnu_d(x_0)dnu_d(x_1).
```

The matching function

```text
W_d(x_0,x_1)=sum_gamma p_gamma^(-1)
  1_(A_gamma)(x_0)1_(A_gamma)(x_1)
```

integrates to one.  Thus it is a probability density only for the full
partition.  Restricting to `p_gamma>=delta` gives a bounded marked scalar
subsum whose integral may be below one; no joining or proper-face law is
inherited by that truncation.

With the integral coefficient

```text
a_(gamma,w)=int_(A_gamma)X_w dnu_d,
```

the convention above gives each ordered term as
`p_gamma^(-1)conjugate(a_(gamma,u))a_(gamma,w)`.  R-749 sometimes writes
the conjugate orientation.  Since the full off-word sum is over all
ordered `u!=w`, the aggregate is the same real scalar, but individual
complex polarized terms require the corrected orientation.  The primary
checker now includes a non-real finite example, so a silent return to the
old formula is detected.

---

## 2. The three laws are genuinely different

### 2.1 Weighted coarsened-label law

Choose one label `gamma` with mass `p_gamma`, then choose every complete
pair `(x_j,y^j)` independently from

```text
nu_(d,gamma)(dx_j)kappa_(x_j)(dy^j).
```

This is an exchangeable marked extension for every number of replicas.  Its
density relative to independent anchors is

```text
W_d^[n](x_1,...,x_n)
 =sum_gamma p_gamma^(1-n)product_j1_(A_gamma)(x_j),
```

and its two-arm operator after deleting anchors is exactly
`K_d^*P_dK_d`.  The common label is part of this **changed probability
law**.  Its existence says nothing about a fixed matching mark under the
original independent-anchor law.

### 2.2 Exact shared-anchor law

With one anchor `x`, the law

```text
delta_(L_d(x))(d gamma)dnu_d(x)product_j kappa_x(dy^j)
```

is also marked exchangeable.  Its directing source is `(gamma,x)`, not
`gamma` alone, and its two-arm operator is `K_d^*K_d`.  On the persistent
word sector R-747 gives

```text
Phi_d(K_d^*K_d)=0,
Phi_d(K_d^*P_dK_d)>0,
Phi_d(K_d^*(I-P_d)K_d)=-Phi_d(K_d^*P_dK_d).
```

Thus simply carrying `L_d(x)` on the exact anchor does not turn the bare
square into the grouped conditional-expectation square.  This is an
operator-identity failure, not a theorem that every possible bounded
function of the exact-anchor label has zero marked response.  The
corrected final ledger uses the narrower statement.

### 2.3 Protected completed plane

At the base R-425 row one exact time-zero anchor generates the two remote
arms.  It does not generate two independent anchors on which `W_d` is
evaluated.  At a completed hierarchy depth, R-757 supplies only a
post-limit directing source for the protected R-519 arm pair.  The deleted
external R-749 anchors and their whole-depth atom sigma-fields are not
registered subfields of either protected arm or of that source.

The history mismatch is the familiar one:

```text
(a_1,...,a_d);(b_1,...,b_d)
versus
(a_1,b_1),...,(a_d,b_d).
```

Moving the label through the first `b_1 <-> a_2` exchange is not licensed
by fixed-test weak convergence.  Consequently marked extendibility of
either completed grouped law does not supply marked extendibility of the
actual protected physical scalar.

---

## 3. Fixed mark versus edge-marked array

For iid anchor labels, the natural construction

```text
m_(ij)=W_d(X_i,X_j)
```

is jointly exchangeable as an array indexed by edges.  R-757 instead needs
one random mark `m` which is unchanged while all arm indices are permuted.

For a nontrivial `q`-atom label law, suppose the full matching value were
such a fixed mark for `q+1` arms.  In every pair, `m=0` is equivalent to
the two labels being different.  Hence on `{m=0}` all `q+1` labels would
have to be pairwise different, impossible on a `q`-point alphabet.  Yet
the required pair marginal has

```text
P(m=0)=1-sum_gamma p_gamma^2>0.
```

This proves the finite obstruction for the full matching kernel.

For a retained subkernel, let `Gamma_0` be any nonempty retained atom set.
If a countable exchangeable fixed-mark extension existed, its unmarked
label pairs would all be product.  De Finetti therefore has

```text
E Theta_gamma=p_gamma,
E Theta_gamma^2=p_gamma^2,
```

so every directing mass is deterministic and the whole label sequence is
iid.  On the positive-mark event all countably many labels would have to
equal one retained atom, an event of iid probability zero.  The prescribed
pair marginal assigns that event probability
`sum_(gamma in Gamma_0)p_gamma^2>0`, a contradiction.

There is no conflict with the coarsened extension: under that weighted law
all replica labels are already the same common `gamma`, so the pair law is
not the original iid label law.

---

## 4. Separability and the posterior absorption boundary

There is a useful exact identity which the original draft left implicit.
For one complete pair define

```text
r_gamma(y)=E[1_(A_gamma)(X)|Y=y]=K_d^*1_(A_gamma)(y).
```

Under two independent complete pairs,

```text
E[W_d(X_0,X_1)f(Y^0)conjugate(g(Y^1))]
 =sum_gamma p_gamma^(-1)
   E[r_gamma(Y^0)f(Y^0)]
   conjugate(E[r_gamma(Y^1)g(Y^1)]).
```

Thus kernel separability really can be absorbed into arm-local posterior
features at the abstract Hilbert level.  This does not close the route:

1. the identity is on the independent two-anchor law, not the protected
   exact-anchor arm law with operator `K_d^*K_d`;
2. `r_gamma` is a whole-depth posterior feature, even though it is bounded;
   bounded global label rank does not put its products in the bounded
   cell-projective R-733 catalogue; and
3. identifying the external anchors with a same-row protected history
   requires the unproved chronology and anchor-sufficiency operation.

Accordingly the posterior identity is a valid probability reduction and
the claimed firewall is an origin/payload firewall.  R-758 must not say
that no arm-local conditional expectation exists at all; the corrected
memo no longer does so.

---

## 5. Majority stress and finite normalization

For odd `N`, independent fair anchor signs `X_w`, and the conditional
column law

```text
kappa_X(Y_w=y)=2^(-t)[1+rho X_w product_i y_i],
F_w(Y)=product_iY_(i,w),
```

every proper role projection is uniform and `KF_w=rho X_w`.  Therefore
the exact-anchor Gram and majority-coarsened Gram are

```text
G_exact(u,v)=rho^2 1_(u=v),
G_L(u,v)=rho^2 beta_N^2,
beta_N=E|sum_wX_w|/N.
```

For `e_N=N^(-1/2)1` and
`Phi(G)=<e_N,Ge_N>-N^(-1)Tr G`, direct enumeration gives

```text
Phi(G_exact)=0,
Phi(G_L)=rho^2 c_N^2(1-1/N),
Phi(G_exact-G_L)=-Phi(G_L),
c_N=E|sum_wX_w|/sqrt(N).
```

Since `c_N` tends to `sqrt(2/pi)`, the coarsened response is order one.
The independent checker verifies these identities for `N=3,5,7` using
exact rational arithmetic.  It separately verifies the posterior
absorption identity on a nonsymmetric finite kernel.

An iid lift of the complete finite-site table is stationary and mixing.
Its coloured variables are fixed Bernoulli-shift payloads, but the desired
same-site relative square is not thereby a separated graph cluster of the
marginal.  The example therefore remains an implication stress.

---

## 6. Surviving gate and theorem scope

The corrected `G_match-plane` asks for three pieces on one actual
unweighted interleaved row:

```text
same-row and same-limit-order coupling of matching catalogue and plane;
a bounded source-adapted surrogate with o(1) normalized response error;
a polarization which remains in the protected payload catalogue.
```

If these hold, R-757's marked covariance transfer supplies a positive
protected Gram term.  This is a conditional implication.  The current
ledger proves neither the source-adapted surrogate nor the protected
payload realization.  Posterior localization on an independent law is not
a substitute.

Exact physical realization of `K_d^*P_dK_d` is unavailable for a separate
reason: it is finite rank, and an invariant unweighted graph realization
with positive Rajchman-flat response would contradict R-747's
compact-commutant theorem.  A response-only diffuse transfer could avoid
that exact compact-law obstruction and remains open.

The final status certified by this audit is therefore

```text
unmarked protected source dilation;                         PROVED in R-757
weighted common-label marked extension;                     PROVED
exact-anchor marked extension;                              PROVED
iid matching mark -> one fixed common mark;                 FALSE
posterior matching absorption on independent anchors;       PROVED
posterior/global features -> protected physical catalogue;  OPEN
actual DER scalar -> G_match-plane;                         OPEN
G_match-plane -> covariance part of protected PSD entrance; PROVED conditionally
diagonal spread and later graph-origin gates;                OPEN.
```

The primary and independent checkers certify only the finite algebra and
the textual scope guards.  They do not certify the unproved same-`T`
origin transfer, diagonal spread, a full multiple-mixing theorem, or a
dynamical counterexample.
