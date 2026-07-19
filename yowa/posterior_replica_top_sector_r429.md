# R-429: conditional-square anchor deletion, exact arity lift, and the fourth-law boundary

## 0. Corrected verdict

Let `r=s+1>=3` and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in Y=X^s,          (0.1)
```

be a nonproduct separated off-diagonal cluster of one mixing
transformation `T`, with every proper individual-coordinate marginal
product.  Conditional replication gives

```text
Lambda_N(dx,dy^1...dy^N)
 =mu(dx)product_(j=1)^N kappa_x(dy^j).                     (0.2)
```

R-237 proves physical separated provenance for `s=2`; the general
same-anchor theorem used in R-333/R-416 proves it for every finite `s,N`.

The exact composition audit has a positive answer which is simpler than
posterior hardening.

1. The complete star (0.2) is not proper-product for `N>=2`, because its
   proper marginal `(X,Y^1)` is the old nonproduct joining `lambda`.
2. For **exactly two arms**, delete the common anchor.  The remaining law

   ```text
   rho_2(dy^1,dy^2)=int kappa_x(dy^1)kappa_x(dy^2)dmu(x)   (0.3)
   ```

   is a nonproduct proper-product joining of `2s` individual copies of
   `(X,mu,T)`.  It is an honest ordinary separated off-diagonal cluster:
   projection of the physical `(1+2s)`-star simply deletes time zero.
3. Thus conditional squaring followed by anchor deletion gives the exact
   one-`T` arity lift

   ```text
   r mapsto L(r)=2(r-1).                                   (0.4)
   ```

   It sends `4` directly to `6`; for `r=3`, iterate it as
   `3 ->4 ->6`.  The finite-star theorem uses the separated row and does
   not require global mixing at the intermediate order.  R-425 records
   the dedicated arity-amplification proof.
4. The response is literally full top.  If `h` is a centered full-arm
   test and `q(x)=int h d kappa_x` is nonzero, then

   ```text
   int h(y^1)h(y^2)d rho_2=||q||_2^2>0.                    (0.5)
   ```

   Every proper marginal of `rho_2` is product, so this quadratic
   response lies in the full `2s`-coordinate Hoeffding sector.  No large
   replica number, decoder threshold, or secret-sharing wrapper is needed.
5. Larger posterior stars do not improve this top-sector fact.  For
   `N>=3`, `rho_N` has the nonproduct `rho_2` as a proper marginal.  In
   noisy parity, large-`N` decoding correlation tends to one while the
   anchored all-coordinate top coefficient is zero at even `N` and
   exponentially small at odd `N`.  Hardening lives in lower replica
   degrees.
6. Reaching arity at least five does **not by itself complete the R-423
   route**.  There are two independent missing arrows.  First, R-423's
   fourth-law recursion was applied to the newest outer face embeddings
   `J_(d,a)`, whereas R-151/R-394 certify proper-product families in the
   oldest innermost slab direction and explicitly warn that the newest
   outer siblings need not be product.  Until one direction is shown to
   have both proper-block independence and the forward/adjoint face
   recursion, the physical application of R-418/R-423 is only an abstract
   conditional theorem.  Second, even under such a corrected hierarchy,
   no state-preserving Markov map from common words to independent words
   is supplied.

Accordingly, posterior replication **does solve the physical arity and
proper-marginal problem**.  It does not solve the fixed-direction hierarchy
or positive-alignment problems required for a fourth-law contradiction.

---

## 1. The exact two-arm deletion theorem

For `I subset [s]`, let `(kappa_x)_I` be the `I`-coordinate marginal.
Since `(X,Y_I)` is a proper marginal of `lambda` whenever
`I subsetneq [s]`, disintegration of the product law gives, on one common
conull set,

```text
(kappa_x)_I=mu^I                 (I subsetneq [s]).        (1.1)
```

The full barycenter is also product because the entire remote coalition
is a proper marginal:

```text
int kappa_x dmu(x)=mu^s.                                  (1.2)
```

### Theorem 1.1 (anchor-deleted conditional square)

The law `rho_2` in (0.3) has every proper individual-coordinate marginal
product.  If `lambda` is nonproduct, then `rho_2` is nonproduct.

#### Proper marginals

Index a coordinate subset of the two arms by

```text
I=I_1 disjoint-union I_2,       I_j subset [s].            (1.3)
```

If `I` is proper in the `2s`-coordinate set, at least one arm is
incomplete.  Suppose `I_1 subsetneq [s]`.  By (1.1),

```text
(rho_2)_I
 =int (kappa_x)_(I_1) tensor (kappa_x)_(I_2)dmu(x)
 =mu^(I_1) tensor int (kappa_x)_(I_2)dmu(x).               (1.4)
```

If `I_2` is proper, (1.1) makes the last integral `mu^(I_2)`.
If `I_2=[s]`, (1.2) gives the same conclusion.  Therefore

```text
(rho_2)_I=mu^I                 (I proper).                 (1.5)
```

#### Nonproductness

Put

```text
Qf(x)=int f(y)kappa_x(dy).                                (1.6)
```

If `Qf` were constant for every bounded `f`, the determining-class
argument would make `kappa_x` almost surely constant.  Its value would be
`mu^s` by (1.2), forcing `lambda=mu^(s+1)`.  Hence nonproductness supplies
a bounded real `f` with nonconstant `Qf`.  Under `rho_2`,

```text
E[f(Y^1)f(Y^2)]=int (Qf)^2dmu,                            (1.7)
Ef(Y^1)=Ef(Y^2)=int Qf dmu.                               (1.8)
```

Thus

```text
Cov(f(Y^1),f(Y^2))=Var(Qf)>0,                             (1.9)
```

so `rho_2` is not product.  QED.

This is the same covariance which previously looked like an obstruction:
inside the full star it spoils a remote-only proper marginal, but after
the anchor is deleted and there are exactly two arms, it becomes the
**full** interaction of the new joining.  The distinction is the whole
arity lift.

### 1.1 Exact replica-number classification

Let

```text
rho_N(dy^1...dy^N)=int product_(j=1)^N kappa_x(dy^j)dmu(x).
                                                                  (1.10)
```

Then the proper-product ledger is exact:

```text
N=1: rho_1=mu^s is product;
N=2: rho_2 is nonproduct and every proper marginal is product;
N>=3: rho_N is nonproduct but has rho_2 as a nonproduct proper marginal.
                                                                  (1.11)
```

Thus depth two is not merely the first useful replica depth.  It is the
unique depth at which deleting the anchor converts the shared-anchor
dependence into a pure top interaction across all remaining arms.

---

## 2. Full-top response and one-`T` provenance

Let

```text
Pi_top=product_(i=1)^s(I-E_i)                              (2.1)
```

be the product-law Hoeffding top projection on `X^s`.  Proper marginals of
the original joining imply the R-416 identity

```text
Qf=int f dmu^s+C Pi_top f.                                (2.2)
```

Choose bounded `h=Pi_top f` so that

```text
int h dmu^s=0,       q=Qh!=0,       int q dmu=0.           (2.3)
```

Conditional independence gives

```text
int h(y^1)h(y^2)d rho_2
 =int q(x)^2dmu(x)=||q||_2^2.                             (2.4)
```

The function `h tensor h` is in the full Hoeffding sector of the `2s`
new roles.  Equation (2.4) is therefore a nonzero full-top coefficient,
not merely a coalition covariance.  Equivalently, the signed defect
`rho_2-mu^(2s)` annihilates every proper-coordinate test algebra and is
nonzero on a bounded full-top test.

### Proposition 2.1 (physical arity lift)

If `lambda` is in the separated cluster class `C_r(T)`, then

```text
rho_2 in C_(2r-2)(T).                                     (2.5)
```

#### Proof

R-237 for `r=3`, and the general R-235/R-333 finite-star theorem, realize

```text
mu(dx)kappa_x(dy^1)kappa_x(dy^2)                         (2.6)
```

as the ordinary weak limit of graph laws at `1+2s` pairwise separated
times

```text
0, p_i(m_1), p_i(m_2),       1<=i<=s.                    (2.7)
```

Project the joining and every finite graph law away from the time-zero
coordinate.  Weak convergence and all pairwise separation survive, and
the limiting marginal is exactly `rho_2`.  QED.

No new randomization, factor extension, or Markov postprocessing occurs.
The `2s` output roles are literal orbit coordinates of the original `T`.

### 2.1 Iteration from order three

Define

```text
L(k)=2(k-1).                                               (2.8)
```

For `k>=4`, `L(k)>=6`.  If the original least defect has `r=3`, the first
lift gives a nonproduct proper-product member of `C_4(T)`.  Proposition
2.1 applies again to that ordinary four-coordinate cluster and gives a
member of `C_6(T)`:

```text
C_3(T) -> C_4(T) -> C_6(T).                               (2.9)
```

The second application does not assume that `T` is mixing of order three.
The finite-star theorem uses the marked separated row realizing the new
`C_4(T)` point; R-333 explicitly separates this origin statement from the
lower-order-mixing hypothesis used elsewhere to identify arbitrary
proper marginals.  Here those proper marginals were already proved by
Theorem 1.1.

The same argument sends an order-four defect directly to order six.  Thus
every least defect of order three or four produces a genuine one-`T`
proper-product defect of arity at least five.

---

## 3. Noisy parity shows the corrected top ledger

Take signs with

```text
p_rho(x,y_1,...,y_s)
 =2^(-(s+1))(1+rho x product_(i=1)^s y_i),
0<|rho|<1.                                                (3.1)
```

Put `z_j=product_i y_i^j`.  Relative to uniform product measure, the
complete `N`-arm star has density

```text
L_N(x,y)=product_(j=1)^N(1+rho xz_j)
 =sum_(S subset [N])rho^|S|x^|S|product_(j in S)z_j.      (3.2)
```

Averaging out the anchor gives

```text
L_N^rem(y)
 =sum_(S subset [N], |S| even)rho^|S|product_(j in S)z_j. (3.3)
```

At `N=2`, this is exactly

```text
L_2^rem=1+rho^2 z_1z_2.                                  (3.4)
```

Every proper individual-coordinate marginal kills `z_1z_2`, and the
full `2s`-coordinate coefficient is `rho^2`.  Formula (3.4) is the binary
model of Theorem 1.1.

The apparent extinction occurs only if the old anchor is incorrectly
kept.  The full top character of all `1+sN` star coordinates is

```text
x product_(j=1)^N z_j,                                   (3.5)
```

whose coefficient in (3.2) is

```text
0       for N even,
rho^N   for N odd.                                       (3.6)
```

Thus at `N=2` the anchored full top vanishes while the **anchor-deleted**
remote full top equals `rho^2`.  This is not a contradiction: the latter
omits precisely the variable whose parity makes (3.5) odd.

For odd `N`, majority `M_N(z)=sgn(sum_jz_j)` has

```text
E[X M_N(Z)] ->1,                                         (3.7)
```

but its all-replica top coefficient is

```text
E[X Pi_top M_N]
 =(-1)^((N-1)/2)c_N rho^N,

c_N=2^(-(N-1))C(N-1,(N-1)/2)~sqrt(2/(pi N)).             (3.8)
```

For even `N`, a majority decoder ignoring the last arm is asymptotically
perfect and has zero full `sN`-role projection.  Hence large-`N` hardening
still does not place its norm in the highest replica degree.  The arity
lift succeeds because it uses the exact quadratic interaction at `N=2`,
not because it projects a hardened decoder.

The noisy-parity process is an abstract kernel stress, not an off-diagonal
cluster of its Bernoulli marginal.  Its role here is only to verify the
algebra (3.2)--(3.8); Proposition 2.1 supplies the genuine one-`T`
provenance for actual cluster kernels.

---

## 4. What posterior hardening and secret sharing add

Let `B=sigma(x mapsto kappa_x)`.  Infinite replicas recover `B`.  For a
centered bounded `H in L-infinity(B)`, put

```text
D_N=E(H(X)|Y^1,...,Y^N),       H_N=Q_ND_N.                (4.1)
```

Then

```text
D_N->H(X) in L2,       H_N->H in L2,                      (4.2)
```

and boundedness upgrades the second convergence to `L4`.  This is the
near-norm response from R-416.

There is an exact abstract secret-sharing wrapper.  If `g` is a balanced
sign and `m>=4`, the positive kernel

```text
K_N(w,dz_1...dz_m)
 ={1+D_N(w)product_(i=1)^m g(z_i)}product_i mu(dz_i)       (4.3)
```

produces the proper-product law

```text
mu(dx){1+H_N(x)product_i g(z_i)}product_i mu(dz_i),        (4.4)
```

whose full-top response is `H_N`.  This repairs proper marginals at
abstract arity five, but it jointly reads the whole replica cloud and
synthesizes all output roles.  It has no off-diagonal graph provenance.

Theorem 1.1 is strictly better for the present purpose: it uses no fresh
randomness, retains literal one-`T` coordinates, and gives exact proper
marginals.  Hardening and (4.3) remain relevant only if one needs a
particular nearly norm-one kernel-class signal; they are unnecessary for
existence of a nonzero high-arity top defect.

---

## 5. Why the R-423 conclusion still does not follow

The arity lift removes one genuine obstacle: starting from order three or
four, there is now an honest marked proper-product cluster of arity at
least five.  Two further arrows must not be inferred from this fact.

### 5.1 Direction mismatch in the physical face hierarchy

R-151 fixes the orientation explicitly.  At depth `d`, the proper-product
`r`-tuple used to define the cochannel `C_d` consists of the **oldest
innermost slabs**.  The embeddings

```text
J_(d,a):H_(d-1)->H_d                                     (5.1)
```

in the recursion

```text
C_dJ_(d,a)=J_(d,a)^(tensor(r-1))C_(d-1)                  (5.2)
```

are pullbacks from the **newest outer faces**.  R-151 states verbatim in
structural terms that these newly adjoined outer slabs need not be product
as complete systems.  R-394 likewise certifies proper families in the
innermost slab direction, while its newest-face cross operators

```text
R_(ab)^[d]=J_(d+1,a)^*J_(d+1,b)                           (5.3)
```

are only constrained by Gram positivity, adjoints, commutativity, and the
marked reductions; they are not declared jointly independent blocks.

R-418/R-423 form the common average by iterating the `J_(d,a)` and apply a
fourth-moment recursion which needs every proper collection of those `r`
blocks to be independent.  The current provenance ledger supplies
pairwise orthogonality for distinct outer faces, not the required
three- and four-block product laws.  The inner direction has the product
law but is not the direction in which (5.2) supplies the persistent
forward/adjoint response recursion.

Therefore the Gaussian/decoupled-chaos calculation remains valid as an
**abstract conditional theorem** for a hierarchy postulated to have both
properties in one direction.  Its application to the actual marked
one-`T` hierarchy is unproved.  The arity lift does not repair this
orientation mismatch.  A dedicated correction audit is R-435.

### 5.2 The positive comparison remains absent

Even if a corrected hierarchy supplied both properties, R-423 only rules
out a state-preserving positive map satisfying

```text
P_d(B_[d]y)=D_[d]y.                                       (5.4)
```

Neither the conditional square nor the posterior maps `Q_N` construct
this common-word-to-independent-word alignment.  They create new physical
roles or recover anchor content; they do not assign independent word
addresses coherently across face depth.

The fourth-gap obstruction is robust in the abstract setting.  If

```text
delta_y=E Z_y^4-3||y||_2^4>0,
M_y=3^((R-1)/4)||y||_4,                                  (5.5)
```

and the abstract R-423 moment limits hold, then every state-preserving
positive `P_d` obeys

```text
Delta_d:=E(D_[d]y)^4-E(B_[d]y)^4
 <=4M_y^3||P_d(B_[d]y)-D_[d]y||_4,                       (5.6)

liminf_d||P_d(B_[d]y)-D_[d]y||_4
 >=delta_y/(4M_y^3)>0.                                   (5.7)
```

Indeed, Jensen gives `E(P_dB)^4<=EB^4`, and fourth-power continuity gives
the factor `4M_y^3`.  This is an abstract conditional bound, consistent
with R-426's calculation; it is not presently a physical conclusion
about the outer-face averages because Section 5.1 blocks that premise.

---

## 6. Exact boundary and reopen criteria

The completed ledger is:

| operation | proper-product output | one-`T` provenance | arity | R-423 alignment |
|---|---:|---:|---:|---:|
| full `N`-arm star | no for `N>=2` | yes | `1+sN` | no |
| delete anchor, `N=1` | product | yes | `s` | no defect |
| delete anchor, `N=2` | **yes, nonproduct** | **yes** | `2s` | not supplied |
| delete anchor, `N>=3` | no | yes | `sN` | no |
| global parity wrapper | yes | no | arbitrary `>=3` | no |

The following conclusions are now exact.

1. The covariance `Var(Qf)` is not merely a bad proper marginal.  At two
   arms after anchor deletion it is the desired full top defect.
2. The map `r mapsto2(r-1)` is an ordinary cluster operation.  It does not
   hide moving functions inside a synthesized coordinate.
3. The iteration `3->4->6` is legal without assuming order-three mixing.
4. Posterior hardening is stronger statistically but worse geometrically:
   at `N>=3` it necessarily reintroduces the two-arm defect as a proper
   face.
5. Reaching arity six does not license the fourth-law recursion on the
   newest outer face embeddings.  Inner proper slabs and outer recursive
   faces are different directions.
6. Even an abstract fourth-law gap excludes only a positive alignment; it
   does not construct one.

A successful continuation must now provide one of the following genuinely
new results:

```text
(A) a marked hierarchy direction which simultaneously has every proper
    family product and the full forward/adjoint response recursion;

(B) a corrected fourth-law statistic built in the certified innermost
    direction and linked positively to the persistent outer-face response;

(C) a physical state-preserving map aligning common and independent word
    statistics, with L4 error below the positive bound (5.7).             (6.1)
```

The conditional-square lift supplies none of (A)--(C), but it completely
settles the prior arity/proper-marginal question.

**Status.**  Corrected exact composition audit completed.  Two-arm
anchor deletion gives a genuine one-`T` proper-product lift
`r mapsto2(r-1)` and hence `3->4->6`, while larger posterior hardening does
not retain pure top degree.  Direct use of R-423 remains blocked by the
inner-slab/outer-face orientation mismatch and, independently, by the
missing positive common-to-independent alignment.
