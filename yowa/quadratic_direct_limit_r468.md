# R-468: quadratic direct-limit geometry and exact proper-row regression

## 0. Scope and verdict

Fix the physical ordered complete-grid hierarchy of R-438--R-446 at

```text
r=s+1>=5.
```

Let `H_d=L2_0(eta_d)`, let `J_(d+1):H_d->H_(d+1)` be the newest-outer
zero-face embedding, and let

```text
C_d:H_d->H_d^(tensor s)
```

be the innermost-slab cochannel.  R-151 proves the two exact graph-origin
identities

```text
C_(d+1)J_(d+1)=J_(d+1)^(tensor s)C_d,
J_(d+1)^*(tensor s)C_(d+1)=C_dJ_(d+1)^*.             (0.1)
```

For a bounded real centered `h`, put

```text
sigma^2=||h||_2^2,
kappa_4=||h||_4^4-3sigma^4,
N_d=r^d,
S_d=N_d^(-1/2)sum_(u in [r]^d)J_uh,
q_d=S_d^2-sigma^2.                                   (0.2)
```

The conclusions are as follows.

1. In the zero-face Hilbert direct limit the exact covariance is

   ```text
   <q_d,q_e>
      =2sigma^4 r^(-|e-d|)+kappa_4 r^(-max(d,e))
      =r^(-(e-d))||q_d||_2^2                         (0.3)
   ```

   when `d<=e`.  Hence

   ```text
   w_d=q_d-r^(-1)q_(d-1)                             (0.4)
   ```

   are mutually orthogonal innovations.  The sequence `(q_d)` is weakly
   null and mixing in depth, but adjacent vectors are not asymptotically
   orthogonal.

2. Put `t_d=q_d^(tensor s)`.  Then

   ```text
   <t_d,t_e>=<q_d,q_e>^s
             =r^(-s(e-d))||q_d||_2^(2s),             (0.5)
   ```

   so `(t_d)` is weakly null and has the orthogonal innovations
   `t_d-r^(-s)t_(d-1)`.

3. There is an origin-specific conditional-projection formula stronger
   than the bare Hilbert geometry.  Namely, **with no error term**,

   ```text
   J_(d+1)^*q_(d+1)=r^(-1)q_d.                       (0.6)
   ```

   Every new pair whose two inner addresses are distinct has zero
   conditional projection onto the **whole** old face by twofold mixing
   on its `mu` or `mu tensor mu` factor.  The apparent exceptional pairs
   are vertical collisions

   ```text
   {(a,u),(b,u)},       a!=b.                         (0.8)
   ```

   When both `a,b` are nonzero, their projection is exactly a proper
   three-coordinate coefficient of the original row joining `lambda`.
   It vanishes because every proper marginal of `lambda` is product.  If
   one outer letter is zero, ordinary twofold mixing suffices.  Thus the
   already available lower-order mixing, rather than an estimate on the
   number of collisions, removes the last term.

4. Iterating (0.6), for `d<e`, gives exactly

   ```text
   J_(d,e)^*q_e=r^(-(e-d))q_d.                       (0.9)
   ```

5. If `P_d=C_d^*C_d` and `E_d=||C_dq_d||_2^2`, then the requested
   cochannel cross-depth coefficient is

   ```text
   <C_infinity q_d,C_infinity q_e>
     =r^(-(e-d))E_d.                                 (0.11)
   ```

   The two asymmetric mixed coefficients are also exact:

   ```text
   <C_infinity q_d,q_e^(tensor s)>
      =r^(-s(e-d))K_d,

   <C_infinity q_e,q_d^(tensor s)>
      =r^(-(e-d))K_d,                                (0.12)
   ```

   where `K_d=<C_dq_d,q_d^(tensor s)>`.

   In fact the innovations in (0.4) are literal newest-face martingale
   differences.  With

   ```text
   z_d=q_d^(tensor s)-r^(-s)q_(d-1)^(tensor s),
   L_d=<C_dw_d,z_d>,                                 (0.12a)
   ```

   the same-depth obstruction has the exact fresh-shell recursion

   ```text
   K_d=r^(-r)K_(d-1)+L_d.                            (0.12b)
   ```

   Thus all old-shell contributions contract geometrically; the entire
   frontier is a new same-depth shell coefficient `L_d`.

6. These facts still do not force

   ```text
   <C_dq_d,q_d^(tensor s)>->0.                        (0.13)
   ```

   An exact stationary mixing proper-product parity tower is constructed
   below.  It has bounded pair-sector observables with exactly the Gram
   matrix (0.3), exact regression (0.6) with zero error, and a positive
   Markov cochannel satisfying (0.1), yet its analogue of (0.13) tends to
   a nonzero constant.  At the hard endpoint the whole target algebra is
   in the multiplicative domain.  Thus weak escape, the complete
   cross-depth Gram matrix, filtration reduction, positivity, and even
   Kadison equality do not close the physical pair sector.

7. The physical hard/noisy-parity tensor code behaves differently: its
   quadratic vector is diffuse over `binom(N_d,2)` pair addresses, and
   R-457 gives

   ```text
   <C_dq_d,q_d^(tensor s)>
      =rho^2 2^(r-1)(N_d-1)N_d^(1-r)->0.             (0.14)
   ```

   The abstract hard parity tower below has the same direct-limit Gram
   matrix but a nondecaying coefficient.  Therefore any closing theorem
   must retain the physical address multiplicity or another one-`T`
   origin identity; the Hilbert direct limit alone has forgotten the
   decisive datum.

No unrestricted order descent is claimed.

---

## 1. The exact covariance and orthogonal innovations

### 1.1 Cell-Hoeffding expansion

Put

```text
g=h^2-sigma^2.
```

R-457 gives the exact orthogonal decomposition

```text
q_d
 =N_d^(-1)sum_uJ_ug
  +(2/N_d)sum_(a in E_d)K_a(h tensor h),              (1.1)

E_d={{u,v}:u,v in [r]^d,u!=v},
K_{{u,v}}(f tensor k)=(J_uf)(J_vk).                  (1.2)
```

Here and below an arbitrary fixed order is used inside each unordered
edge.  Since every set of fewer than `r` persistent cells has product
law and `r>=5`, the one-cell spaces and distinct unordered two-cell
spaces in (1.1) are mutually orthogonal.  Moreover

```text
||K_a(h tensor h)||_2^2=sigma^4.                     (1.3)
```

Embed all `H_d` into the R-151 zero-face direct limit `H_infinity`.  A
word at depth `d` becomes the word obtained by padding it on the left by
zeroes at every later depth.

### Proposition 1.1 (complete cross-depth Gram matrix)

For `0<=d<=e`,

```text
<q_d,q_e>
 =2sigma^4 N_d/N_e+kappa_4/N_e
 =(N_d/N_e)||q_d||_2^2.                              (1.4)
```

In particular

```text
||q_d||_2^2=V_d:=2sigma^4+kappa_4r^(-d).             (1.5)
```

#### Proof

There are exactly `N_d` matching one-cell addresses and
`binom(N_d,2)` matching pair addresses after level `d` is embedded at
level `e`.  All other terms are orthogonal by the fewer-than-`r` product
law.  Consequently (1.1) gives

```text
<q_d,q_e>
 =||g||_2^2/N_e
  +[4binom(N_d,2)/(N_dN_e)]sigma^4.                  (1.6)
```

Since

```text
||g||_2^2=||h||_4^4-sigma^4=kappa_4+2sigma^4,        (1.7)
```

(1.6) is exactly (1.4).  Taking `d=e` proves (1.5).  QED.

### Proposition 1.2 (orthogonal AR innovations)

Define, in `H_infinity`,

```text
w_0=q_0,
w_d=q_d-r^(-1)q_(d-1),       d>=1.                  (1.8)
```

Then the nonzero `w_d` are mutually orthogonal and

```text
||w_0||_2^2=V_0,

||w_d||_2^2
 =V_d-r^(-2)V_(d-1)
 =2sigma^4(1-r^(-2))
   +kappa_4(1-r^(-1))r^(-d),       d>=1.             (1.9)
```

Also

```text
q_d=r^(-d)w_0+sum_(k=1)^d r^(-(d-k))w_k.             (1.10)
```

#### Proof

For `k<d`, Proposition 1.1 says

```text
<q_k,q_d>=r^(-1)<q_k,q_(d-1)>.
```

Thus `w_d` is orthogonal to every `q_k`, `k<d`, and hence to every
earlier `w_k`.  Its norm is

```text
V_d+r^(-2)V_(d-1)-2r^(-1)<q_d,q_(d-1)>
 =V_d-r^(-2)V_(d-1),
```

which is (1.9).  Iterating (1.8) gives (1.10).  QED.

The right side of (1.9) is nonnegative, as it must be.  Directly, the
moment inequality `||h||_4^4>=sigma^4` gives
`kappa_4>=-2sigma^4`; the displayed expression is then strictly positive
for `d>=1` unless `h=0`.

### Corollary 1.3 (weak escape)

The bounded sequence `(q_d)` is weakly null in `H_infinity`.  Moreover

```text
<q_d,q_e>->0        when |e-d|->infinity.             (1.11)
```

#### Proof

All `q_d` belong to the closed span of the orthogonal sequence `(w_k)`.
Against each fixed `w_k`, (1.10) tends to zero, and finite linear
combinations of the `w_k` are dense in this closed span.  The norms
`V_d` are uniformly bounded, so the conclusion extends by approximation.
The orthogonal complement of the span pairs to zero with every `q_d`.
Formula (1.11) also follows immediately from (1.4).  QED.

This is weakly wandering behavior, not an orthonormal sequence.  In
particular

```text
<q_d,q_(d+1)>=r^(-1)V_d,                             (1.12)
```

which normally stays bounded away from zero.

## 2. Tensor powers

Put

```text
t_d=q_d^(tensor s) in H_infinity^(tensor s).          (2.1)
```

For `d<=e`, the elementary-tensor inner-product identity and (1.4) give

```text
<t_d,t_e>
 =<q_d,q_e>^s
 =r^(-s(e-d))V_d^s.                                 (2.2)
```

Consequently

```text
z_0=t_0,
z_d=t_d-r^(-s)t_(d-1)                               (2.3)
```

are mutually orthogonal, with

```text
||z_d||_2^2=V_d^s-r^(-2s)V_(d-1)^s.                 (2.4)
```

The sequence `(t_d)` is weakly null.  This also follows directly from
weak nullity of `(q_d)`: against an elementary tensor its matrix
coefficient is a product of `s` weakly null scalar coefficients, and
elementary tensors are dense.

Thus the source quadratic sequence has depth correlation `r^(-k)`, while
its tensor power has depth correlation `r^(-sk)`.  Both are ordinary
Riesz/AR-type moving sequences; neither has a strong boundary value.

## 3. A one-`T` proper-row projection theorem

This section uses more than the Gram calculation.  It uses both the
finite-stage graph origin of the newest row and the hypothesis from
R-438/R-446 that every proper marginal of the base row cluster `lambda`
is product.

Write a depth-`d+1` word as `(a,u)` with `a in [r]` the newest outer
letter and `u in [r]^d`.  At graph stage `m`, the cell `(a,u)` pulls back
to

```text
T^(p_a(m))z_u,

p_0(m)=0,
min_(a!=b)|p_a(m)-p_b(m)|->infinity.                 (3.1)
```

The zero-face embedding is the face `a=0`.

### Lemma 3.1 (new one-cells vanish over the whole old face)

If `f in L2_0(mu)` and `a!=0`, then

```text
J_(d+1)^*J_(a,u)f=0.                                (3.2)
```

#### Proof

For an arbitrary old-face test `F in L2(eta_d)`, condition `F` on the
single coordinate `z_u`.  Its conditional expectation is one fixed
function `G in L2(mu)`.  The finite-stage pairing becomes

```text
<G,U_T^(p_a(m))f>_(L2(mu)),                           (3.3)
```

which tends to zero by mixing.  In a compact metrizable model this is
first written for bounded continuous representatives and then extended
by `L2` approximation.  The coordinate marginal is always `mu`, so the
approximation error is uniform in the graph stage.  This is the same
representative-safe passage used in R-151.  QED.

### Lemma 3.2 (distinct-inner-address pairs vanish)

Let `u!=v`.  Unless `(a,b)=(0,0)`,

```text
J_(d+1)^*[J_(a,u)h J_(b,v)h]=0.                     (3.4)
```

#### Proof

The pair `(z_u,z_v)` has law `mu tensor mu`, because two cells are fewer
than `r`.  Condition an arbitrary old-face test on this pair.  It remains
to prove weak convergence to zero in `L2(mu tensor mu)` of

```text
(x,y) -> h(T^(p_a(m))x)h(T^(p_b(m))y).               (3.5)
```

If `a=b!=0`, this is the common translate under the mixing product
transformation `T tensor T` of the centered function `h tensor h`.  If
`a!=b`, test first against `g_1 tensor g_2`.  The pairing factors as

```text
<g_1,U_T^(p_a(m))h><g_2,U_T^(p_b(m))h>.              (3.6)
```

At least one outer time escapes, so mixing kills the corresponding
factor.  Density of elementary tensors and the uniform `L2` bound finish
the proof.  QED.

### Lemma 3.3 (vertical collisions vanish by proper-row productness)

If `a!=b`, then

```text
J_(d+1)^*[J_(a,u)h J_(b,u)h]=0.                     (3.7)
```

#### Proof

Condition an arbitrary old-face test `F` on `z_u`, obtaining
`G in L2(mu)`.  The finite-stage pairing is

```text
int G(x)h(T^(p_a(m))x)h(T^(p_b(m))x)dmu(x).          (3.8)
```

If one of `a,b` is zero, combine `G` with the unshifted copy of `h` and
apply twofold mixing to the other copy.  If `a,b` are both nonzero, (3.8)
is a test of the `{0,a,b}` marginal of the original row graph joining.
This is a proper marginal because `r>=5`; by hypothesis it converges to
`mu^(tensor 3)`.  Since `h` is centered, the limit is zero.  Approximation
from bounded continuous tests to `L2` is uniform for the same fixed-
marginal reason as in Lemma 3.1.  QED.

The last step is exactly where mere twofold mixing would be insufficient.
It is licensed here because the hierarchy was constructed from a
least-bad-order row whose every proper cluster marginal is product.  No
unproved order-`r` coefficient is used: only a three-coordinate proper
marginal is tested.

### Theorem 3.4 (exact quadratic regression)

For every `d>=0`,

```text
J_(d+1)^*q_(d+1)=r^(-1)q_d.                         (3.9)
```

Consequently, for `d<e` and

```text
J_(d,e)=J_e...J_(d+1):H_d->H_e,                     (3.10)
```

one has

```text
J_(d,e)^*q_e=r^(-(e-d))q_d.                         (3.11)
```

#### Proof

It is convenient to group the complete sum by newest outer slabs.  Write

```text
S_(d+1)=r^(-1/2)sum_(a<r)J_aS_d.
```

Then

```text
q_(d+1)
 =r^(-1)sum_(a<r)J_aq_d
  +(2/r)sum_(a<b)(J_aS_d)(J_bS_d).                  (3.12)
```

For `a!=0`, expand `J_aq_d` by the one- and two-cell formula (1.1).
Lemma 3.1 kills every one-cell summand and Lemma 3.2 kills every pair
summand (the two suffix addresses in a pair are distinct).  The `a=0`
term projects to `r^(-1)q_d`.

Expand a cross term in (3.12) as

```text
(J_aS_d)(J_bS_d)
 =N_d^(-1)sum_(u,v)
      J_(a,u)h J_(b,v)h.                            (3.13)
```

Lemma 3.2 kills the summands with `u!=v`, while Lemma 3.3 kills the
summands with `u=v`.  Thus every cross term has zero old-face projection,
proving (3.9).  Iteration proves (3.11).  QED.

Taking the scalar product of (3.11) with `q_d` gives another proof of the
cross-depth covariance formula (1.4).  Unlike that scalar count, Theorem
3.4 controls the conditional expectation against the entire old
sigma-field.

It also upgrades the orthogonal innovations of Proposition 1.2 to
literal martingale differences.  If `M_d=H_d minus J_dH_(d-1)` is the
newest zero-face shell, then

```text
w_d=q_d-r^(-1)J_dq_(d-1) in M_d.                    (3.14)
```

Similarly, in the remote tensor filtration,

```text
z_d=t_d-r^(-s)J_d^(tensor s)t_(d-1)
```

is orthogonal to the all-old tensor block.  R-151 maps `w_d` into the
remote maximum-shell-`d` block.

### Proposition 3.5 (proper-row regression for low Hoeffding chaoses)

Let `1<=k<=r-2`, let `h_1,...,h_k in L2_0(mu)` be bounded, and define the
ordered distinct-cell chaos

```text
U_(k,d)
 =N_d^(-k/2)
   sum_((u_1,...,u_k) pairwise distinct)
      product_(j=1)^k J_(u_j)h_j.                   (3.15)
```

Then

```text
J_(d+1)^*U_(k,d+1)=r^(-k/2)U_(k,d).                 (3.16)
```

#### Proof

Write every new address as `(a_j,u_j)`.  Condition an arbitrary old-face
test on the distinct suffix coordinates occurring among the `u_j`.
There are at most `k<r` of them, so their joint marginal is product.
Approximate the conditional test by a finite sum of elementary tensors
over these suffix coordinates.

For one fixed suffix coordinate, collect the indices `j` which use it.
Their finite-stage factor is a base-row correlation involving the fixed
time zero (from the elementary test) and the outer times `p_(a_j)(m)`.
There are at most `k+1<=r-1` distinct row times.  Hence the relevant
marginal of `lambda` is proper and product.  If at least one collected
outer letter is nonzero, the limiting factor contains the mean of a
centered `h_j` and is zero; outer-zero `h_j` can be absorbed into the
fixed time-zero test.

Therefore a monomial has nonzero old-face projection only when every
outer letter `a_j` is zero.  Those terms reproduce `U_(k,d)`, and the
normalization ratio is

```text
N_(d+1)^(-k/2)/N_d^(-k/2)=r^(-k/2).                 (3.17)
```

This proves (3.16).  QED.

The restriction `k<=r-2` is exact for this proof: at `k=r-1`, one suffix
collision can use every nonzero outer letter, and adjoining the fixed
time-zero test produces the full `r`-coordinate row coefficient.  Thus
Proposition 3.5 does not smuggle the missing top interaction into a
``proper marginal'' step.

## 4. Exact cochannel cross-depth formulas

The identities (0.1) make the `C_d` into one contraction

```text
C_infinity:H_infinity->H_infinity^(tensor s).        (4.1)
```

Put

```text
P_d=C_d^*C_d,
E_d=<q_d,P_dq_d>=||C_dq_d||_2^2,
K_d=<C_dq_d,q_d^(tensor s)>.                         (4.2)
```

### Proposition 4.1 (cochannel Gram matrix)

For `d<=e`,

```text
<C_infinity q_d,C_infinity q_e>
 =r^(-(e-d))E_d.                                    (4.3)
```

#### Proof

Embed the level-`d` output at level `e`.  The adjoint identity in (0.1)
gives

```text
<J_(d,e)^(tensor s)C_dq_d,C_eq_e>
 =<C_dq_d,C_dJ_(d,e)^*q_e>
 =<P_dq_d,J_(d,e)^*q_e>.                            (4.4)
```

Insert (3.11).  QED.

It follows in particular that `(C_infinity q_d)` is weakly null and

```text
<C_infinity q_d,C_infinity q_e>->0
       whenever |e-d|->infinity.                    (4.5)
```

Weak nullity already follows from boundedness of `C_infinity` and
Corollary 1.3.  Formula (4.3) gives the quantitative depth decorrelation.

### Proposition 4.2 (asymmetric source/tensor coefficients)

For `d<e`, write `a=r^(-(e-d))`.  Then

```text
<C_infinity q_d,t_e>
 =a^sK_d,                                            (4.6)

<C_infinity q_e,t_d>
 =aK_d.                                              (4.7)
```

#### Proof

For (4.6), project each of the `s` remote tensor legs from level `e` to
level `d` and use (3.11).  For (4.7), use the second identity in (0.1) to
project the one target input.  QED.

The different powers `a^s` and `a` are licensed: the cochannel is not a
self-adjoint operator on one Hilbert space.  No role-exchange symmetry of
an arbitrary off-diagonal cluster may be inserted to equate them.

### Proposition 4.3 (fresh-shell recursion)

Regard all level-`d-1` vectors as embedded at level `d` and put

```text
w_d=q_d-r^(-1)q_(d-1),
z_d=t_d-r^(-s)t_(d-1),
L_d=<C_dw_d,z_d>.                                   (4.8)
```

Then

```text
E_d=r^(-2)E_(d-1)+||C_dw_d||_2^2,                   (4.9)

K_d=r^(-r)K_(d-1)+L_d.                              (4.10)
```

Moreover

```text
||w_d||_2^2=V_d-r^(-2)V_(d-1),
||z_d||_2^2=V_d^s-r^(-2s)V_(d-1)^s,                 (4.11)

|L_d|^2
 <=(E_d-r^(-2)E_(d-1))
    (V_d^s-r^(-2s)V_(d-1)^s).                       (4.12)
```

#### Proof

Theorem 3.4 puts `w_d` in the new target martingale shell, and R-151 puts
`C_dw_d` in the remote maximum-shell-`d` block.  Hence

```text
C_dq_d=r^(-1)J_d^(tensor s)C_(d-1)q_(d-1)+C_dw_d    (4.13)
```

is an orthogonal sum.  Squared norms give (4.9).  Likewise

```text
t_d=r^(-s)J_d^(tensor s)t_(d-1)+z_d                 (4.14)
```

is the orthogonal old/max-shell decomposition.  Pairing (4.13) with
(4.14) kills the two cross-shell terms and gives
`K_d=r^(-(s+1))K_(d-1)+L_d`; since `s+1=r`, this is (4.10).
The norm formulas were proved in Propositions 1.2 and Section 2, and
Cauchy--Schwarz gives (4.12).  QED.

The factor `r^(-r)` makes every fixed old shell harmless.  It does not
control the moving coefficient `L_d`.  The stress in the next section
realizes `L_d` with a positive nonzero limit even at the multiplicative-
domain endpoint.

## 5. A positive multiplicative-domain stress with the exact Gram matrix

This section shows that the direct-limit information above does not by
itself imply `K_d->0`.

### 5.1 Realizing the exact covariance by bounded pair characters

Let `V_d` be (1.5), and put

```text
v_0=V_0,
v_d=V_d-r^(-2)V_(d-1),       d>=1.                  (5.1)
```

These are the nonnegative numbers in (1.9).  On a product probability
space take independent pairs of fair signs `(x_(k,1),x_(k,2))`, and set

```text
e_k=x_(k,1)x_(k,2),

qtilde_d=sum_(k=0)^d r^(-(d-k))sqrt(v_k)e_k.         (5.2)
```

The variables are centered and uniformly bounded, because the
coefficients have a uniform geometric majorant.  They lie in a genuine
two-coordinate Hoeffding sector.  Direct calculation gives

```text
<qtilde_d,qtilde_e>=r^(-(e-d))V_d,
||qtilde_d||_2^2=V_d,

E(qtilde_(d+1)|sigma(e_0,...,e_d))
 =r^(-1)qtilde_d.                                   (5.3)
```

Thus `(qtilde_d)` has exactly the physical Gram matrix (0.3) and satisfies
the strongest form of (0.6), with no collision error at all.

### 5.2 Hard and noisy parity cochannels

Add a time coordinate `n in Z`.  For every primitive coordinate
`(k,l,n)`, independently of every other coordinate, give the `r` role
signs the law

```text
2^(-r)(1+rho product_(i=0)^(r-1)x_(i,k,l,n)),
       0<rho<=1.                                    (5.4)
```

Each role is a Bernoulli shift in `n`, so its time transformation is
mixing.  Every proper family of roles has the product Bernoulli law, and
the complete joining is stationary and mixing.  Dropping all tracks
above `d` in every role gives an exact projective filtration.

Let `C` be the target-to-remote conditional-expectation cochannel.  On
the pair character `e_k=x_(k,1)x_(k,2)`,

```text
Ce_k=rho^2 e_k^(tensor s).                           (5.5)
```

Consequently

```text
Cqtilde_d
 =rho^2sum_(k=0)^d
   r^(-(d-k))sqrt(v_k)e_k^(tensor s),                (5.6)

<Cqtilde_d,Cqtilde_e>
 =rho^4 r^(-(e-d))V_d.                              (5.7)
```

This is exactly (4.3) with `E_d=rho^4V_d` and zero remainder.

Nevertheless, with `s+1=r`, orthogonality of the rolewise Walsh
characters gives

```text
Ktilde_d
 :=<Cqtilde_d,qtilde_d^(tensor s)>

 =rho^2sum_(k=0)^d
       r^(-r(d-k))v_k^(r/2).                         (5.8)
```

Since

```text
v_k->v_infinity=2sigma^4(1-r^(-2))>0                (5.9)
```

when `h` is nonzero,

```text
Ktilde_d
 ->rho^2 v_infinity^(r/2)/(1-r^(-r))>0.             (5.10)
```

In the fresh-shell notation of Proposition 4.3,

```text
wtilde_d=sqrt(v_d)e_d,
Ltilde_d=rho^2v_d^(r/2)->rho^2v_infinity^(r/2)>0.    (5.10a)
```

Thus the stress acts directly in the one shell which survives the exact
recursion; it does not hide the coefficient in an old-depth tail.

At `rho=1`, the target primitive sign is the product of the `s` remote
primitive signs.  Hence the target probability algebra is mapped
multiplicatively into the remote algebra.  Every bounded target function
is in the conditional expectation's multiplicative domain, not merely
the individual `e_k`.  Thus even full Kadison equality is compatible
with (5.10).

This stress is deliberately not asserted to be a one-orbit off-diagonal
limit and `qtilde_d` is not asserted to be the square of a uniform
complete-grid sum.  It proves the precise negative statement needed
here: the full Gram data (0.3)--(0.5), exact filtration regression,
stationary mixing marginals, proper-role privacy, positivity, and the
multiplicative-domain endpoint do not prevent coherent mapping of a
quadratic moving sequence into its tensor powers.

### 5.3 Comparison with the physical parity tensor code

For a Rademacher base observable, `kappa_4=-2sigma^4`, so the physical
parity tensor code has the same covariance sequence

```text
V_d=2sigma^4(1-r^(-d)).                              (5.11)
```

But its quadratic vector is the flat sum of `binom(N_d,2)` orthogonal
pair characters, each with coefficient `2/N_d`.  R-457's dual-code
calculation leaves only matched pair addresses across all roles and gives

```text
K_d=rho^2(2/N_d)^r binom(N_d,2)
   =rho^2 2^(r-1)(N_d-1)N_d^(1-r).                  (5.12)
```

This tends to zero.  In (5.8), by contrast, a fixed fraction of the
quadratic energy is carried by the newest orthogonal innovation and the
sum of the `r`th powers of its coefficients stays positive.  The two
models therefore have the same cross-depth Hilbert geometry but opposite
top-coefficient behavior.

## 6. Registry verdict

1. The complete-grid quadratic vectors have an exact AR covariance and
   an exact orthogonal innovation decomposition in the R-151 direct
   limit.
2. A genuine one-`T` argument kills the conditional projection of every
   new pair with distinct inner addresses.  The proper-three-coordinate
   marginal of the original row kills the remaining same-inner-address
   vertical collisions exactly.
3. Therefore the old-face regression of `q_e`, the cross-depth Gram
   matrix of `C_infinity q_e`, and both asymmetric source/tensor
   coefficients are exact geometric recursions with no leakage term.
4. The sequences `q_d`, `C_infinity q_d`, and `q_d^(tensor s)` are all
   weakly wandering.  This does not compare the two moving sequences at
   the same depth.
5. A hard/noisy parity construction realizes all the direct-limit,
   Markov, privacy, and positivity data with a nondecaying diagonal
   coefficient.  At the hard endpoint the entire target algebra lies in
   the multiplicative domain.
6. The physical parity calculation decays because of pair-address
   diffuseness, a datum absent from the abstract direct limit.  A future
   closing step must control physical same-depth pair-address coherence;
   it cannot follow from weak escape or Kadison equality alone.

Status: completed/registered; no unrestricted order descent is claimed.
