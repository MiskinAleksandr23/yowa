# R-575: invariant phases of bounded-degree graph limits

## 0. Verdict

Let `nu` be a mixing stationary fair-sign law, let

```text
Q_m=sum_(i=1)^s u^(d_i(m)),
min_i |d_i(m)|, min_(i!=j)|d_i(m)-d_j(m)| -> infinity,         (0.1)
```

and suppose, after a subsequence,

```text
gamma_m=(Id,Phi_(Q_m))_*nu -> gamma,                           (0.2)
rho_m=E_nu[chi_(1+Q_m)] ->rho!=0.                              (0.3)
```

Write `D=S x S` for the diagonal shift on the two process coordinates and
`I_gamma` for its invariant sigma-algebra.  This report asks whether
twofold mixing, the fixed cellular weight `s`, and the Fourier-square
nonnegativity inherited from R-566 force `I_gamma` to be trivial or at
least force the root tensor to have no nonconstant invariant component.

The proposed phase-elimination route **does not prove this from the
available hypotheses**; the homogeneous fixed-degree implication remains
unresolved.  The exact positive statements are these.

1. Every centered `I_gamma`-measurable variable is orthogonal to each
   complete marginal sigma-algebra separately.  The first marginal is
   `nu`; the second is `nu^(*s)`, which is itself mixing because it is a
   factor of the mixing product system `nu^(tensor s)`.  Any surviving
   invariant phase is therefore a genuine two-marginal synergy.
2. Finite cylinders approximating an invariant variable can be averaged
   over a finite diagonal orbit window and pulled back through (0.2).  A
   legal slow diagonal produces bounded moving source functions which are
   weakly null, have nonvanishing norm, and are asymptotically invariant.
   They use a fixed number `s+1` of remote source blocks but their internal
   block radius and Boolean/Walsh complexity grow.  Mixing of an amenable
   `Z`-action is not strong ergodicity.
3. Put

   ```text
   N(x,y)=x_0y_0,
   G=E_gamma(N|I_gamma),
   beta=||G-rho||_2^2.                                       (0.4)
   ```

   If `beta>0`, a uniform Fejer argument gives syndetically many good
   shifts.  Choosing each shift first and the graph stage afterward yields
   ordinary `k_j,m_j->infinity`, with `k_j=o(gap(Q_(m_j)))`, such that

   ```text
   Cov_nu(chi_(1+Q_(m_j)),
          S^(k_j)chi_(1+Q_(m_j))) >= beta/3.                  (0.5)
   ```

   This is a separated doubled row with `2(s+1)` sites.  It is not a fixed
   two-point correlation and does not contradict twofold mixing.
4. If `N` itself were invariant, rather than merely having the soft
   projection `G`, then

   ```text
   nu_hat((1+u^k)(1+Q_m))->1                                  (0.6)
   ```

   for every fixed `k`.  Under the least-order proper-row hypothesis this
   is the homogeneous norm-one sector excluded by R-099/R-105.  Hence that
   hard endpoint is impossible and `||G||_2<1`.  There is no uniform gap
   below one, and `beta>0` does not promote `G` to `N`.
5. If `beta=0`, `gamma` can still be nonergodic.  Some other finite Walsh
   character then has nonconstant invariant projection and gives the same
   doubled-row conclusion at another fixed finite arity.  A nonzero root
   mean records only `E G=rho`; it does not say that component root means
   differ.

There is a sharp general graph stress.  From one fair Bernoulli sign source,
use a slow moving-majority selector to choose locally between the identity
output and an output masked by one far fresh source bit.  Every finite graph
system is mixing and isomorphic to the source, while the graph laws converge
to

```text
gamma_soft=(1/2)Delta_Id+(1/2)(nu tensor nu).                   (0.7)
```

This limit is nonergodic, has root `rho=1/2`, has nonnegative Fourier
coefficients, and has a genuinely soft root projection taking conditional
values `1` and `0`.  The example is a literal stationary mixing-source
graph cluster.  Its one missing property is exactly the special homogeneous
parity form `Phi_(Q_m)` of fixed cellular degree: the majority selector has
growing Boolean complexity.

Producing the same phenomenon with all of (0.1)--(0.3) would itself produce
a finite-order multiple-mixing failure of a mixing `Z`-system.  It cannot be
offered as a harmless stress without resolving the target problem.  Thus
the exact missing implication is an origin-specific synchronized theorem:
the soft invariant projection would have to yield a same-stage shift tied
to an internal difference of `Q_m`, or a uniformly bounded-complexity root
decoder.  Fixed weight and Fourier nonnegativity supply neither.

---

## 1. Both marginal shadows of an invariant phase vanish

Let

```text
lambda=(pi_2)_*gamma=nu^(*s).                                 (1.1)
```

### Lemma 1.1 (the convolution marginal is mixing)

If `(K,nu,S)` is mixing, then `(K,lambda,S)` is mixing.

#### Proof

The product system `(K^s,nu^(tensor s),S^(times s))` is mixing.  The
coordinatewise multiplication map

```text
M(x_1,...,x_s)=x_1...x_s                                     (1.2)
```

is measurable, continuous, shift equivariant, and pushes
`nu^(tensor s)` to `nu^(*s)`.  A factor of a mixing system is mixing.  QED.

### Proposition 1.2 (invariant phases are pure synergy)

For every bounded `H in L2(I_gamma)`,

```text
E_gamma(H|x)=E_gamma H,
E_gamma(H|y)=E_gamma H.                                      (1.3)
```

The same holds for all `H in L2(I_gamma)` by truncation.

#### Proof

Equivariance of conditional expectation and `D`-invariance of `H` make
`E(H|x)` an invariant function of the first marginal shift.  Mixing of
`nu` makes it constant.  Lemma 1.1 gives the identical conclusion on the
second marginal.  QED.

Thus a nontrivial `I_gamma` is not a compact factor sitting inside either
coordinate.  It can only be decoded jointly.  This is the two-coordinate
version of the response-selector shadow theorem in R-156 and the hidden-
synergy branch of R-264.

## 2. Fully quantified pullback of an invariant test

Take bounded centered `H in L2(I_gamma)`, `H!=0`.  Choose bounded cylinder
functions `h_j(x,y)`, supported on the two-coordinate window `[-R_j,R_j]`,
such that

```text
||h_j-H||_(L2(gamma))->0,       ||h_j||_infinity<=C.           (2.1)
```

For `L>=1`, form the one-sided diagonal average

```text
A_Lh_j=1/L sum_(k=0)^(L-1)h_j o D^k.                          (2.2)
```

Since `H` is invariant and averaging is contractive,

```text
||A_Lh_j-H||_2<=||h_j-H||_2             for every L,          (2.3)
||A_Lh_j o D-A_Lh_j||_infinity<=2C/L.                         (2.4)
```

The uniformity in `L` in (2.3) fixes the legal choice order.  Choose
`j(q)->infinity`, then choose any `L_q->infinity`.  For these now fixed
finite cylinder functions, graph convergence licenses a stage threshold
`M_q` at which their means, squared norms, and pairings with the first `q`
members of a fixed dense family of source cylinders are within `q^(-1)` of
their `gamma` values.  Increase `M_q` so that

```text
gap({0} union supp(Q_m))>q(L_q+2R_(j(q))+1)       for m>=M_q.  (2.5)
```

Choose `m_q>=M_q` and pull back

```text
w_q(x)=A_(L_q)h_(j(q))(x,Phi_(Q_(m_q))x).                     (2.6)
```

Cellular equivariance and (2.4) give

```text
||w_q o S-w_q||_2<=2C/L_q->0.                                (2.7)
```

Equations (1.3), (2.1)--(2.3), and the diagonal choice give

```text
w_q ->0 weakly in L2(nu),
||w_q||_2 ->||H||_2>0.                                       (2.8)
```

The source support in (2.6) consists of the anchor window and the `s`
translated response windows

```text
[-R_j,L+R_j],
d_i(m)+[-R_j,L+R_j],             1<=i<=s.                     (2.9)
```

They are disjoint by (2.5).  Thus fixed cellular weight controls only the
number `s+1` of blocks.  It does not control `R_j+L`, the number of atoms of
`h_j`, its Walsh `l1` norm, or the threshold complexity needed to recognize
the phase.

For any aperiodic mixing transformation, Rokhlin towers already provide
sets `B_q` with

```text
nu(B_q)->1/2,
nu(B_q triangle S^(-1)B_q)->0,                                (2.10)
```

while `1_(B_q)-1/2` stays bounded away from zero in `L2` and converges
weakly to zero.  This is not a cellular counterexample; it is the exact
functional-analytic stress showing why (2.7)--(2.8) do not contradict
mixing.  R-121 proves the stronger component-recovery version for graph
clusters, and R-264 shows that diagonal averaging or sublinear information
cost does not decondition such selectors.

## 3. Root-phase variance and the doubled-row theorem

Put

```text
N(x,y)=x_0y_0,          z=N-rho,
G=E_gamma(N|I_gamma),   g=G-rho,
beta=||g||_2^2.                                             (3.1)
```

Let

```text
c(k)=<z,z o D^k>_gamma.                                     (3.2)
```

### Lemma 3.1 (uniform Fejer/syndetic root covariance)

If `beta>0`, then

```text
lim_(L->infinity) sup_(a in Z)
 |1/L sum_(j=0)^(L-1)c(a+j)-beta|=0.                         (3.3)
```

Consequently some `L_0` has the property that every interval of length
`L_0` contains a `k` with `c(k)>=beta/2`.

#### Proof

Let `P_I` be invariant projection and
`A_L=L^(-1)sum_(j<L)D^j`.  The mean ergodic theorem gives
`A_Lz->P_Iz=g` in `L2`.  Since `D^a g=g`,

```text
1/L sum_(j<L)c(a+j)=<z,D^aA_Lz>,
|<z,D^a(A_Lz-g)>|<=||z||_2||A_Lz-g||_2,                      (3.4)
```

uniformly in `a`.  Also `<z,g>=||g||_2^2=beta`.  This proves
(3.3), and a positive interval average contains a term at least
`beta/2`.  QED.

Write

```text
Z_m(x)=chi_(1+Q_m)(x)=x_0(Phi_(Q_m)x)_0.                     (3.5)
```

For every **fixed** `k`, graph convergence gives

```text
c(k)=lim_m [E_nu Z_m(S^kZ_m)-rho_m^2]
    =lim_m [nu_hat((1+u^k)(1+Q_m))-rho_m^2].                  (3.6)
```

### Theorem 3.2 (ordinary doubled-row extraction)

If `beta>0`, there are increasing `k_j,m_j` such that

```text
k_j/gap({0} union supp(Q_(m_j)))->0                           (3.7)
```

and

```text
E_nu[Z_(m_j) S^(k_j)Z_(m_j)]-rho_(m_j)^2>=beta/3.             (3.8)
```

All `2(s+1)` sites in

```text
({0} union supp(Q_(m_j)))
 union(k_j+{0} union supp(Q_(m_j)))                           (3.9)
```

are pairwise separated.

#### Proof

Use Lemma 3.1 on successive far intervals to choose `k_j->infinity` with
`c(k_j)>=beta/2`.  With this `k_j` fixed, choose `m_j` far enough that
(3.6) is within `beta/6` and the gap in (3.7) exceeds `j k_j`.
The latter also prevents cross-copy collisions and proves (3.9).  QED.

This order of choices is essential:

```text
choose k_j from the limiting invariant phase,
then choose m_j using fixed-k_j graph convergence.            (3.10)
```

It does not license a prescribed same-stage value such as
`k_j=d_a(m_j)-d_b(m_j)`.  Theorem 3.2 raises the physical arity to a doubled
row.  Twofold mixing has no quantifier for the changing high-arity
functions `Z_m`.

If `beta=0` but `I_gamma` is nontrivial, finite Walsh characters span
`L2(gamma)`, so some

```text
F(x,y)=chi_P(x)chi_R(y)                                      (3.11)
```

has a nonconstant invariant projection.  Its graph pullback is
`chi_(P+RQ_m)`.  Repeating Lemma 3.1 and Theorem 3.2 gives two separated
copies of this fixed-block row.  Thus nonergodicity always produces a
bounded-finite-arity multiple-mixing defect, but need not produce one in
the root sector.

In particular, a literal nonergodic example satisfying the homogeneous
fixed-degree graph hypotheses with a genuinely mixing source would already
be a mixing-but-not-mixing-of-all-orders `Z` example.  It is not an
available neutral stress model.

## 4. The hard invariant root is excluded, not the soft projection

Assume now the least-order proper-row hypothesis in addition to twofold
mixing: for every fixed local sign `f`, the limiting row

```text
(f(S^aX))_(a in {0} union supp(Q_m))                           (4.1)
```

has product law on every proper collection.  This follows from mixing
through order `s` in the R-569 setup; for `s=2`, ordinary twofold mixing is
enough.

### Proposition 4.1 (no invariant literal root sign)

Under this proper-row hypothesis,

```text
N notin L2(I_gamma),
||E_gamma(N|I_gamma)||_2<1.                                  (4.2)
```

#### Proof

If `N` were invariant, then `N=N o D^k` almost surely for every fixed `k`,
and hence

```text
gamma_hat(1+u^k,1+u^k)=1.                                   (4.3)
```

By graph origin this is (0.6).  Put `g_k(x)=x_0x_k` and
`c(k)=E_nu g_k`.  Equation (4.3) says that the product of the `s+1` copies
of `g_k` in the separated row tends to one in `L2`.  In the limiting row,

```text
g_k^(0)=product_(i=1)^s g_k^(i)       almost surely.           (4.4)
```

The complement roles are independent by the proper-row hypothesis, so

```text
c(k)=c(k)^s.                                                  (4.5)
```

Mixing excludes the constant solutions of modulus one for sufficiently
large fixed `k`; the remaining fair hard-parity sector `c(k)=0` is exactly
the common-observable norm-one sector excluded by R-099 (and by the typed
Pinsker version R-105).  Thus `N` is not invariant.  Since `N` is a unit
sign, equality in the contraction
`||E(N|I_gamma)||_2<=||N||_2=1` would itself imply
`N in L2(I_gamma)`.  Hence the inequality is strict.  QED.

The distinction from Theorem 3.2 is exact.  A nonzero root mean gives

```text
E_gamma G=rho,                                                (4.6)
```

not `G=N` and not `beta>0`.  Even when `beta>0`, `G` is a soft conditional
mean, and its finite pullbacks are the growing moving functions of Section
2.  No global full-role decoder with bounded complexity has been produced.

## 5. Why Fourier nonnegativity and fixed weight give no limit exchange

Suppose the Fourier-square reduction gives

```text
nu_hat(A)>=0                  for every finite A.              (5.1)
```

Then every uncentered term in (3.6) is nonnegative.  This supplies no
uniformity in the two indices.  The elementary triangular array

```text
a_(m,k)=1_(k<=m)                                                 (5.2)
```

has nonnegative entries, zero Cesaro limit in `k` for every fixed `m`, and
fixed-`k` limit one as `m->infinity`.  In a mixing Bernoulli shift the
majority functions on windows of length `2m+1` realize the same phenomenon
with positive-definite correlations:

```text
a_(m,k)=E[M_(m,0)M_(m,k)]>=0,
a_(m,k)=0 for k>2m,
a_(m,k)->1 for every fixed k.                                (5.3)
```

Thus nonnegativity is compatible with spectral mass escaping toward the
invariant frequency.

Fixed `wt(Q_m)=s` does make `Z_m` in (3.5) a sign character of fixed weight
`s+1`.  But the invariant approximants in (2.6) are nonlinear functions of
growing windows, and even the root covariance in (3.8) involves two
changing complete rows.  A uniform Rajchman bound for this fixed-weight
family would be exactly a higher-order mixing theorem, not a consequence
of twofold mixing.  Positivity permits Fatou inequalities in the wrong
direction; it does not exchange

```text
lim_(L->infinity) average_k lim_(m->infinity)
with
lim_(m->infinity) lim_(L->infinity) average_k.                 (5.4)
```

## 6. A literal mixing-source soft-phase graph cluster

This stress satisfies every general phase-elimination input except the
homogeneous fixed-degree parity form.

Let `X=(X_t)` be fair iid.  Choose `R_m` with `R_m/m->infinity`, and put

```text
M_(m,t)=sign(sum_(j=-m)^m X_(t+j)),                            (6.1)

Y_t^(m)=X_t                         if M_(m,t)=+1,
Y_t^(m)=X_t X_(t+R_m)               if M_(m,t)=-1.             (6.2)
```

The odd window makes the sign unambiguous.  The map `C_m:X->Y^(m)` is a
finite-window shift-equivariant deterministic map.  Hence

```text
Gamma_m=(Id,C_m)_*nu                                          (6.3)
```

is stationary, and projection to its first coordinate is a measurable
inverse of the graph parametrization.  Every graph system
`(Gamma_m,D)` is therefore isomorphic to the fair Bernoulli shift and is
mixing.

For every fixed process window, the majority signs in (6.1) converge to
one common fair coin `Theta`, independent of the fixed source window.  This
follows from the central limit theorem, the `O(m^(-1/2))` majority
anti-concentration bound, and the fact that two fixed-shift windows differ
in only `O(1)` bits.  The far block `(X_(t+R_m))` is iid and independent of
both.  Consequently

```text
Gamma_m ->Gamma=(1/2)Delta_Id+(1/2)(nu tensor nu).             (6.4)
```

The two components are mutually singular and individually ergodic, so
`I_Gamma=sigma(Theta)` is nontrivial.  Its Fourier transform is

```text
Gamma_hat(P,R)=
  1                         if P=R=0,
  1/2                       if P=R!=0,
  0                         otherwise.                        (6.5)
```

Every coefficient is nonnegative.  Moreover

```text
E_Gamma N=1/2,
E_Gamma(N|I_Gamma)=1 on Delta_Id, 0 on nu tensor nu,
beta=1/4.                                                      (6.6)
```

This is a genuinely soft root projection: `N` is not invariant on the
product component, although its conditional mean detects the component.
It is also a literal nonzero-root mixing-source graph cluster, not an
abstract joining table.

What it does not have is

```text
C_m=Phi_(Q_m) with sup_m wt(Q_m)<infinity.                     (6.7)
```

The selector in (6.1) has growing Boolean/Walsh complexity and (6.2) is a
multiplexer rather than a parity cellular map.  Replacing it by (6.7) while
retaining (6.4) would cross the multiple-mixing frontier described after
Theorem 3.2.

For comparison, the static hidden-BSC mixture with a global selector
`Theta` and conditional correlations `theta_Theta in (0,1)` has

```text
Gamma_hat(P,R)=1_(P=R) E[theta_Theta^wt(P)],                   (6.8)
E(N|I)=theta_Theta.                                           (6.9)
```

It has mixing Bernoulli marginals, full support, nonnegative Fourier
coefficients, and an arbitrarily soft invariant root projection, but no
deterministic graph origin.  Equations (6.4)--(6.6) add the missing literal
graph origin at the cost isolated in (6.7).

## 7. Relation to R-121/R-264 and exact frontier

R-121 already proves that an invariant component can be recovered from
finite graph stages by conditioning on slow almost-invariant selectors,
and that those selectors are invisible to every fixed source test.  Section
2 specializes that limit-order ledger to complement-cellular graph laws:
fixed weight bounds the number of remote blocks, not selector complexity,
and the recovered component is still conditioned rather than unweighted.

R-264 proves that growing conditional squares and diagonal averaging can
retain a response with arbitrarily small invariance defect and sublinear
information cost.  Proposition 1.2 explains the corresponding joint-
joining geometry here: the invariant phase is independent of both
marginals and lives only in their synergy.  Neither a marginal factor nor
an entropy-rate contradiction is available.

The exact first unproved implication is

```text
beta>0 (or I_gamma nontrivial)
  => a bounded-complexity root detector whose pullback uses a
     same-stage cancellation shift k_m in Delta(supp(1+Q_m)). (7.1)
```

The licensed theorem chooses `k` first and `m` afterward.  Cancellation
requires `k=k_m` after seeing `Q_m`.  Exchanging those choices is the same
synchronized-scale obstruction as R-156 and the reverse moving-map boundary
in R-569.  Even successful synchronization initially leaves a doubled or
partially cancelled high-arity row; a bounded Laurent certificate is still
needed for two-point descent.

Accordingly:

* literal invariant root sign: excluded under proper-row hypotheses;
* soft nonconstant root projection: yields (3.8), not a contradiction;
* nontrivial phase orthogonal to the root: detected only by another finite
  character and again yields a doubled row;
* ergodicity of `gamma`: not proved from twofold mixing, fixed cellular
  weight, or Fourier nonnegativity;
* no Rokhlin or multiple-mixing counterexample is claimed.

The checker `verify_r575_graph_limit_phase.py` verifies the Fejer limit
orders, exact majority correlations and almost invariance, the soft graph
limit Fourier/root/component table, hidden-BSC moments, hard-root Laurent
doubling, fixed-weight separation, and the nonnegative triangular-array
obstruction.
