# R-586: positive linear replica decoders and the shared-label wall

## 0. Verdict

Work in the R-566 homogeneous Fourier-square normal form.  Thus one fair
stationary sign `Z` on one invertible system has

```text
phi(a):=E chi_a(Z)>=0                         for every a,
phi(1)=0,
phi(P_m)->rho>0                              (wt(P_m)=r),
phi(1+u^n)->0                                (|n|->infinity),  (0.1)
```

where the supports of the normalized rows `P_m` separate and all proper
row limits are product.  Normalize the marked site of a row to exponent
zero and write

```text
P_j=1+d_j,
G=Z_0=chi_1(Z),
D_j=chi_(d_j)(Z),
R_j=GD_j=chi_(P_j)(Z).                        (0.2)
```

R-586 replaces the majority decoder of R-562 by the positive linear
decoder

```text
A_K=(rho K)^(-1)sum_(j=1)^K D_j.              (0.3)
```

This is a materially different analytic object.  In the favorable binary
symmetric-channel star it has

```text
||A_K-G||_2^2=(1-rho^2)/(rho^2K),
||A_K||_infinity<=rho^(-1),
Walsh-l1(A_K)=rho^(-1).                        (0.4)
```

The bounded Walsh mass is real.  It does not close the descent.  There are
two separate obstructions, and keeping them separate is essential.

1. **R-566 positivity alone does not imply (0.4).**  In the licensed
   R-108 conditional-iid row limit put

   ```text
   q(x)=E(D_1|x).
   ```

   The projected pure-top row law gives only

   ```text
   E(q|G)=rho G.                                      (0.5)
   ```

   The exact error is

   ```text
   ||A_K-G||_2^2
    =E(q^2)/rho^2-1 +(1-E(q^2))/(rho^2K).             (0.6)
   ```

   Its limiting residual is
   `||q-rho G||_2^2/rho^2`.  A finite hidden-tag model below has every
   Walsh coefficient nonnegative, the exact projected pure-top law, and a
   positive residual.  Thus conditional iid over the full anchor must not
   be silently replaced by conditional iid over the one-bit mark.
2. **Granting the strongest lawful BSC thinning still leaves a shared-label
   wall.**  Put

   ```text
   B_K=GA_K=(rho K)^(-1)sum_j R_j.                    (0.7)
   ```

   Then `B_K` is close to one.  For a Laurent occurrence set `E` of size
   `C`, however,

   ```text
   product_(e in E) U^eB_K
    =(rho K)^(-C)sum_(ell:E->[K])
       chi_(sum_e u^eP_(ell(e)))(Z).                  (0.8)
   ```

   There are `K^C` label maps.  A binomial certificate for one row controls
   a constant-label map; even in the optimistic common-shape case there
   are only `K` such maps.  Their fraction is

   ```text
   K^(1-C),                                           (0.9)
   ```

   and their coefficient mass is `rho^(-C)K^(1-C)`.
   Improving the linear decoder by increasing `K` makes this synchronized
   sector smaller.

Because every coefficient in (0.8) is nonnegative, there is no
cancellation.  But the inequality points the wrong way: the large mixed
sector can carry the whole near-unit value.  Positivity yields only some
moving mixed support with coefficient at least approximately `rho^C`; it
does not transfer that mass to the certified binomial term.

The failure is exact in one fixed primitive mixing source.  For

```text
P=1+u+u^2,
q_M=(1+u^(3M))/P,              wt(q_M)=2M,             (0.10)
```

the canonical biased-syndrome recurrence has

```text
phi_P(Pa)=rho^wt(a),           phi_P(b)=0 off (P).     (0.11)
```

Widely separated translates of the fixed syndrome sign give an exact
normalized linear average.  Every mixed-label term in the `2M`-fold
expansion has value `rho^(2M)` and their normalized sum is one, while the
constant-label sector has total contribution `K^(1-2M)` and the escaping
two-point coefficient is exactly

```text
phi_P(1+u^(3M))=rho^(2M)->0.                           (0.12)
```

This source is fair at the coordinate level, Fourier nonnegative, and
mixing of all orders.  It is a stress for the proposed collective
inequality, not a Rokhlin counterexample: its positive rows are translates
of one fixed local `P`, not internally separated bad `r`-rows.

Thus the only surviving collective conclusion is a positive coefficient
on a moving mixed-label support.  A successful descent would still have to
produce fixed centered observables `F,H`, a constant `c>0`, and escaping
integers `n_m` such that

```text
|<F,U^(n_m)H>|>=c.                                    (0.13)
```

Neither Fourier nonnegativity, conditional-iid thinning, bounded decoder
Walsh mass, nor common Laurent multiples supplies (0.13).  No order descent
is claimed.

---

## 1. The exact conditional-iid response

Let the R-108 relative replica limit be

```text
lambda_K(dx,dy^1,...,dy^K)
 =mu(dx)product_(j=1)^K kappa_x(dy^j).                (1.1)
```

Let `D(y)` be the complete remote-row parity, and put

```text
q(x)=integral D(y)kappa_x(dy).                        (1.2)
```

Conditional on `x`, the signs `D_j=D(y^j)` are iid with mean `q(x)`.
The one-row projected limiting law from R-566 is

```text
P(G=g,D=d)=1/4(1+rho gd),                              (1.3)
```

so

```text
E q=0,              E(Gq)=rho,
E(q|G)=rho G.                                         (1.4)
```

The last identity is a projection onto the sigma-algebra generated by the
marked sign.  It is not the full conditional-response identity

```text
q=rho G.                                               (1.5)
```

The distinction is invisible in one row and appears in two replicas:

```text
E(D_iD_j)=E(q^2)                         (i!=j),       (1.6)
E(q^2)-rho^2=||q-rho G||_2^2.                         (1.7)
```

Equation (1.7) follows from `E(Gq)=rho` and `G^2=1`.
Coefficient nonnegativity gives `E(D_iD_j)>=0`; it does not turn (1.6) into
`rho^2`.

The physical quantifier is the usual fixed-first one.  For every fixed
`K`, finite family of cylinder tests, accuracy, and separation threshold,
R-108 supplies sufficiently late ordinary graph rows whose joint law
approximates (1.1).  It does not supply one finite stage uniform in all
`K`, and it does not replace conditioning on `x` by conditioning on `G`.

## 2. Exact positive linear decoder theorem

### Theorem 2.1 (full-anchor error formula)

For `0<rho<1`, define `A_K` by (0.3) in (1.1).  Then

```text
E(A_KG)=1,
E(A_K^2)=1/(rho^2K)+(K-1)E(q^2)/(rho^2K),             (2.1)
```

and (0.6) holds.  In particular,

```text
A_K ->G in L2     iff     q=rho G a.s.                (2.2)
```

#### Proof

Conditional independence gives

```text
E D_j^2=1,
E D_iD_j=E(q^2)                  (i!=j),
E GD_j=E Gq=rho.                                  (2.3)
```

Expanding the square of (0.3) proves (2.1), and subtracting
`2E(A_KG)-E(G^2)=1` gives (0.6).  Equation (1.7) proves (2.2).  QED.

For literal row characters, without first passing to an exact relative
limit, put

```text
gamma_(ij)=E(D_iD_j)=phi(P_i+P_j).                    (2.4)
```

The direct finite Gram identity is

```text
||A_K-G||_2^2
 =(1-rho^2)/(rho^2K)
  +(rho^2K^2)^(-1)sum_(i!=j)(gamma_(ij)-rho^2),       (2.5)
```

when `E(GD_j)=rho` exactly.  If the anchor and mixed moments are each
within `delta` of their ideal values, then

```text
||A_K-G||_2^2
 <=(1-rho^2)/(rho^2K)+delta/rho^2+2delta/rho.         (2.6)
```

R-566's Bochner inequality is precisely a lower bound on the mixed Gram
average required to make the right side of the exact square nonnegative.
It supplies no upper bound forcing the second term of (2.5) to vanish.

### 2.1 Exact nonnegative hidden-tag stress

Let `G,H` be independent fair signs, choose

```text
rho>0, eta>0,             rho+eta<=1,                 (2.7)
q(G,H)=G(rho+eta H),                                   (2.8)
```

and, conditional on `(G,H)`, take the `D_j` iid with mean `q(G,H)`.
Then

```text
E(D_j|G)=rho G,
E(D_iD_j)=rho^2+eta^2,                                (2.9)
```

so every one-row projection is the exact BSC law (1.3), while

```text
lim_(K->infinity)||A_K-G||_2^2=eta^2/rho^2.           (2.10)
```

All Walsh coefficients of `(G,H,D_1,...,D_K)` are nonnegative.  Indeed,
for `a,b in {0,1}` and a set `S` of `k` decoder labels,

```text
E[G^a H^b product_(j in S)D_j]
 =E[G^(a+k)H^b(rho+eta H)^k].                         (2.11)
```

It vanishes unless the `G` parity is even; when it survives, expansion of
the last factor retains only terms whose `H` parity is `b`, all with
nonnegative coefficients.

For `s=r-1` remote roles, replace each `D_j` by `s` fair signs uniform
subject to their product being `D_j`.  Conditional on `(G,H)`, one row has

```text
P(y|G,H)=2^(-s)(1+q(G,H)product_i y_i).               (2.12)
```

After averaging out `H`, its anchor-plus-row law is exactly

```text
2^(-r)(1+rho G product_i y_i),                        (2.13)
```

and every proper row face is fair product.  Incomplete-row Walsh moments
vanish, so the full lifted finite law remains Fourier nonnegative.  This is
an exact replica-level stress.  It is not asserted to be the graph law of
one mixing integer action.

## 3. The favorable BSC branch

Now grant (1.5).  This is the strongest favorable branch: it is exact under
the full response identity used in R-217, and it is the marked limit after
the licensed empirical/Ramsey BSC thinning when that report's Gram package
is available.  It is not inferred from positivity alone.

Theorem 2.1 becomes (0.4).  More explicitly,

```text
E(A_KG)=1,
E(A_K^2)=1+(1-rho^2)/(rho^2K),
epsilon_K:=||A_K-G||_2=sqrt(1-rho^2)/(rho sqrt(K)).   (3.1)
```

Because `A_K` is a positive sum of `K` row characters,

```text
||A_K||_infinity<=rho^(-1),
sum_S |Ahat_K(S)|<=rho^(-1).                          (3.2)
```

Equality holds in the second formula when the `D_j` are distinct
characters.  Multiplying by the marked sign gives the near-unit polynomial

```text
B_K=GA_K=(rho K)^(-1)sum_j chi_(P_j)(Z),              (3.3)
||B_K-1||_2=epsilon_K,
||B_K||_infinity<=rho^(-1).                           (3.4)
```

No threshold has been taken.  Thresholding `A_K` returns to majority/Bayes
hardening and to the nonlinear occurrence obstruction of R-562/R-570; that
is explicitly not the R-586 route.

The fixed-first ordinary realization remains legal.  Choose `K` and all
finite tests first, realize the BSC star to a sufficiently small error by
late graph rows, and then form (3.3).  A diagonal may let `K` grow only by
choosing a new later physical stage for each named finite `K`.

## 4. Products, positive expansion, and the exact selector cost

Let `E={e_1,...,e_C}` be any finite Laurent occurrence set.  Put

```text
W_(K,E)=product_(c=1)^C U^(e_c)B_K.                   (4.1)
```

### Proposition 4.1 (safe analytic and Walsh ledgers)

Without any independence after the shifts,

```text
||W_(K,E)-1||_2
 <=epsilon_K sum_(t=0)^(C-1)rho^(-t)
 <=C rho^(-(C-1))epsilon_K,                           (4.2)
Walsh-l1(W_(K,E))<=rho^(-C).                          (4.3)
```

#### Proof

Telescope the product in (4.1) around one.  At the `t`th replacement, the
preceding factors have sup norm at most `rho^(-t)` and the replaced factor
has `L2` error `epsilon_K`.  Summing proves (4.2).  Submultiplicativity of
Walsh `l1`, together with (3.2), proves (4.3).  QED.

Thus the bounded decoder mass is not certificate-length-free.  To make the
safe error at most `delta`, it suffices, and this bound requires at least
the scale

```text
K >=(1-rho^2)C^2/(delta^2 rho^(2C)).                  (4.4)
```

If the shifted averages happen to use disjoint independent input blocks,
the exact stronger formula is

```text
||W_(K,E)-1||_2^2
 =[1+(1-rho^2)/(rho^2K)]^C-1.                        (4.5)
```

The selector obstruction below persists even under this ideal bound.

### Proposition 4.2 (collective label expansion)

Distributivity gives the pointwise identity

```text
W_(K,E)
 =(rho K)^(-C)sum_(ell:E->[K]) chi_(S_ell)(Z),
S_ell=sum_(e in E)u^eP_(ell(e)).                      (4.6)
```

All scalar expansion coefficients are positive.  In the R-566 normal
form, all expectations `phi(S_ell)` are also nonnegative.  Therefore

```text
E W_(K,E)
 =(rho K)^(-C)sum_ell phi(S_ell)>=0.                  (4.7)
```

If the left side is at least `1-delta`, pigeonhole gives

```text
max_ell phi(S_ell)>=rho^C(1-delta).                   (4.8)
```

This is the one surviving collective inequality.  It selects a moving
mixed support `S_ell`, not a binomial and not a translate of a fixed
observable.  When certificate length grows, even its lower bound decays.

For a label map let `b(ell)=|ell(E)|`.  The number of maps using at most
`b` labels is bounded by

```text
sum_(t=1)^b binom(K,t)t^C.                            (4.9)
```

Their total expansion coefficient mass is at most

```text
(rho K)^(-C)sum_(t=1)^b binom(K,t)t^C.                (4.10)
```

For fixed `b<C` this is `O_(b,C,rho)(K^(b-C))`.  In particular, the
constant-label maps have

```text
number=K,
fraction of label maps=K^(1-C),
coefficient mass=rho^(-C)K^(1-C).                    (4.11)
```

Combining (4.4) with (4.11) shows the direction of the tradeoff.  For
`C>=2`, every increase in `K` that hardens the linear decoder decreases the
mass of the certificate-compatible sector.  Under the safe error
requirement, that mass is at most

```text
rho^(-C)
 [(1-rho^2)C^2/(delta^2rho^(2C))]^(1-C).             (4.12)
```

No selector-free lower bound remains as `C` grows.

Nonnegativity cannot reverse (4.7).  Dropping the mixed terms proves an
upper bound on a certified coefficient, not a lower bound.  To lower-bound
the certified sector one would need an independent upper bound on the sum
of all mixed-label terms.  Neither positive definiteness nor
`phi>=0` supplies one; R-568 already shows that the latter is not FKG,
GKS, or support monotonicity.

## 5. Common Laurent multiples do not synchronize labels

Fix finitely many normalized full-row polynomials `P_1,...,P_K`.  Their
least common multiple has constant term one and, by the finite-field
binomial theorem of R-562/R-564, divides one binomial.  Hence there are

```text
B=1+u^L,
q_j=B/P_j,
C_j=wt(q_j),
P_jq_j=B.                                             (5.1)
```

For the `j`th certificate word use `E_j=supp(q_j)` in (4.6).  The single
label map

```text
ell(e)=j                 for every e in E_j             (5.2)
```

has

```text
S_ell=P_jq_j=B,                                      (5.3)
```

so it is the desired escaping two-point character.  A mixed map instead
has

```text
S_ell=sum_(e in E_j)u^eP_(ell(e)),                   (5.4)
```

and (5.1) says nothing about (5.4).

If all `C_j=C` and the `K` words are averaged, the total scalar coefficient
on the `K` named certified maps is only

```text
(rho K)^(-C).                                        (5.5)
```

The more optimistic mass `rho^(-C)K^(1-C)` in (4.11) occurs only when all
constant labels are compatible with the same occurrence set, for example
for translates of one fixed shape after rebasing.  Thus (4.11) already
gives the best possible version of the proposed common-multiple shortcut;
the genuine changing-row case is worse.

A shared random label across all `C` occurrences would select (5.2), but
that is exactly the missing synchronization.  Independent labels are what
produce the accurate empirical decoder.  Reusing one selector after the
collision shifts is not supplied by R-108's ordinary relative replicas and
would create a new moving auxiliary observable.

If the `D_j` were literal escaping translates `U^(a_j)D` of one fixed sign
`D`, then the convex combination in (0.3) would already be a convex average
of fixed-observable correlations.  Twofold mixing would close that branch.
The graph replicas instead have row-dependent internal polynomials `d_j`.
Applying the separate multipliers `q_j` is a label-controlled operation,
not one common bounded operator on `L2`.

## 6. One fixed primitive recurrence saturates the mixed sector

Take

```text
P=1+u+u^2,
0<rho<1.                                                (6.1)
```

The canonical primitive recurrence of R-566/R-568 is a fair,
all-orders-mixing sign process `X` whose syndrome signs

```text
Y_n=chi_(u^nP)(X)                                      (6.2)
```

are iid with mean `rho`.  Its full Fourier law is (0.11), so every
coefficient is nonnegative.

For `M>=1`, polynomial division gives

```text
q_M=(1+u^(3M))/P
    =(1+u)sum_(t=0)^(M-1)u^(3t),
C_M=wt(q_M)=2M.                                       (6.3)
```

Choose translations `a_1,...,a_K` so far apart that all sites

```text
a_j+e,                  j<=K, e in supp(q_M),          (6.4)
```

are distinct, and put

```text
B_K=(rho K)^(-1)sum_j Y_(a_j).                        (6.5)
```

Then (6.5) has mean one and the exact one-block error

```text
||B_K-1||_2^2=(1-rho^2)/(rho^2K).                    (6.6)
```

The shifted blocks `U^eB_K`, `e in supp(q_M)`, depend on disjoint iid
syndrome sites, so

```text
E product_(e in supp(q_M))U^eB_K=1,                  (6.7)
```

and their product error is exactly (4.5) with `C=2M`.

Expand (6.7) by label maps.  Because every pair in (6.4) is distinct, each
map selects a quotient polynomial of weight exactly `2M`.  Equation (0.11)
therefore assigns every one of the `K^(2M)` terms the same value
`rho^(2M)`, and the normalized sum is exactly one.

For a constant label `j`, however,

```text
product_(e in supp(q_M))Y_(a_j+e)
 =chi_(u^(a_j)Pq_M)(X)
 =X_(a_j)X_(a_j+3M).                                  (6.8)
```

There are only `K` such maps.  Their total contribution to (6.7) is

```text
K^(1-2M),                                             (6.9)
```

and each desired endpoint coefficient is

```text
E X_(a_j)X_(a_j+3M)=rho^(2M)->0.                     (6.10)
```

Thus one fixed mixing source simultaneously realizes:

* global Fourier nonnegativity;
* a positive linear average with exact `K^(-1/2)` error;
* bounded decoder Walsh mass;
* exact scalar binomial identities;
* ideal independence between the shifted empirical blocks;
* complete domination by mixed-label terms;
* decay of every certified escaping two-point coefficient.

The stress deliberately begins only at the near-unit `B_K` layer.  It does
not realize the preceding shared-anchor decoder in one homogeneous lane,
and it misses the target's internally separated bad rows: the `Y_(a_j)`
are translates of the same local syndrome sign.  It therefore does not
disprove multiple mixing.  It proves that no inequality using only the
listed collective positivity, averaging, and certificate properties can
transfer mass to the binomial sector.

## 7. Exact frontier

The R-586 ledger proves the following.

* The positive decoder has bounded Walsh `l1` and an exact error formula.
* In a general R-108 relative replica, that formula retains the full-anchor
  variance `||q-rho G||_2^2/rho^2`; R-566 positivity does not remove it.
* In the favorable BSC branch, arbitrarily accurate positive linear
  decoding is legal with fixed-first ordinary quantifiers.
* A `C`-fold Laurent expansion has `K^C` label maps, while any bounded-label
  synchronized sector has vanishing `O(K^(b-C))` mass.
* Positivity yields the mixed-support bound (4.8), but no lower bound on a
  named binomial coefficient.
* Common multiples are label-dependent and do not turn the empirical
  mixture into remote translates of one fixed observable.

The first sufficient new theorem would have to provide both

```text
q=rho G                                                   (7.1)
```

in the relevant scalar response, or lawfully pass to the favorable BSC
thinning, **and** a positive-density family of label maps whose supports
all reduce to

```text
a+u^(n_m)b                                               (7.2)
```

for two fixed finite shapes `a,b` and `|n_m|->infinity`.  Equation (7.2)
would give a two-point coefficient between fixed observables.  A single
constant-label selector among `K^C` maps is not positive density.

Thresholding `A_K`, applying a binomial certificate to one nonlinear
decoder, or demanding certificate weight times qualitative decoder error
to vanish would repeat R-562.  R-586 instead shows that even the positive
linear/bounded-Walsh alternative stops at the mixed-label synchronization
wall.

No unrestricted multiple-mixing conclusion or counterexample is claimed.

## 8. Verification artifacts

`verify_r586_positive_linear_decoder.py` checks exactly:

* the full-anchor error formula and its favorable BSC specialization;
* the `rho^(-1)` Walsh-mass ledger;
* the hidden-tag residual;
* nonnegativity of every finite hidden-tag Walsh coefficient;
* the projected BSC response and the finite Gram identity.

`verify_r586_collective_certificates.py` checks exactly:

* common binary binomial multiples for several distinct polynomials;
* `wt((1+u^(3M))/(1+u+u^2))=2M`;
* the complete mixed-label expansion in the fixed primitive recurrence;
* constant-label count and contribution `K^(1-C)`;
* bounded-label pattern counts;
* the ideal independent-product error (4.5);
* the safe-error versus selector-mass direction.

Both checkers pass.  Infinite mixing and the R-108/R-566 origin statements
are proved in their source reports and are not inferred from finite
experiments.
