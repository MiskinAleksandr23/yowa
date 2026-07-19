# R-870: the strict scalar gate is already one positive three-row Schur return

## 0. Verdict

**NO DECOHERENCE PROOF / EXACT THREE-ROW REDUCTION / PSD, VAN DER CORPUT,
FINITE-CIRCUIT, SPECTRAL AND PINSKER FIREWALLS / ONE FINITE SUFFICIENT
LEMMA ISOLATED.**

Work on the Pinsker-localized mixing zero-entropy base supplied by R-865.
Fix bounded centered nonzero functions `phi,psi` and a literal two-packet
row

```text
xi_j=(U^(a_j)phi)(U^(b_j)psi)/||phi tensor psi||_2,        (0.1)
```

on one invertible mixing transformation, where all selected physical times
`{a_j,b_j}` are mutually escaping.  Assume the legal tail selector has

```text
||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta uniformly on late i<j,
0<theta<1.                                                (0.2)
```

The centeredness in (0.1) is essential.  Without it, even a Bernoulli
system has a strict constant weak component coming from the means.

R-870 finds no contradiction to (0.1)--(0.2).  Its strongest positive
sharpening is that the growing scalar `P/Q` tree is not needed.  Put

```text
C_(i,j)=<xi_i,xi_j>,             G_j=||xi_j||_2^2.         (0.3)
```

For one late fully separated triple `i<j<k`, the scalar Schur return is

```text
R_(i,j,k)
 =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k)
 =<xi_i,(I-P_j)xi_k>,                                    (0.4)

P_j=|xi_j><xi_j|/G_j.
```

The exact tail Gram law gives

```text
R_(i,j,k) ->theta-theta^2=theta(1-theta)>0.              (0.5)
```

Thus one finite six-time statement would close the entire strict branch:

### `G_centered-two-packet-three-row-Schur-release`

For fixed bounded centered `phi,psi` on a mixing zero-entropy base, every
fully separated triple of literal packet rows satisfying (0.2) obeys

```text
C_(i,k)-C_(i,j)G_j^(-1)C_(j,k) ->0.                      (0.6)
```

Equation (0.6) contradicts (0.5), so it is a finite sufficient lemma for
`G_graph-origin-scalar-return-decoherence`.  It is not proved here.
`P_j` is an abstract Hilbert projection, not a physical graph event or a
conditional expectation.  Accordingly (0.6) is best read in its purely
scalar correlation form, the first line of (0.4), rather than as a claimed
physical projection law.

Every tested soft mechanism stops exactly before (0.6).

1. The ideal Gram matrix

   ```text
   (1-theta)I_N+theta 11^*                               (0.7)
   ```

   is strictly positive for every `N` and every `0<theta<1`; all PSD
   determinants and Schur complements have the correct sign.
2. Writing `eta=weak-lim xi_j`, `||eta||^2=theta`, gives the exact
   common-plus-wanderer form

   ```text
   xi_j=eta+w_j,
   w_j ->0 weakly,
   ||w_j||^2 ->1-theta,
   <w_i,w_j> ->0 uniformly on late i<j.                  (0.8)
   ```

   Van der Corput/Cesaro averaging merely makes late block averages
   converge strongly to `eta`; it does not make `eta` zero.
3. Packet gaps can be thinned superlacunarly, eliminating every forced
   fixed bounded-coefficient two-level overlap circuit.  Same-one-`T`
   stationarity translates the whole obstruction but does not create a
   repeated difference.
4. Spectral calculus gives only

   ```text
   sigma_eta <=(sigma_phi * sigma_psi)
                    /||phi tensor psi||_2^2,             (0.9)
   ```

   with all measures Rajchman.  Convolution overlap is compatible with
   mixing; only an additional spectral-disjointness hypothesis closes.
5. On the localized base the Pinsker algebra is already the whole algebra.
   Zero entropy controls Følner blocks, not arbitrary sparse packet times.
   It supplies neither (0.6) nor a uniform moving-packet Blum--Hanson
   estimate.

There is an exact firewall showing that these failures are structural.
On any atomless mixing zero-entropy system choose statically independent
Rademacher functions `R_0,R_1,...` and put, for
`alpha^2=theta`, `beta^2=1-theta`,

```text
zeta_j=alpha R_0+beta R_j.                              (0.10)
```

Then the `zeta_j` are centered, uniformly bounded, have exactly the Gram
(0.7), have the common-plus-wanderer decomposition (0.8), and every fixed
orbit correlation is Rajchman because the underlying transformation is
mixing.  The transformation still has zero entropy.  The model does not
have the full literal graph-origin package (0.1), including the associated
cluster channel and its normalized spectral domination.  That package is
not absorbed by the soft Hilbert/stationary firewall.  The model is
therefore not a graph counterexample and does not show that bare two-factor
syntax is the sole missing analytic property.

The residual can be stated without the full `P/Q` tree:

> exclude a positive scalar complement return `theta(1-theta)` through one
> intermediate literal packet row, using the fact that all six physical
> times come from powers of the same zero-entropy mixing `T` and that both
> packet factors are fixed and centered.

This is still theorem-strength.  Indeed, the existence of a nonzero weak
packet limit in (0.1) is exactly the scalar form of a failure of threefold
mixing.  R-870 sharpens its finite analytic shape but proves neither the
Schur release, threefold mixing, universal multiple mixing, nor a same-one-
`T` counterexample.

---

## 1. Centeredness and the exact common-plus-wanderer core

Let

```text
eta=weak-lim_j xi_j.                                      (1.1)
```

The R-865 selector gives

```text
||eta||_2^2=theta.                                        (1.2)
```

Because `phi` and `psi` are centered and `|b_j-a_j|->infinity`, ordinary
twofold mixing gives

```text
int xi_j dmu ->0.                                         (1.3)
```

Thus `eta` is centered.  Conditional expectation in the R-865 derivation,
or weak-star compactness under the uniform bound in (0.1), also gives
`eta in L_infinity`.

Define exactly

```text
w_j=xi_j-eta.                                             (1.4)
```

Weak convergence gives `w_j->0` weakly.  Moreover,

```text
||w_j||_2^2
 =||xi_j||_2^2-2Re<eta,xi_j>+||eta||_2^2
 ->1-theta,                                               (1.5)
```

and for late `i<j`,

```text
<w_i,w_j>
 =C_(i,j)-<xi_i,eta>-<eta,xi_j>+theta ->0.               (1.6)
```

The convergence is tail-uniform after retaining the R-865 selector, since
each one-index term in (1.6) tends to `theta` and (0.2) is tail-uniform.
Equations (1.4)--(1.6) prove (0.8).

### 1.1 Why means cannot be allowed

Let a Bernoulli shift carry a centered sign `r` and take

```text
phi=1+epsilon r,              psi=1.                    (1.7)
```

For fully separated times,

```text
xi_j=U^(a_j)phi/||phi||_2,
||xi_j||_2=1,
<xi_i,xi_j> ->1/(1+epsilon^2) in (0,1).                 (1.8)
```

The weak common component is the normalized constant.  This occurs in a
system mixing of all orders.  Hence any uncentered formulation of the
scalar gate is false.  In the R-865 route, `phi,psi in H` eliminate this
trivial mechanism and make the nonzero `eta` a genuine pure-top response.

---

## 2. Positive definiteness accepts every strict parameter

For a fixed late `N`-row block, (0.2) idealizes its Gram matrix as (0.7).
The eigenvalues are

```text
1-theta                    with multiplicity N-1,
1+(N-1)theta               with multiplicity 1.          (2.1)
```

Therefore

```text
det G_N=(1-theta)^(N-1)[1+(N-1)theta]>0.                (2.2)
```

No principal-minor or determinant contradiction is available.  The exact
Hilbert realization

```text
e_j^theta=sqrt(theta)e_0+sqrt(1-theta)e_j               (2.3)
```

has precisely this Gram matrix.

For three rows the projection onto the middle vector gives

```text
<e_i^theta,P_j e_k^theta>=theta^2,
<e_i^theta,(I-P_j)e_k^theta>=theta(1-theta).            (2.4)
```

The positive complement in (2.4) is not a PSD defect; it is required by a
strictly positive Schur complement.  In particular, a determinant argument
cannot prove (0.6) without an additional graph-specific equality.

The `N`-old-row version is equally compatible.  A new ideal row has squared
projection onto their span

```text
d_N(theta)=N theta^2/[1+(N-1)theta] ->theta,             (2.5)
```

and residual tending to `1-theta`.  More rows retain rather than exhaust
the wandering component.

---

## 3. Van der Corput returns the common component

Take a late block `B_N` of `N` selected rows and put

```text
A_N=N^(-1)sum_(j in B_N)xi_j.                            (3.1)
```

The ideal Gram gives

```text
||A_N||_2^2
 ->theta+(1-theta)/N.                                    (3.2)
```

Also `<eta,A_N>->theta`, so

```text
||A_N-eta||_2^2 ->(1-theta)/N.                          (3.3)
```

Thus Cesaro averaging proves strong recovery of `eta`, not its
disappearance.  The arbitrary-vector van der Corput inequality simply
repackages the positive average correlations in (0.2).

For every fixed block, ordinary mean ergodicity gives

```text
M^(-1)sum_(n<M)U^n(A_N-int A_N) ->0.                    (3.4)
```

Sending `N` first replaces `A_N` by `eta`, whose orbit Cesaro average also
tends to zero because `eta` is centered.  Both iterated orders are therefore
compatible; no invariant vector is produced.

One sufficient but theorem-strength alternative would be the uniform
packet Blum--Hanson statement

```text
||N^(-1)sum_(j in B_N)xi_j||_2 ->0                      (3.5)
```

for every fully separated moving packet block.  Equation (3.2) shows that
(3.5) is exactly what is missing.  Ordinary Blum--Hanson applies to remote
translates of one fixed vector, not to the changing internal packet shapes
in (0.1).

Stationarity adds no independent copies.  Translating the whole block by
one anchor sends its common part to `U^n eta`; sufficiently sparse anchors
make those fixed-vector orbit copies nearly orthogonal by mixing.  A
zero-entropy mixing process may nevertheless have nearly maximal entropy
on a freely chosen sparse set, so this orthogonal anchor replication has no
entropy cost contradiction.

---

## 4. No finite overlap circuit is forced

Write the two-site packet shape and its directed gap as

```text
P_j={a_j,b_j},                 d_j=b_j-a_j.             (4.1)
```

Two translates of `P_i` and `P_j` share both sites if and only if

```text
d_i=+d_j  or  d_i=-d_j.                                  (4.2)
```

Indeed two common sites preserve their directed difference, and equality
of the directed differences aligns the two packets by one translation.

Since `|d_j|->infinity`, every selector has a further subsequence with

```text
|d_(j_(n+1))|>n[1+sum_(t<=n)|d_(j_t)|].                 (4.3)
```

This superlacunary thinning preserves (0.2).  At a relation whose newest
retained stage is `n+1`, it removes every nontrivial integer relation with

```text
max_t |c_t|<=n.                                           (4.4)
```

Indeed the newest nonzero term has modulus at least `|d_(j_(n+1))|`, while
the sum of all older terms has modulus at most
`n sum_(t<=n)|d_(j_t)|`.  Equivalently, for every fixed coefficient bound
`B`, delete a finite prefix and no later relation with all coefficients
bounded by `B` survives.  Bounding only the newest coefficient is
insufficient because older coefficients can be arbitrarily large.  This
removes repeated gaps, two-level diamonds, and every prescribed finite
packet-overlap circuit after its finite coefficient catalogue is frozen.

The full three-point row signatures

```text
{+/-a_j,+/-b_j,+/-(b_j-a_j)}                             (4.5)
```

can likewise be thinned away from all previously retained signatures, as
in the audited R-851 selector.  Relations internal to one row remain, but
they do not connect two different levels into a fixed recurrence.

Therefore a successful circuit argument must use an analytic consequence
of the whole infinite same-sequence family, not a combinatorial overlap
which the hypotheses force in some fixed finite block.

---

## 5. The spectral ledger is compatible with strict return

Let `v=phi tensor psi`.  This paragraph uses the conditional channel in the
R-865 cluster, not pointwise multiplication inside one copy of the system.
The remote `(y,z)` marginal is `mu^2`, the channel intertwines
`U tensor U` with `U`, and `eta=Kv/||v||`.  For every
trigonometric polynomial `p`, contraction gives

```text
||p(U)eta||_2^2
 <=||p(U tensor U)v||_2^2/||v||_2^2.                    (5.1)
```

Equivalently,

```text
sigma_eta <=sigma_v/||v||_2^2,
sigma_v=sigma_phi * sigma_psi.                          (5.2)
```

The second identity in (5.2) is the tensor-product spectral identity on
`L2(mu^2)`.  No claim is made that the spectral measure of the pointwise
product `phi psi` inside one arbitrary system equals this convolution.
The measure inequality follows from (5.1) first for nonnegative
trigonometric polynomials by Fejer--Riesz factorization and then for
nonnegative continuous functions by uniform approximation.

Mixing makes the centered spectral measures in (5.2) Rajchman and
atomless.  This is consistent with (5.2): for example Haar measure is its
own convolution and supports arbitrary positive submeasures.  Neither
Rajchman decay nor absence of atoms forces `eta=0`.

There is a genuine positive spectral subcase:

```text
sigma_(U|H) perpendicular
  sigma_((U tensor U)|(H tensor H))
 ->eta=0.                                                (5.3)
```

More locally it suffices that `sigma_phi*sigma_psi` be singular to every
nonzero spectral measure of `U|H`.  But general mixing transformations need
not satisfy this disjointness, and zero entropy supplies no such theorem.

Spectral analysis therefore locates the admissible convolution branch; it
does not prove the three-row factorization (0.6).

---

## 6. Zero entropy and Pinsker give no extra release

The localization chronology is correct and useful: it closes the
`theta=1` rank-one decoder edge in R-865.  In the present strict branch,
however, the completed Pinsker algebra of the localized base is the whole
probability algebra.  Conditional expectation onto it is the identity, so
the relative-`K` theorem adds no independence between the moving packet
functions.

For every finite partition of every mixing system, including a zero-
entropy one, one can recursively choose a density-zero sequence of times
whose sampled partition entropy is arbitrarily close to the sum of the
single-time entropies.  This is obtained by applying ordinary mixing to the
already frozen finite join before choosing the next time.  Hence zero
entropy on Følner intervals does not bound the information carried by an
arbitrary superlacunary set such as (4.3).

Nor is there a hard secret to which R-823/R-847 entropy arguments apply.
For `0<theta<1`, the packet only has a strict conditional response; no
equality decoder, process privacy, finite quasigroup, or reverse reader has
been proved.  Importing any of those structures would change the problem.

### 6.1 Exact soft firewall on a genuine zero-entropy mixing base

Take any atomless mixing zero-entropy transformation.  Since its underlying
probability space is standard and atomless, choose statically independent
fair signs

```text
R_0,R_1,R_2,...                                           (6.1)
```

as bounded measurable functions.  For a rational-square parameter, or in
general with real coefficients, put

```text
zeta_j=sqrt(theta)R_0+sqrt(1-theta)R_j.                  (6.2)
```

Then exactly

```text
int zeta_j=0,
||zeta_j||_2=1,
<zeta_i,zeta_j>=theta          (i!=j),                    (6.3)
zeta_j ->sqrt(theta)R_0 weakly.                           (6.4)
```

The functions are uniformly bounded by
`sqrt(theta)+sqrt(1-theta)`.  Because the given `T` is mixing, every fixed
centered pair among their orbit translates has correlation tending to
zero.  Their spectral measures are Rajchman, all PSD and Cesaro formulas of
Sections 2--3 hold exactly, and the dynamical entropy remains zero.

This model omits the full literal graph-origin package (0.1): the index `j`
is a static orthogonal catalogue, not a pair of remote powers of two fixed
functions, and no associated cluster channel `K` supplies the normalized
spectral domination of Section 5.  It is not a same-one-`T` graph
counterexample.  It proves only that stationarity, zero entropy, PSD, van
der Corput, Cesaro recovery and Rajchman decay, without that full package,
cannot imply (0.6).

---

## 7. The finite sufficient lemma and final status

The smallest non-tautological return statement exposed by the `P/Q` route
uses only three packet rows.

### Lemma 7.1 (finite centered-packet Schur release; sufficient, open)

Let `T` be an invertible mixing automorphism of a standard probability space
with zero entropy.  Fix nonzero
`phi,psi in L_infinity(mu) intersect L2_0(mu)` and define every normalized
literal packet row by

```text
xi_l=(U^(a_l)phi)(U^(b_l)psi)/||phi tensor psi||_2.
```

Let `i_n<j_n<k_n` be signed packet rows such that all six physical times are
mutually escaping.  Suppose

```text
G_(j_n)->1,
C_(i_n,j_n), C_(j_n,k_n), C_(i_n,k_n)->theta in (0,1).
                                                               (7.1)
```

Then

```text
C_(i_n,k_n)
 -C_(i_n,j_n)G_(j_n)^(-1)C_(j_n,k_n) ->0.             (7.2)
```

If Lemma 7.1 were proved, (7.1) itself would make the left side tend to
`theta(1-theta)>0`, a contradiction.  Hence it closes the strict R-865
branch and, together with the already closed `theta=1` edge, proves the
threefold step.

Lemma 7.1 is a scalar factorization of three four-time correlations.  It
is not ordinary twofold mixing: each `C` is evaluated on a simultaneously
moving four-time rectangle.  It is not a consequence of PSD, since its
failure is the positive Schur return in (2.4).  And it must be proved from
literal factorization (0.1), because the firewall (6.2) violates (7.2)
inside a genuine mixing zero-entropy system.

The ledger is therefore:

```text
strict tail Gram theta
 ->bounded common-plus-orthogonal-wanderer decomposition;    PROVED

N-row PSD / all determinants
 ->contradiction for 0<theta<1;                              FALSE

van der Corput / packet Cesaro
 ->strong average recovery of eta, not eta=0;                PROVED

fixed finite repeated-difference circuit
 ->forced by arbitrary row chronology;                       FALSE
                                                   superlacunary thinning

spectral domination
 ->convolution-type necessary condition;                     PROVED

spectral disjointness subcase
 ->eta=0;                                                    PROVED

zero entropy / full Pinsker algebra
 ->uniform sparse-packet decorrelation;                       NOT PROVED

three-row scalar Schur return
 ->theta(1-theta)>0;                                         PROVED

literal centered two-packet graph origin
 ->three-row Schur release (7.2);                             OPEN
                         G_centered-two-packet-three-row-Schur-release

G_graph-origin-scalar-return-decoherence;                    OPEN
threefold mixing from current inputs;                         OPEN
universal multiple mixing;                                   OPEN
same-one-T counterexample;                                   NONE.
```

The exact remaining obstruction is the positive private component which
avoids one literal middle packet row and returns coherently to the third.
