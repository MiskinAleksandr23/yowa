# R-908: zero-rate screening survives mixing, fixed readers and scalar cycles

## 0. Verdict

**UNIFORM POSITIVE ONE-SITE MUTUAL INFORMATION DOES NOT TENSORIZE EVEN ON
ONE MIXING ZERO-ENTROPY SCALAR SYSTEM / PURE-POINT, APERIODIC ROTATION AND
MIXING CONTINUOUS-SPECTRUM FIREWALLS SEPARATED / AN EXACT NEAR-LITERAL
FIXED-READER PRODUCT MODEL REALIZES THE STRICT GRAM, THE MOVING `o(N)`
BOUND AND EVERY SCALAR CYCLE / THAT MODEL FAILS PRECISELY AT CENTERING AND
FULL ENDPOINT SEPARATION / FULLY SEPARATED BELOW-GAP BLOCKS HAVE MATCHING,
NOT CYCLIC, RAW INCIDENCE / A BOUNDED-TEMPORAL-REUSE AXIOM IS THE MISSING
INPUT / NO `G_2` OR TRIPLE-MIXING THEOREM PROVED.**

This report is an adversarial complement to R-904 and R-905, restricted to
the strict `s=2` branch.  R-904 has fixed finite-valued centered readers
`phi,psi` and, for every late below-gap triple `i<j<k`,

```text
X_i=xi_i,
Y_(j,k)=xi_k-theta xi_j,
I(X_i;Y_(j,k))>=gamma>0,                                (0.1)
H((X_i,Y_(j,k))_[0,N))<=6H(P_[0,N))=o(N).              (0.2)
```

The proposed release was a chronology-specific lower bound linear in `N`.
There is no general information-theoretic release of this kind.  On any
atomless mixing zero-entropy scalar system there are two fixed finite-valued
readers `f,g` for which

```text
I(f;g)>0,
I(f_[0,N);g_[0,N))=o(N),                               (0.3)
```

while all ordinary nonzero-lag correlations tend to zero.  Thus neither
mixing, zero entropy, a common scalar `T`, fixed readers, fixed palettes nor
continuous spectral behavior prevents complete temporal screening.

There is also a sharper near-literal model.  Let `S` be a centered fair
sign, let `B` be a biased sign with `E B=rho in (0,1)`, and choose escaping
integers `c_j` with all pairwise differences escaping.  Put

```text
xi_j=S U^(c_j)B.                                        (0.4)
```

On every mixing zero-entropy `T`, these are products of the same two fixed
finite readers and satisfy

```text
xi_j ->rho S weakly,
||xi_j||_2=1,
<xi_i,xi_j> ->rho^2=theta in (0,1),                    (0.5)
Cov(xi_i,xi_k-theta xi_j) ->theta(1-theta),             (0.6)
H((xi_i,xi_k-theta xi_j)_[0,N))<=4H(P_[0,N))=o(N)      (0.7)
```

uniformly for moving triples.  Every rectangle/cycle identity of the
literal product syntax holds exactly.  The construction is not an active
packet tail: the second reader `B` is not centered and the first physical
endpoint is the same in every row.  Centering `B` kills the common weak
limit exactly, and full endpoint separation forbids the repeated source.
So (0.4) is not a graph counterexample.  It proves that any successful
cycle proof must quantitatively use both centeredness and full physical
separation, not merely cite the formal identities.

Finally, inside an active below-gap length-`N` block, the six raw endpoint
intervals are disjoint and every raw site is used once.  Their incidence
graph is a disjoint matching.  Endpoint alignments and rectangles occur
only after translating by more than `3N`; hence they leave the block whose
entropy is being estimated.  A proof must bring information back from
those moving remote cycles by a new uniform scalar-dynamical statement.
Ordinary mixing supplies no such block-uniform transport.

The weakest useful new input for this entropy route is a bounded temporal
reuse (anti-screening) estimate.  For the moving Schur pairs it would
suffice to prove, with one `kappa>0`,

```text
H(W_[0,N))
 >=kappa sum_(t<N) I(X_t;Y_t)-o(N),
W_t=(X_t,Y_t).                                          (0.8)
```

The right side is at least `kappa gamma N-o(N)`, contradicting (0.2).
A local sufficient version is positive-density conditional innovation

```text
liminf N^(-1) sum_(t<N)
 I(X_t;Y_t | W_[0,t))>0.                                (0.9)
```

Neither (0.8) nor (0.9) is proved.  The models below violate them exactly.
Thus R-908 narrows the remaining issue but proves neither the R-904 block-
MI gate, `G_2`, triple mixing, nor the universal multiple-mixing theorem.

---

## 1. The exact screening ledger

Let `(X_t,Y_t)_(t in Z)` be any stationary finite-alphabet pair process and
write `W_t=(X_t,Y_t)`.  If it is a factor of a zero-entropy transformation,
then

```text
H(W_[0,N))=o(N).                                        (1.1)
```

Two consequences require no independence assumption:

```text
I(X_[0,N);Y_[0,N))<=H(W_[0,N))=o(N),                   (1.2)

sum_(t=0)^(N-1) I(X_t;Y_t | W_[0,t))
 <=sum_(t=0)^(N-1) H(W_t | W_[0,t))
 =H(W_[0,N))=o(N).                                      (1.3)
```

By contrast, stationarity permits

```text
I(X_t;Y_t)=I(X_0;Y_0)>=gamma                            (1.4)
```

at every `t`.  Equations (1.3) and (1.4) say exactly where the information
goes: after conditioning on the common output past, almost every repeated
copy of the unconditional dependence is redundant.

The deterministic case already makes the distinction sharp.  If `X=Y`,
then

```text
I(X_0;Y_0)=H(X_0),
I(X_[0,N);Y_[0,N))=H(X_[0,N)),                          (1.5)

I(X_t;Y_t | W_[0,t))=H(X_t | X_[0,t)).                 (1.6)
```

For a nontrivial zero-entropy process the first quantity in (1.5) is
positive, while the normalized quantities in the second lines of (1.5)
and (1.6) tend to zero.  No Shannon inequality reverses this screening.

R-904 is stronger than this abstract observation in one important way:
its upper bound is uniform over the moving triple because all outputs use
six translates of one fixed partition.  The firewalls in Sections 2.3,
3.2 and 3.3 retain this same scalar/fixed-partition feature, while clearly
recording which packet hypotheses they omit.

---

## 2. Three exact zero-rate latent-process firewalls

### 2.1 Odometer: bounded block information

Let `T:x ->x+1` be the dyadic adding machine on the `2`-adic integers with
Haar measure.  Let `C(x)` be the least significant bit and set

```text
X_t=Y_t=C(T^t x).                                       (2.1)
```

The bit alternates, so there are only two possible blocks of every length.
Consequently

```text
I(X_0;Y_0)=log 2,
I(X_[0,N);Y_[0,N))=log 2.                              (2.2)
```

This is the pure-point, periodic-factor extreme.  It is ergodic and zero
entropy but not mixing.  It is included only to expose the elementary
common-latent mechanism, not as a stress of scalar mixing.

### 2.2 Sturmian rotation: aperiodic and only logarithmic

Let `R_alpha` be irrational circle rotation and code it by its standard
binary Sturmian partition.  The number of length-`N` words is `N+1`.
For `X=Y` equal to this coding,

```text
I(X_0;Y_0)=H(X_0)>0,
I(X_[0,N);Y_[0,N))=H(X_[0,N))<=log(N+1).                (2.3)
```

The process is ergodic, aperiodic, zero entropy, and has no nontrivial
periodic factor, but it is not mixing.  Thus removing periodicity does not
repair one-site tensorization.  This is compatible with the more elaborate
pairwise-independent rotation joining in R-905.

### 2.3 Mixing zero entropy: a full-support BSC at time zero

Now let `(Omega,mu,T)` be any nontrivial atomless mixing zero-entropy
standard system.  Nonatomicity lets us choose at time zero an independent
fair sign `S` and a sign `B` with

```text
E B=rho,                    0<rho<1.                    (2.4)
```

Set

```text
X=S,                         Y=SB,
X_t=U^t X,                   Y_t=U^t Y.                 (2.5)
```

Their one-site table is the full-support binary symmetric channel

```text
P(X=x,Y=y)=1/4(1+rho xy),              x,y in {+-1}.    (2.6)
```

Both marginals are fair, `E[XY]=rho`, and in nats

```text
I(X;Y)
 =(1+rho)/2 log(1+rho)+(1-rho)/2 log(1-rho)
 =log 2-h_2((1-rho)/2)>0.                              (2.7)
```

The vector process `(X_t,Y_t)` is a factor of `T`, hence is itself mixing
and has entropy rate zero.  With `Q=sigma(S,B)`,

```text
I(X_[0,N);Y_[0,N))
 <=H(Q_[0,N))=o(N).                                    (2.8)
```

This firewall has one scalar `T`, two fixed finite readers, a fixed
alphabet, uniform positive one-site information, full one-site support,
mixing, and zero entropy.  It is stronger than the odometer and Sturmian
examples for the proposed temporal tensorization.  It is not organized as
three fully separated multiplicative packet rows.

Mixing also gives

```text
<X,U^n Y> ->E X E Y=0.                                 (2.9)
```

Thus the cross-spectral Fourier coefficients vanish at infinity; there is
no eigenvalue or persistent ordinary-lag covariance responsible for (2.7).
Positive same-time information and continuous/Rajchman spectral behavior
can coexist with zero information rate.  A spectral-coherence argument
would need a quantitative density or innovation statement not contained
in the strict row Gram.

---

## 3. Strict row geometry can itself be a zero-rate common latent

### 3.1 Exact static equicorrelation

On an atomless probability space choose independent fair signs
`S,R_1,R_2,...` and fix `0<theta<1`.  Define

```text
zeta_j=sqrt(theta)S+sqrt(1-theta)R_j.                  (3.1)
```

Then

```text
E zeta_j=0,                  ||zeta_j||_2=1,
<zeta_i,zeta_j>=theta        (i!=j),
zeta_j ->eta=sqrt(theta)S weakly,
||eta||_2^2=theta.                                      (3.2)
```

For distinct `i,j,k`,

```text
Cov(zeta_i,zeta_k-theta zeta_j)=theta(1-theta)>0.       (3.3)
```

If these static readers are translated by a mixing zero-entropy `T`, each
fixed finite vector process is mixing and zero entropy.  The row-index
latent `S_t` carries all of the persistent Schur signal, and its length-`N`
name has only `o(N)` information.  This is exactly the row-versus-time
distinction: conditional iid structure in the replica index does not make
the common latent process innovative in ordinary `T`-time.

The readers `R_j` vary with `j`, so this model does not have R-904's fixed
packet syntax or its uniform moving-partition bound.  The next two models
remove those defects one at a time.

### 3.2 Fixed readers and a uniform moving bound, but additive reuse

Let `S,R` be fixed centered fair signs on a mixing zero-entropy system and
choose integers `c_j` such that

```text
|c_j| ->infinity,
min_(i!=j, i,j>=J)|c_i-c_j| ->infinity as J->infinity. (3.4)
```

Put

```text
zeta_j=sqrt(theta)S+sqrt(1-theta)U^(c_j)R.             (3.5)
```

Mixing gives

```text
zeta_j ->sqrt(theta)S weakly,
||zeta_j||_2^2 ->1,
<zeta_i,zeta_j> ->theta                                 (3.6)
```

on the two-index tail.  Hence the same Schur covariance (3.3) holds
asymptotically.  All rows use only the two fixed readers `S,R` and one
fixed finite palette.

For a moving triple and `P=sigma(S,R)`, the length-`N` Schur pair reads one
`S` interval and three translated `R` intervals.  Therefore, independently
of the positions,

```text
H((zeta_i,zeta_k-theta zeta_j)_[0,N))
 <=4H(P_[0,N))=o(N).                                   (3.7)
```

Thus even strict weak Gram geometry, a scalar mixing zero-entropy source,
fixed readers, a fixed palette, and the uniform moving `o(N)` estimate do
not force temporal innovation.  Formula (3.5) is additive and reuses the
same physical `S` endpoint in every row; it is not the centered pure packet
syntax of R-904.

### 3.3 A literal fixed-reader product with every cycle, but a biased arm

The closest firewall to the active packet formula is (0.4).  Take fixed
signs `S,B` with

```text
E S=0,                   E B=rho in (0,1),              (3.8)
```

and let `c_j` obey (3.4).  Define

```text
zeta_j=(U^0 S)(U^(c_j)B).                              (3.9)
```

For every `h in L2`, mixing yields

```text
<h,zeta_j>=<conjugate(S)h,U^(c_j)B>
 ->rho<h,S>.                                            (3.10)
```

Since the readers are signs,

```text
||zeta_j||_2=1,
<zeta_i,zeta_j>=<B,U^(c_j-c_i)B> ->rho^2.              (3.11)
```

Consequently (0.5)--(0.7) follow with `theta=rho^2` and
`P=sigma(S,B)`.  For distinct late `i,j,k`, twofold mixing gives only the
pair-moment limits

```text
E(zeta_i zeta_k) ->rho^2=theta,
E(zeta_i zeta_j) ->rho^2=theta.                         (3.11a)
```

It follows, without any joint-independence assertion, that

```text
Cov(zeta_i,zeta_k-theta zeta_j)
 ->theta-theta^2=theta(1-theta)>0.                     (3.11b)
```

The two variables have fixed finite bounded alphabets, so this covariance
lower bound gives a tail-uniform positive total-variation distance from
the product law and hence strictly positive mutual information by Pinsker.
No joint iid limit of the three remote `B` coordinates is asserted or
needed; twofold mixing would not license one.

Every scalar product identity is present.  If

```text
P_p(t)=S(T^t x) B(T^(t+p)x),                            (3.12)
```

then, for signs,

```text
P_p(t)P_p(t+q)P_q(t)P_q(t+p)
 =[SB](T^(t+p)x)[SB](T^(t+q)x).                        (3.13)
```

This is R-904's four-edge identity specialized to (3.9).  Longer endpoint
cycles also hold because they are algebraic identities, yet (3.7) rules
out positive-density innovation.  Formal cycle consistency alone therefore
cannot prove the gate.

There are exactly two visible violations of the active normal form.

1. `B` is not centered.  Its constant spectral component `rho` is what
   leaves the common source `rho S` in (3.10).  If

   ```text
   B_0=B-E B,
   ```

   then for every `h`

   ```text
   <h,S U^(c_j)B_0> ->0,
   <S U^(c_i)B_0,S U^(c_j)B_0> ->0.                    (3.14)
   ```

2. Every first endpoint equals zero.  The six physical centers of three
   rows are not pairwise separated.  The common `S_t` is literally reused
   at every anchor.

In particular, (3.9) satisfies **neither** centeredness of both packet
readers **nor** full endpoint separation; it does not satisfy those two
licenses simultaneously.  Repairing the first defect gives (3.14), while
repairing the second removes the fixed common root.  No claim is made that
one may keep the strict tail while repairing both.

This model is not a counterexample to triple mixing.  It is a sharp test:
any proof based on cycle algebra must explain quantitatively why centering
plus full endpoint separation destroys the zero-rate common source.

---

## 4. Why the easy common source cannot be embedded in an active packet

Let `phi,psi` be centered bounded readers of a mixing `T`.  If one endpoint
is fixed while the other escapes, then

```text
xi_j=(U^a phi)(U^(b_j)psi),           |b_j|->infinity.  (4.1)
```

For every `h in L2`,

```text
<h,xi_j>
 =<conjugate(U^a phi)h,U^(b_j)psi> ->0                 (4.2)
```

by mixing and `E psi=0`.  Thus a centered separated arm cannot retain a
common endpoint latent.  The same argument applies with the roles reversed.

If both endpoints move together with one fixed gap `d`, then

```text
xi_j=U^(a_j)(phi U^d psi).                              (4.3)
```

After subtracting its mean, mixing again sends it weakly to zero as
`|a_j|->infinity`.  In the active packet tail the within-row gaps also
escape, so (4.3) is unavailable in any event.

These observations rigorously exclude the elementary common-source
mechanisms of Section 3 from the active centered fully separated packet
syntax.  They do not imply temporal innovation.  A nonzero active weak
limit, if it exists, is precisely a higher-order off-diagonal phenomenon;
showing that it cannot exist is the triple-mixing problem rather than a
consequence of (4.2).

The process-level product-face ledger is another absent input in the easy
models.  The BSC construction in Section 2.3 gives a dependent pair of
fixed factors.  The static equicorrelation construction has the desired
one-site conditional-replica law but does not make the role processes
independent.  R-905's Sturmian circle joining supplies exact pairwise-
independent process faces and no periodic factor, but its marginal is not
mixing and its joining is not an off-diagonal graph limit.  None of these
models meets all active hypotheses at once.

---

## 5. Fully separated below-gap blocks contain no raw scalar cycle

Fix a moving R-904 triple `i<j<k`, an anchor length `N`, and let

```text
C={a_i,b_i,a_j,b_j,a_k,b_k},
min_(c!=c' in C)|c-c'|>3N.                              (5.1)
```

The raw role sites used by the output block are

```text
V={(c,t): c in C, 0<=t<N},
(c,t) represents the physical site c+t.                (5.2)
```

The representation is injective.  Indeed, if `c+t=c'+t'`, then

```text
|c-c'|=|t'-t|<N,                                       (5.3)
```

contradicting (5.1) unless `(c,t)=(c',t')`.

At each anchor `t`, the three packet occurrences are the edges

```text
(a_i+t,b_i+t), (a_j+t,b_j+t), (a_k+t,b_k+t).            (5.4)
```

Across all `0<=t<N`, every vertex in (5.2) has degree one.  The raw
incidence graph is therefore a disjoint union of `3N` edges: a matching,
not a graph with rectangles or longer cycles.

To align two `phi` endpoints one must translate by `a_r-a_s`; to align two
`psi` endpoints one must translate by `b_r-b_s`; and an internal edge
alignment uses `b_r-a_r`.  Every such nonzero shift has magnitude greater
than `3N` by (5.1).  Hence an aligned copy of the anchor interval is
disjoint from `[0,N)`.  In particular, the four occurrences in (3.13) or
R-904 (5.3) cannot all belong to the observed below-gap block.

This does not make the global identities false.  It locates them outside
the local entropy ledger.  Using them to prove (0.8) requires a uniform
transport statement from moving remote blocks back into the anchor block.
Ordinary twofold mixing controls fixed events after a gap tends to infinity;
it gives no uniform estimate for the growing block partitions in (5.2).
Invoking the cycle without such a transport exchanges the forbidden
`N`/gap limits.

---

## 6. Spectral coherence does not supply innovation

The strict Gram concerns the row index:

```text
<xi_i,xi_j> ->theta.                                    (6.1)
```

It is not an ordinary-time statement such as a lower bound for
`<xi_i,U^n xi_i>` on a positive density of `n`.  In every common-latent
model of Section 3, translating the anchor simply changes `S` to `U^t S`.
The common row component can have a continuous mixing spectrum while its
finite symbolic process has entropy rate zero.

For the BSC firewall, all centered ordinary-lag covariances vanish by
mixing, including the cross covariance (2.9).  Nevertheless the zero-lag
one-site information is fixed and positive.  Therefore none of the
following implications is valid without a new quantitative hypothesis:

```text
positive zero-lag covariance
 ->an atom/eigenfunction;                               FALSE

continuous or Rajchman spectrum
 ->positive entropy or information rate;                FALSE

uniform row Gram defect
 ->positive-density ordinary-time covariance;           NO ARROW

positive-density ordinary-time covariance
 ->positive Shannon innovation;                         NO GENERAL ARROW. (6.2)
```

The last warning distinguishes second-order coherence from nonlinear
finite-alphabet information.  Even a spectral improvement would still
need an entropy/innovation conversion.

---

## 7. The exact remaining anti-screening input

For a moving late triple `r`, write

```text
W_(r,t)=(X_(i_r)(t),Y_(j_r,k_r)(t)),
D_(r,N)=sum_(t=0)^(N-1) I(X_(i_r)(t);Y_(j_r,k_r)(t)).   (7.1)
```

Stationarity and R-904 give

```text
D_(r,N)>=gamma N.                                      (7.2)
```

The block-MI statement proposed in R-904 is sufficient but stronger than
what the entropy contradiction itself needs.  A direct bounded-reuse
release would be

### `G_R908-centered-separated-packet-bounded-reuse(2)`

> Under the strict centered finite-reader fully separated packet hypotheses,
> there are `kappa>0`, lengths `N_r->infinity`, and late below-gap triples
> such that
>
> ```text
> H(W_(r,[0,N_r)))>=kappa D_(r,N_r)-o(N_r).             (7.3)
> ```

Together with (7.2), this contradicts the already proved R-904 upper bound
`6H(P_[0,N_r))=o(N_r)`.

One natural local sufficient condition is

```text
liminf_r N_r^(-1) sum_(t<N_r)
 I(X_(i_r)(t);Y_(j_r,k_r)(t) | W_(r,[0,t)))>0.          (7.4)
```

because every summand is bounded by
`H(W_(r,t)|W_(r,[0,t)))` and these entropies sum to the left side of
(7.3).  Another sufficient condition is R-904's linear block mutual
information.  These two sufficient formulations need not be identified
with each other; both dominate the one fact needed for contradiction,
namely a linear lower bound on joint block entropy.

All firewalls fail (7.3) by construction.  The active syntax rules out
their elementary shared-source implementations, but Sections 4 and 5 do
not prove (7.3).  The remaining theorem must show that a higher-order weak
limit generated by centered, completely disjoint scalar endpoints cannot
be temporally recycled at zero rate.  That is the precise new chronology
statement, not an information inequality.

---

## 8. Compatibility and status ledger

The audited implications after R-908 are

```text
stationary finite pair + zero entropy
 +positive one-site MI
 ->linear block MI;                                      FALSE
                                      Sections 1 and 2

mixing zero entropy + one scalar T
 +two fixed finite readers + full one-site support
 +vanishing ordinary-lag correlations
 ->linear block MI;                                      FALSE
                                      BSC model (2.5)

strict equicorrelated row Gram + scalar mixing zero entropy
 +fixed readers/palette + uniform moving o(N) complexity
 ->temporal innovation;                                 FALSE
                                      additive reused root (3.5)

literal two-fixed-reader product + strict Gram
 +uniform moving o(N) + exact scalar cycles
 ->temporal innovation;                                 FALSE WITHOUT
                                      CENTERING/FULL SEPARATION (3.9)

centered reader + one fixed endpoint + escaping other endpoint
 ->nonzero weak packet limit;                            FALSE BY MIXING

fully separated below-gap packet block
 ->contains a raw endpoint cycle;                        FALSE, IT IS A MATCHING

centered fully separated fixed-reader packet strict tail
 ->bounded temporal reuse (7.3);                         OPEN

R-904 linear block MI / conditional innovation;         OPEN
strict gate G_2 and triple mixing;                       OPEN
universal finite-order mixing;                          OPEN
same-one-T graph counterexample;                         NONE.             (8.1)
```

R-908 agrees with R-904 that its fixed-palette moving complexity estimate
is valid and that positive one-site Schur information is compatible with
zero rate.  It strengthens the negative audit by retaining mixing, a scalar
`T`, fixed readers, spectral decorrelation, and—up to the two explicitly
failed packet clauses—even literal product/cycle syntax.

R-908 also agrees with R-905.  The mixing BSC and reused-root models are not
pairwise-independent self-joinings of three copies of one process, whereas
R-905's projectively consistent pairwise-independent Sturmian joining is
not mixing and is not off-diagonal graph-origin.  No model here combines
all of mixing, process-level product faces, centered fully separated packet
origin, and a strict response.  Such a model would be a counterexample to
the open triple-mixing implication, and none is claimed.

The original frozen R-908 version contained one unnecessary conditional-iid
sentence in Section 3.3.  R-911 correctly rejected that sentence: twofold
mixing supplies the pair moments (3.11a), not a joint three-row product
limit.  The repaired proof above uses only (3.11a)--(3.11b); no substantive
firewall claim or open-status boundary is enlarged.
