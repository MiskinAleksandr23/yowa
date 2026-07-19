# R-573: independent quantifier audit of complement-cellular coassociativity

## 0. Audit verdict

R-569's main ordered-limit theorem is correct, with one important
quantifier ledger:

* the complement marginals `Phi_(Q_m)_*nu -> nu^(*s)` converge ordinarily
  along the whole separated-row sequence;
* the graph laws `gamma_m=(Id,Phi_(Q_m))_*nu` need a subsequence;
* after fixing one `m`, the `n`-limit is ordinary and equals
  `gamma_m^(*s)`;
* only after that fixed-`m` limit may one use continuity of convolution to
  send `m->infinity` and obtain `gamma^(*s)`;
* in the reverse order, weak convergence of `gamma_m` licenses the
  `m`-limit for each fixed `n`, but there is no continuity theorem for the
  subsequently moving maps `Phi_(Q_n)`.

For fixed Laurent tests `P,R`, the exact missing assertion is

```text
lim_n gamma_hat(PQ_n,RQ_n)=gamma_hat(P,R)^s.                  (0.1)
```

The left side is not known even to exist.  Finite-stage commutativity only
identifies the second coordinate `Phi_(Q_mQ_n)X`; it changes the first
coordinate from `Phi_(Q_n)X` to `Phi_(Q_m)X` and supplies no symmetry of the
two couplings.  A two-periodic stationary ledger below gives commuting
cellular maps for which those couplings are different.

The two R-569 stresses also pass, with their scopes made explicit.

1. The periodic-Haar plus biased-iid process is stationary, has fair
   one-site signs, is a literal same-source graph limit, has the claimed
   convolution marginal, nonnegative Fourier transform, nonzero root, and
   satisfies (0.1) for every character.  It is not in the least-failed-
   order hypothesis: it is nonergodic and fails twofold mixing explicitly.
   Except for the special even case `s=2` along the displayed three-site
   row, it does not have proper-product selected-row marginals either.
2. The Bernoulli/BSC coupling is stationary, has all-order-mixing fair
   Bernoulli marginals, nonnegative Fourier transform, zero nonzero-lag
   pair coefficients, and an exact convolution-power hierarchy.  It is
   not a deterministic same-source cellular graph, and for fair Bernoulli
   input every prescribed escaping-support graph sequence converges to the
   product joining rather than to an interior BSC.

Thus R-569 neither overlooks a commutativity symmetry nor obtains an order
descent.  Its periodic stress tests graph origin after dropping mixing; its
BSC stress tests mixing marginals after dropping graph origin.  Neither is
a counterexample to the original one-`T` statement.  The first unproved
step remains the moving-map interchange (0.1), and even (0.1) would leave
the separate high-weight-to-binomial certificate problem.

---

## 1. Quantifier table for the complement process

Let `r=s+1`, let

```text
Q_m=sum_(i=1)^s u^(d_i(m)),                                  (1.1)
```

and assume

```text
min_i |d_i(m)| -> infinity,
min_(i!=j)|d_i(m)-d_j(m)| -> infinity.                        (1.2)
```

Let `X` have stationary process law `nu` and suppose its transformation is
mixing of order `s`.  Write `S` for the process shift.

### 1.1 Ordinary convergence needs no graph subsequence

For every fixed finite window and fixed cylinder functions
`f_1,...,f_s`, order-`s` mixing gives

```text
E product_i f_i(S^(d_i(m))X) -> product_i E f_i(X).            (1.3)
```

The block radii are fixed while the translations in (1.2) separate.
Cylinder functions are convergence determining on the compact process
space, so the entire sequence obeys

```text
Law(S^(d_1(m))X,...,S^(d_s(m))X) -> nu^(tensor s).             (1.4)
```

Coordinatewise multiplication is continuous.  Therefore

```text
(Phi_(Q_m))_*nu -> nu^(*s)                                   (1.5)
```

ordinarily, not just along a subsequence.  Negative `d_i(m)` cause no
change: after a common translation only their pairwise differences enter
(1.3).

By contrast, (1.5) fixes only the second marginal of

```text
gamma_m=(Id,Phi_(Q_m))_*nu.                                  (1.6)
```

Compactness gives a subsequence `gamma_m -> gamma`; it does not give a
unique graph limit.  After renaming that subsequence,

```text
(pi_1)_*gamma=nu,       (pi_2)_*gamma=nu^(*s),
gamma_hat(1,1)=rho                                      (1.7)
```

when the selected top coefficients tend to `rho`.  Each `gamma_m` is
stationary because every Laurent cellular map commutes with `S`, and so is
`gamma`.

### 1.2 The licensed fixed-first rectangle

For fixed `m`, let

```text
Z^(m)=(X,Phi_(Q_m)X),           Law(Z^(m))=gamma_m.            (1.8)
```

This is one fixed factor process.  A factor of an order-`s` mixing system
is order-`s` mixing.  Hence, as `n->infinity`, the `s` processes

```text
S^(d_1(n))Z^(m),...,S^(d_s(n))Z^(m)                           (1.9)
```

converge jointly to independent copies of `gamma_m`.  Their coordinatewise
product is exactly

```text
(Phi_(Q_n)X, Phi_(Q_nQ_m)X).                                  (1.10)
```

Thus, for every fixed `m`, along the full renamed `n`-sequence,

```text
Gamma_(m,n):=(Phi_(Q_n) x Phi_(Q_n))_*gamma_m
       -> gamma_m^(*s).                                      (1.11)
```

The phrase "fixed `m`" is essential.  The cylinder pullbacks through
`Phi_(Q_m)` have a finite radius depending on `m`; order-`s` mixing gives a
threshold depending on that radius.  Nothing here is uniform in `m`.

On a compact group, fixed convolution powers are weakly continuous: take
product measures and push them through continuous multiplication.  Hence

```text
gamma_m^(*s) -> gamma^(*s),
lim_m lim_n Gamma_(m,n)=gamma^(*s).                            (1.12)
```

This is the complete legitimate continuity step.

### 1.3 Exact form of the reverse order

For fixed `n`, the map `Phi_(Q_n) x Phi_(Q_n)` is continuous.  Therefore

```text
lim_m Gamma_(m,n)
  =(Phi_(Q_n) x Phi_(Q_n))_*gamma.                            (1.13)
```

The map changes with `n`, so (1.13) supplies no next limit.  On characters,

```text
widehat(Gamma_(m,n))(P,R)
 =nu_hat(PQ_n+RQ_mQ_n),                                      (1.14)
```

and (1.13) becomes

```text
lim_m widehat(Gamma_(m,n))(P,R)
 =gamma_hat(PQ_n,RQ_n).                                      (1.15)
```

For fixed `m`, (1.11) instead gives

```text
lim_n nu_hat(Q_n(P+RQ_m))
 =nu_hat(P+RQ_m)^s.                                          (1.16)
```

Sending `m` through the chosen graph subsequence gives
`gamma_hat(P,R)^s`.  Thus equality of the two iterated limits is precisely
(0.1), provided the reverse limit exists.  Conversely, if (0.1) holds for
every Laurent character, compactness and Fourier uniqueness imply weak
convergence of (1.13) to `gamma^(*s)`.

There is no hidden diagonal consequence here.  Taking `m=n` would require
a new diagonal rate comparing the growing radius of the fixed factor with
the separation threshold.  Neither (1.11) nor ordinary mixing supplies
that rate.

## 2. Why commutativity is not an exchange symmetry

Put

```text
A_j=Phi_(Q_j)X,          B_(m,n)=Phi_(Q_mQ_n)X.                (2.1)
```

Cellular commutativity gives

```text
B_(m,n)=B_(n,m).                                               (2.2)
```

But the two graph rectangles are

```text
Gamma_(m,n)=Law(A_n,B_(m,n)),
Gamma_(n,m)=Law(A_m,B_(m,n)).                                 (2.3)
```

Their Fourier coefficients are respectively

```text
nu_hat(PQ_n+RQ_mQ_n),       nu_hat(PQ_m+RQ_mQ_n).              (2.4)
```

Only the `R` term is identified.  Stationarity identifies translates of a
fixed polynomial, not two unrelated polynomials `Q_m,Q_n`, and no
exchangeability of `(A_m,A_n)` has been proved.

An exact finite stationary witness makes the type error visible.  Let `X`
be Haar on the two alternating sequences and use

```text
P=1+u,             R=1+u^2.                                  (2.5)
```

Then `Phi_P X` is the constant `-1` process, `Phi_R X` is the constant
`+1` process, and

```text
Phi_PPhi_R X=Phi_RPhi_P X=+1.                                 (2.6)
```

Nevertheless

```text
Law(Phi_R X,Phi_PPhi_R X)=delta_((+1,+1)),
Law(Phi_P X,Phi_RPhi_P X)=delta_((-1,+1)).                    (2.7)
```

Thus even stationarity plus exact cellular commutativity does not identify
the two couplings.  It is the first-coordinate selector, not multiplication
order, that distinguishes the iterated rectangles.

## 3. Independent audit of the periodic-Haar graph stress

### 3.1 Phase group and stationary process

For `s>=2`, put

```text
L_s=1+u             (s odd),
L_s=1+u+u^2         (s even),                                (3.1)
H_s=ker Phi_(L_s).
```

In the odd case `H_s` consists of the two constant sign sequences.  In the
even case the recurrence `a_ta_(t+1)a_(t+2)=1` gives four period-three
sequences.  In both cases `H_s` is finite and shift invariant, so its Haar
law `h_s` is stationary.  Every coordinate of Haar `A` is fair.

Let `B` be independent iid with `E B_t=beta`, `0<beta<1`, and set `X=AB`.
Then `nu=Law(X)=h_s*Law(B)` is stationary and has fair one-site marginal.
For a finite Laurent support `P`, Pontryagin duality (or direct enumeration
of the two/four phases) gives

```text
nu_hat(P)=1_(P in (L_s)) beta^wt(P).                          (3.2)
```

The two `L_s` are reciprocal up to a Laurent unit, so there is no adjoint-
polynomial ambiguity in (3.2).  In particular every Fourier coefficient is
nonnegative.

### 3.2 The separated rows and literal graph origin

For odd `s`, take

```text
D_m={M_m,2M_m,...,sM_m}.                                     (3.3)
```

For even `s`, take the two exceptional residues and `s-2` residue-zero
terms

```text
D_m={3M_m+1,6M_m+2,9M_m,12M_m,...,3sM_m}.                    (3.4)
```

As `M_m->infinity`, all sites and pairwise gaps escape.  Evaluation at
`u=1` in the odd case, and reduction modulo `u^2+u+1` in the even case,
gives

```text
Q_m=1 mod L_s.                                                 (3.5)
```

Therefore `Phi_(Q_m)A=A` exactly.  For each fixed window, the `s` shifted
`B` blocks become disjoint, and iid independence gives the ordinary graph
limit

```text
(X,Phi_(Q_m)X)
 -> (A B_0, A product_(i=1)^s B_i),                           (3.6)
```

where all `B_i` are independent iid copies.  This proves literal
same-source deterministic graph origin; it is stronger than merely writing
down a coupling with the right marginals.

Since Haar convolution is idempotent,

```text
(pi_2)_*gamma=h_s*Law(B)^(*s)=nu^(*s).                        (3.7)
```

The root is

```text
E[(A_0B_(0,0))(A_0 product_(i=1)^sB_(i,0))]
 =beta^(s+1).                                                  (3.8)
```

For arbitrary fixed `P,R`, independence gives the exact formula

```text
gamma_hat(P,R)
 =1_(P+R in (L_s)) beta^(wt(P)+s wt(R)).                      (3.9)
```

This verifies both marginals, graph root, and Fourier nonnegativity.

### 3.3 Reverse interchange is genuinely satisfied

For fixed `P,R`, separation eventually makes the `s` translates in
`P Q_n` disjoint and likewise for `R Q_n`, so

```text
wt(PQ_n)=s wt(P),       wt(RQ_n)=s wt(R).                     (3.10)
```

Moreover `Q_n=1 mod L_s`, hence

```text
(P+R)Q_n in (L_s) iff P+R in (L_s).                           (3.11)
```

Substitution in (3.9) proves, character by character,

```text
gamma_hat(PQ_n,RQ_n)=gamma_hat(P,R)^s                         (3.12)
```

for all sufficiently large `n` depending on `P,R`.  Fourier uniqueness
then gives the whole reverse weak limit.  Thus this stress does not exploit
a defect in R-569's formulation of (0.1): it grants (0.1) exactly.

### 3.4 Exact failure of the original hypotheses

The first marginal is not twofold mixing.  From (3.2),

```text
E[X_0X_k]
 =beta^2                         (s odd, every k!=0),
 =beta^2 1_(3 divides k)         (s even).                    (3.13)
```

This also makes the compact phase measurable from long samples.  For odd
`s`, the empirical mean converges to `beta A_0`, revealing the random
constant phase.  For even `s`, the three residue-class empirical means
converge to `beta(A_0,A_1,A_2)`; the shift-invariant event that all three
are positive has probability `1/4`.  Hence `nu` is nonergodic as well as
nonmixing.

No blanket proper-product claim is available.  For odd `s`, every selected
pair already has correlation `beta^2`.  For even `s>=4`, (3.4) contains
lags divisible by three, again giving correlated proper pairs.  When
`s=2`, the three residues `0,1,2` are distinct, so the displayed top triple
does have product pair marginals; nevertheless the same process fails
twofold mixing along the unselected lags `3k`.  Thus in no case is this a
least-failed-order or mixing stress.

Its valid logical role is narrower: graph origin, positivity,
coassociativity, and even the full moving-map interchange do not contradict
one another before mixing is used to exclude a compact phase.

## 4. Independent audit of the Bernoulli/BSC stress

Let `X` be fair iid, let `epsilon` be independent iid with
`E epsilon_t=theta in (0,1)`, and set `Y=X epsilon`.  The joint process is
stationary, and both marginals are fair iid and hence mixing of every
order.  For finite supports `P,R`,

```text
E chi_P(X)chi_R(Y)
 =E chi_(P+R)(X) E chi_R(epsilon)
 =1_(P=R) theta^wt(P).                                       (4.1)
```

All coefficients are nonnegative, the root is `theta`, and

```text
E[X_0X_k]=0                 for k!=0.                          (4.2)
```

Convolution of independent copies raises (4.1) to powers, so every
regrouping is strictly coassociative and the root after `q` copies is
`theta^q`.

For `0<theta<1`, however, the conditional law of `Y` given `X` has genuine
iid noise and is not supported on the graph of a deterministic cellular
map.  More specifically, for fair Bernoulli input and any separated
escaping `Q_m` from (1.1),

```text
(Id,Phi_(Q_m))_*nu -> nu tensor nu.                            (4.3)
```

Indeed its fixed-character coefficient is

```text
nu_hat(P+RQ_m).                                                (4.4)
```

For large `m` this is zero unless `P=R=0`: if `R!=0`, the separated remote
copies in `RQ_m` cannot cancel the fixed `P`.  Thus an interior BSC
coefficient `theta` cannot have this prescribed graph origin.

The BSC therefore verifies the complementary half only: mixing marginals,
proper product laws, positivity, and coassociative convolution do not
manufacture graph provenance or a fixed pair coefficient from the moving
cellular rows.

## 5. Final boundary

R-569's strongest theorem is exactly the fixed-first rectangle (1.11).
Neither of the following follows from it:

```text
moving-map interchange (0.1),
uniform descent from PQ_n,RQ_n to a fixed binomial character. (5.1)
```

The periodic stress satisfies the first statement but violates mixing; the
BSC satisfies mixing but violates graph origin.  Finite commutativity does
not bridge them because it only fixes the common composed coordinate.
Consequently the report is accepted with the explicit scope corrections
above.  No twofold-mixing contradiction, least-order descent, or
counterexample is obtained.

The independent checker `verify_r573_cellular_coassoc_audit.py` verifies
Laurent residues, phase kernels and stationarity, graph/root/Fourier
formulas, reverse interchange, pair-correlation and proper-row scopes, the
commutativity-without-symmetry witness, and the full finite BSC Fourier
ledger.

