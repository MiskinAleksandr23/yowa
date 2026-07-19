# R-879: entropy hardens the strict packet response but does not enlarge privacy

## 0. Verdict

**R-885 QUANTIFIER REPAIR INCORPORATED / ENTROPY-RELATIVE DECODER HARDENING PROVED /
DECODER-RADIUS PROBLEM BYPASSED / ONLY FIXED-ORDER
PRIVACY AVAILABLE / FIXED AND MOVING ANCHOR GATES SEPARATED / GRAPH SCHUR
GATE OPEN.**

Fix `s>=2`.  In the least-failed-order route, `T` is an invertible mixing
zero-entropy transformation which is already mixing through order `s`.
The repaired R-865 case is `s=2`; R-871/R-875 give the same strict input for
every fixed `s`.  Thus there are fixed bounded centered nonzero readers
`phi_1,...,phi_s` and a fully separated packet selector

```text
d=product_(a=1)^s ||phi_a||_2,
xi_j=d^(-1) product_(a=1)^s U^(n_(a,j))phi_a,             (0.1)
```

such that, on one selected tail,

```text
xi_j ->eta weakly,                 ||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta uniformly for late i<j,
theta=||eta||_2^2 in (0,1).                              (0.2)
```

R-879 obtains one genuine strengthening of this normal form.  Choose a
nontrivial binary quantization

```text
C=1_D(eta),                 H_N=H(C_[0,N)).              (0.3)
```

Then `H_N->infinity` and `H_N=o(N)`.  For every large `N` one can choose a
finite number `m_N` of late packet rows, freeze all those rows, and translate
their packet readers over the contiguous anchors `0,...,N-1` so that a
coordinatewise decoder from the resulting `s m_N` finite remote block names
satisfies

```text
H(C_[0,N) | all s m_N remote block names)=o(H_N).        (0.4)
```

At the same time, the rows can be placed so far apart that lower mixing gives
the complete privacy actually licensed by the induction hypothesis:

```text
I(C_[0,N); remote names in A)=o(1)
                 for every |A|<=s-1,                    (0.5)
```

and every collection of at most `s` remote role names is asymptotically
product.  The errors in (0.5) can be prescribed after the finite catalogue is
known.  For `s=2`, every individual share is private from the secret and all
individual shares are pairwise asymptotically independent.

Equations (0.4)--(0.5) are not contradictory.  They are an asymptotically
perfect `(s-1)`-private threshold secret-sharing array whose secret has zero
entropy rate.  A complete packet already uses `s` roles, exactly one beyond
the privacy threshold, and the hard decoder uses a growing coalition of
`s m_N` roles.  Lower mixing says nothing about privacy of that coalition.

The improvement over the R-860 decoder-window ledger is real but terminally
insufficient.  Here the accuracy is improved by adding packet rows, so no
time-localization radius competes with `N`; one can force the Fano loss to be
`o(H_N)`.  What fails is no longer entropy-relative accuracy.  It is the
missing upgrade

### `G_entropy-relative-growing-coalition-release(s)`

```text
I(C_[0,N); all hardening shares)=o(H_N).                 (0.6)
```

Equation (0.6) would contradict (0.4), but fixed-order mixing proves only
(0.5).  Standard Shannon, Shearer, Fano and SDPI inequalities cannot promote
threshold privacy to (0.6); exact finite secret-sharing laws refute such a
promotion.

Strict Gram geometry also does not force every fixed finite decoder to have
positive error.  A soft independent-sign model below has
`eta=(4/5)S`, `xi_j=(4/5)S+(3/5)R_j` and strict
`theta=16/25`, while `sign(xi_j)=sign(eta)` exactly.  Exact decoding still
does not contradict zero entropy because the complete reconstructing
coalition is not protected by (0.5).

There is a second entropy-rate frontier, but R-885 shows that it has two
different quantifier types.  For one **fixed** late Schur triple and fixed
finite quantizers, every output process is a factor of the same zero-entropy
`T`, so its block MI and CMI rates are `o(N)`.  A linear lower bound along an
unbounded sequence would contradict this, but those unbounded windows cannot
all remain shorter than the fixed finite packet gaps.  If instead the triple
and quantizers move with `N` so that every window stays below its packet
gaps, pointwise zero entropy gives no uniform `o(N)` estimate for the moving
partitions.  That diagonal route needs a separate uniform output-complexity
hypothesis; it cannot be charged to `h_mu(T)=0` alone.

Thus R-879 proves neither the Schur release nor any mixing theorem.  It
isolates the exact entropy obstruction: graph chronology would have to turn
fixed-order privacy into growing-coalition privacy, force tensorization for
one fixed output channel, or additionally control the complexity of a moving
below-gap output family.  Every option is still theorem-strength.

---

## 1. Row averaging gives an arbitrarily accurate common-component decoder

Put

```text
w_j=xi_j-eta.                                             (1.1)
```

From (0.2),

```text
w_j ->0 weakly,
||w_j||_2^2 ->1-theta,
<w_i,w_j> ->0 uniformly on a late selected tail.         (1.2)
```

Consequently, for every fixed `m` and every `epsilon>0`, one can choose
`m` sufficiently late rows `j_1<...<j_m` such that

```text
A_m=m^(-1)sum_(l=1)^m xi_(j_l),
||A_m-eta||_2^2
 =m^(-2)sum_(p,q)<w_(j_p),w_(j_q)>
 <=(1-theta)/m+epsilon.                                  (1.3)
```

All off-diagonal complex terms are controlled in modulus before taking the
real part.  The block is finite when it is selected; no uniform mixing rate
and no exchange of two infinite limits is used.

The same proof works for every fixed `s`.  It uses only the scalar Gram law,
not the internal number of roles.  In particular, the three-row residual
`theta(1-theta)` is the finite witness, while (1.3) uses the full weak-limit
tail to harden the noisy response.  An isolated triple without that tail
would not license row averaging.

### 1.1 Finite quantization

The common component is bounded, centered and nonzero, hence nonconstant.
Choose a real linear functional on its complex range and a continuity
threshold `t` for which

```text
C=1_{Re eta>t},                 0<P(C=1)<1.              (1.4)
```

For the plug-in decoder `C_hat=1_{Re A_m>t}`, every `gamma>0` gives

```text
P(C_hat!=C)
 <=P(|Re eta-t|<=gamma)+gamma^(-2)||A_m-eta||_2^2.       (1.5)
```

First choose `gamma` at a continuity scale, then choose `m`, and finally
place the finite row block far enough down the selector to make `epsilon`
small.  Hence the one-coordinate error can be made smaller than any
prescribed `delta>0`.

The packet factors may also be replaced by finite-valued quantizations.
Boundedness and the telescoping product identity give, uniformly in a row,

```text
||product_a phi_a - product_a tilde(phi_a)||_2
 <=K(phi_1,...,phi_s) sum_a||phi_a-tilde(phi_a)||_2.     (1.6)
```

Choose these finite quantizations only after `N,m` and the desired error
are frozen.  Thus the decoder used below is a function of finite remote
block names; conditioning on a whole invertible remote state is never used.

---

## 2. Contiguous anchors and entropy-relative Fano accuracy

Translate the frozen average by anchors `t=0,...,N-1`:

```text
A_(m,t)=U^t A_m,
C_t=U^t C,
C_hat_t=1_{Re A_(m,t)>t_0}.                              (2.1)
```

Here `t_0` is the threshold in (1.4), not the anchor index.  Stationarity
makes the coordinate error the same at every anchor.  If the error is at
most `delta`, conditional subadditivity and binary Fano give

```text
H(C_[0,N) | C_hat_[0,N))
 <=sum_(t=0)^(N-1) H(C_t|C_hat_t)
 <=N h_2(delta).                                         (2.2)
```

Since the decoded word is a deterministic function of the finite packet
role names, the same upper bound holds when conditioning on all those names.

The nontrivial binary process `C` is a mixing factor.  Its block entropy is
unbounded: recursively sparse translates of the time-zero partition have
arbitrarily large joint entropy, and every such finite join lies inside one
sufficiently long interval.  Therefore

```text
H_N=H(C_[0,N))->infinity.                                (2.3)
```

Zero entropy gives `H_N/N->0`.  Choose `delta_N downarrow 0` so that

```text
h_2(delta_N)<=sqrt(H_N)/N.                               (2.4)
```

This is possible because the right side tends to zero.  Equations
(2.2)--(2.4) give

```text
N h_2(delta_N)<=sqrt(H_N)=o(H_N).                        (2.5)
```

Now use Section 1 to choose `m_N` and a late finite row block with
coordinate error at most `delta_N`.  This proves (0.4).

### 2.1 Why this is not the R-860 radius circularity

No martingale approximation of a fixed decoder by a generator window is
needed.  At anchor `t`, the decoder reads the `s m_N` quantized packet
values at that same relative anchor.  Accuracy is bought by more remote
rows, not by a larger temporal radius around each role.  Thus `m=m(N)` can
be chosen after the entropy-relative target (2.4), regardless of an
unknown generator localization function `R(delta)`.

This does not make the decoder cheap.  Its number of remote roles grows,
and their physical centres may be extremely sparse.  KS entropy does not
charge sparse roles by the length `N` of one anchor window.

---

## 3. The legal order of choices and the gap ledger

For each `N`, the order is

```text
N and H_N
 ->delta_N
 ->m_N and finite reader quantizations
 ->Gram/privacy tolerances for this finite catalogue
 ->late packet rows with all centre gaps much larger than N
 ->freeze every row
 ->run anchors t=0,...,N-1.                              (3.1)
```

The rows are fixed before any individual anchor is evaluated and do not
depend on `t`.  They do depend on the block length `N`.  Full separation of
the original selector lets one require, for all distinct physical centres
in the finite catalogue,

```text
|n_(a,j_p)-n_(b,j_q)|>3N.                               (3.2)
```

Hence the translated role intervals remain disjoint and separated throughout
the anchor window.

There is no one fixed finite row catalogue satisfying (3.2) for unbounded
`N`: eventually a growing anchor window crosses its fixed gaps.  Reversing
the first and fifth choices in (3.1) would therefore destroy the block
mixing/privacy justification.  The legal construction is a diagonal family
of finite catalogues, not one stationary finite-share channel valid at every
block length.

This moving-catalogue feature is harmless for (0.4) but fatal to any silent
use of a fixed-channel SDPI or a fixed finite-partition entropy rate.

---

## 4. Exactly how much privacy lower mixing supplies

For each selected packet row `l` and role `a`, let `S_(a,l)^N` denote the
finite quantized name of that role over its translated length-`N` interval.
All role partitions and the target word `C_[0,N)` are fixed before the row
centres are sent apart.

Mixing through order `s` applies to every frozen collection of at most `s`
such block partitions.  There are only finitely many coalitions in one
catalogue, so the rows can be placed late enough that, with any prescribed
`epsilon_N>0`, simultaneously

```text
I(C_[0,N); (S_q^N)_(q in A))<=epsilon_N
                         whenever |A|<=s-1,              (4.1)
```

and every share-only coalition of size at most `s` has joint law as close
to product as desired.  Entropy continuity is used only after all alphabets
are finite and frozen; its modulus need not be uniform in `N`.

The threshold `s-1` is exact.  The target root plus one complete packet row
contains `s+1` process coordinates, the first arity not covered by lower
mixing.  That complete row is precisely where the top response lives.

For `s=2`, (4.1) says

```text
C_[0,N) is asymptotically independent of each individual share,
all individual shares are pairwise asymptotically independent. (4.2)
```

It does not say that `C_[0,N)` is independent of one pair of shares, much
less of the `2m_N`-share decoder.  For general `s`, it says privacy against
coalitions of at most `s-1` roles, not against a union of many incomplete
or complete rows.

Combining (0.4) and (4.1) gives a precise consequence of a strict packet
witness:

> At every long anchor scale it creates a finite, approximately
> `(s-1)`-private secret-sharing scheme whose growing full coalition
> reconstructs a fixed zero-rate mixing secret with entropy-relative
> vanishing uncertainty.

This consequence is proved; excluding such graph-origin schemes is open.

---

## 5. The Shearer/Fano quantifier fork

Write `L_N=s m_N` for the number of role shares.  For a coalition `A` with
`|A|<=s-1`, privacy and reconstruction give only the standard bound

```text
H_N
 <=H(C_[0,N)|all shares)
   +H((S_q^N)_(q notin A) | (S_q^N)_(q in A))
   +o(1)
 <=o(H_N)+sum_(q notin A) H(S_q^N)+o(1).                (5.1)
```

Shearer can average inequalities of this kind, but it cannot remove the
factor depending on the number of unprotected shares.  There are three legal
cases, none contradictory.

1. Keep `m` fixed and suppose its coordinate decoder has positive error
   `delta_m`.  The available Fano bound `N h_2(delta_m)` is linear and is
   useless relative to the sublinear `H_N` for sufficiently large `N`.
2. A fixed finite catalogue may instead decode the chosen quantizer exactly.
   Its Fano loss is then zero, but lower mixing still does not protect the
   complete reconstructing coalition.  The secret and all fixed output
   processes may simultaneously have zero entropy rate.
3. Let `m=m_N` grow.  Section 2 guarantees the Fano term `o(H_N)`, but the
   number of shares grows, fixed-order privacy does not cover their union,
   and zero entropy has no uniform rate over the moving catalogue.

The two advantages cannot be combined without a new theorem.  Saying both
“take `m` large” and “now apply the fixed-`m` entropy rate as `N->infinity`”
is the forbidden exchange.

Zero entropy also does not bound the entropy of the union by `o(N)` uniformly
in `m_N`: the role intervals form an arbitrarily sparse set whose convex
hull can be vastly larger than `N`.  Mixing systems of zero entropy can have
nearly maximal entropy on recursively chosen sparse samples.

### 5.1 Strict Gram can have an exact sign decoder

Let `S,R_1,R_2,...` be independent fair signs on an atomless probability
space and put

```text
eta=(4/5)S,
xi_j=(4/5)S+(3/5)R_j.                                  (5.2)
```

The `R_j` form an orthonormal sequence orthogonal to `S`, so

```text
xi_j ->eta weakly,
||xi_j||_2^2=1,
<xi_i,xi_j>=||eta||_2^2=16/25=:theta in (0,1)           (5.3)
```

for every `i!=j`.  Nevertheless

```text
sign(xi_j)=S=sign(eta)                                  (5.4)
```

pointwise: the common amplitude `4/5` is larger than the noise amplitude
`3/5`.  Thus the binary sign quantizer is decoded exactly from any single
row even though the wanderer has squared norm `9/25`.

This model is not a literal remote-packet sequence, has no graph-cluster
channel, and does not satisfy the rolewise lower-face provenance used in
Section 4.  It is not a graph counterexample.  Its exact scope is narrower:
strict Gram data and `0<theta<1` alone do not imply a positive finite-decoder
error.  The hardening theorem needs only the ability to make the error small,
so its proof is unchanged and includes the possibility that the error is
already zero.

---

## 6. One-site Schur dependence does not tensorize along anchors

For one late strict triple `i<j<k`, put

```text
R_k=xi_k-<xi_j,xi_k> ||xi_j||_2^(-2) xi_j.               (6.1)
```

Then R-870/R-875 give

```text
<xi_i,R_k> ->theta(1-theta)>0.                           (6.2)
```

After subtracting the vanishing means and taking a real phase, (6.2) is a
nonzero covariance of two fixed bounded variables.  Hence some finite
quantizations of them have positive one-site mutual information.

This does not yield positive information rate.  Once the triple is frozen,
the complete processes

```text
(U^t xi_i)_t,          (U^t R_k)_t                       (6.3)
```

are factors of the same zero-entropy `T`.  Every fixed finite quantization
of their joint process has entropy rate zero, and therefore its mutual-
information rate is zero.  A positive one-site covariance is compatible
with arbitrarily redundant adjacent names.

For this one fixed triple and fixed quantizers, the exact sufficient extra
hypothesis is

### `G_fixed-triple-anchor-information-tensorization(s)`

```text
there exist c>0 and N_l->infinity such that
I(Q(xi_i)_[0,N_l); Q'(R_k)_[0,N_l))>=cN_l-o(N_l).       (6.4)
```

Because the two quantized processes are fixed factors of `T`, zero entropy
makes their block mutual information `o(N_l)`, so (6.4) would be a
contradiction.  The unbounded windows in (6.4) are **not** required to remain
shorter than the fixed packet gaps: that would be impossible.  Accordingly,
one cannot justify (6.4) by repeatedly treating all translated packet
intervals as separated.  Neither the one-site Schur residual nor ordinary
mixing supplies this fixed-channel tensorization.

### 6.1 A dynamic zero-rate Schur firewall

On any atomless mixing zero-entropy base choose statically independent fair
signs `R_0,R_1,R_2,...` and set

```text
zeta_j=sqrt(theta)R_0+sqrt(1-theta)R_j.                  (6.5)
```

At one time,

```text
||zeta_j||_2=1,
<zeta_i,zeta_j>=theta,
<zeta_i,(I-|zeta_j><zeta_j|)zeta_k>
   =theta(1-theta)>0.                                   (6.6)
```

Translate all these fixed functions by `T`.  Their joint process is still a
factor of `T`, so every finite quantization has zero block entropy rate.
Mixing gives the ordinary fixed-orbit decorrelations.  Thus stationarity,
mixing, zero entropy and the complete one-site Schur ledger do not imply
(6.4).

The catalogue (6.5) is not made from remote powers of fixed packet readers
and has no graph-cluster channel.  It is not a counterexample to the open
gate; it is the exact local-CMI/tensorization firewall.

### 6.2 Moving below-gap partitions have no automatic zero-rate bound

To keep every anchor window shorter than all packet gaps while sending
`N->infinity`, choose a new triple `(i_N,j_N,k_N)` for each `N`.  The
regression variables and the finite quantizers exposing their dependence may
then also change; write the resulting finite processes as `X_N,Y_N`.
Pointwise zero entropy says, for every one fixed partition `P`,

```text
H(P_[0,L))/L ->0                  as L->infinity.         (6.7)
```

It gives no conclusion about the diagonal `H((X_N,Y_N)_[0,N))/N`.
This is not a technicality.  On any aperiodic system, a tall Rokhlin tower
can be labelled by a repeated binary de Bruijn word of order `N`; the moving
binary partition obtained at stage `N` has length-`N` block entropy
`N-o(N)`, even if the transformation itself has zero entropy.  Every one
frozen stage still satisfies (6.7) as its block length later tends to
infinity.

The tower partitions are not packet quantizers and give no graph
counterexample.  They prove exactly that a moving below-gap argument must
supply a separate graph-specific uniform-complexity estimate rather than
cite zero KS entropy pointwise.

---

## 7. Threshold privacy has exact finite firewalls

For `s=2`, let `S,R_1,...,R_d` be independent fair bits.  Choose distinct
nonzero vectors `u_l in F_2^d` and put

```text
Y_l=<u_l,R>,                 Z_l=S+Y_l.                  (7.1)
```

Every individual share is independent of `S`, all distinct variables in
the usual nonzero-vector catalogue can be made pairwise independent, and

```text
Y_l+Z_l=S                                                     (7.2)
```

in every row.  With `m<=2^d-1`, arbitrarily many complete rows share the
same exactly decoded bit while the entire catalogue is generated by only
`d+1=O(log m)` bits.

For fixed general `s`, the standard degree-`s-1` polynomial scheme over a
finite field gives the analogous firewall.  The secret is the constant
coefficient, shares are evaluations at distinct nonzero points, every
coalition of at most `s-1` shares is independent of the secret, and `s`
shares reconstruct it.  The whole catalogue is generated by only `s` field
symbols, apart from enlarging the field to provide enough labels.

These are static Shannon firewalls, not graph joinings.  They prove the
precise negative statement needed here: no universal Shearer or SDPI
inequality can infer full-coalition privacy, linear secret entropy, or a
positive rate from fixed-threshold privacy plus reconstruction.

The noisy-parity multirow law of R-875 supplies a closer role-product and
Schur firewall, at the cost of positive entropy in its iid-time lift.  The
present entropy argument cannot delete that cost without using the missing
same-one-`T` chronology.

---

## 8. Sharp sufficient entropy releases

R-879 leaves two clean sufficient statements.

### 8.1 Growing-coalition information release

For the exact hardening catalogues constructed in Sections 1--4, prove

```text
I(C_[0,N); (S_q^N)_(1<=q<=L_N))=o(H_N).                 (8.1)
```

But (0.4) gives the opposite identity

```text
I(C_[0,N); all shares)=H_N-o(H_N).                      (8.2)
```

Thus (8.1) immediately excludes the strict branch.  Any proposed
Shearer-type route must state the graph-specific premise which controls the
full coalition; the lower faces (4.1) are insufficient.

### 8.2 Fixed-triple anchor information tensorization

The fixed-channel version is exactly
`G_fixed-triple-anchor-information-tensorization(s)` from Section 6: freeze
one triple and fixed quantizers, then prove (6.4) for an unbounded sequence
`N_l`.  Zero entropy gives the contradictory `o(N_l)` bound because the
partitions are fixed.  No below-gap assertion is made for these unbounded
windows.

### 8.3 Moving below-gap tensorization requires uniform complexity

Alternatively, choose for every `N` a new triple whose six physical centres
have gaps greater than `3N`, and let `X_N,Y_N` be finite quantizers of its
outer and regression-residual variables.  A valid sufficient package is

### `G_moving-below-gap-anchor-tensorization-with-uniform-complexity(s)`

```text
I((X_N)_[0,N);(Y_N)_[0,N))>=cN-o(N)                    (8.3)
```

for one `c>0`, together with the independently proved uniform bound

```text
H((X_N,Y_N)_[0,N))=o(N).                                (8.4)
```

Equations (8.3)--(8.4) are contradictory.  The crucial point is that (8.4)
is an additional moving-partition theorem; it does not follow from
`h_mu(T)=0`.  Without (8.4), a linear moving-diagonal MI lower bound is not
contradicted by the pointwise entropy rate of any fixed partition.

The growing-coalition statement attacks synergy across packet rows.  The
fixed and moving anchor statements attack temporal redundancy with different
quantifiers.  Current hypotheses control none of these directions, and they
are not consequences of one another in the frozen chain.

---

## 9. Final ledger

```text
strict scalar tail Gram
 ->m-row average L2 error <=(1-theta)/m+o(1);             PROVED

nonzero bounded eta
 ->one fixed nontrivial binary quantizer C;               PROVED

mixing zero-entropy C process
 ->H_N->infinity and H_N=o(N);                            PROVED

m=m(N) row hardening
 ->N h_2(delta_N)=o(H_N);                                PROVED

finite packet quantization + contiguous anchors
 ->H(C_[0,N)|all remote shares)=o(H_N);                  PROVED

lower mixing through s
 ->privacy for every coalition of at most s-1 shares;    PROVED

lower mixing through s
 ->privacy for the growing s m_N-share coalition;        NO ARROW

fixed-threshold privacy + reconstruction
 ->positive entropy rate by Shearer/Fano/SDPI;            FALSE
                                                    finite OA firewall

strict scalar Gram
 ->every fixed finite quantizer has positive error;       FALSE
                                             exact-sign firewall (5.2)

positive one-site Schur covariance
 ->positive anchor-block CMI rate;                        FALSE SOFTLY
                                      zero-rate Schur process firewall

G_entropy-relative-growing-coalition-release(s);          OPEN
G_fixed-triple-anchor-information-tensorization(s);        OPEN
G_moving-below-gap-anchor-tensorization-with-
 uniform-complexity(s);                                   OPEN

G_centered-two-packet-three-row-Schur-release;            OPEN
G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release; OPEN

threefold mixing from current inputs;                     OPEN
least-order induction / universal multiple mixing;        OPEN
same-one-T graph counterexample;                          NONE.
```

The strongest conclusion is therefore not a positive entropy contradiction.
A strict graph witness would generate entropy-perfect noisy secret sharing
at every scale, with accuracy relative to the actual sublinear secret
entropy.  What remains unproved is that one-dimensional zero-entropy graph
chronology forbids the required growing high-order synergy.
