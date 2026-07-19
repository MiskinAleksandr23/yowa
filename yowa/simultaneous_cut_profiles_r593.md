# R-593 — Simultaneous all-cut Koopman profiles and the matched-vanishing wall

## 0. Verdict

Let `r>=3` be the least failed mixing order.  After one ordinary
subsequence, every separated bad row can be sorted and all of its adjacent
prefix/suffix cuts can be profiled simultaneously.  This gives a genuine
strengthening of the one-block audit in R-395, but it does not force order
descent.

The exact new facts are these.

1. A finite family of bounded sequences has a common Koopman-frame profile
   decomposition.  At every finite truncation its whole limiting Gram
   matrix is the sum of the matched profile Gram matrices and a positive
   residual Gram matrix.  The residuals become `U`-vanishing, but their
   mutual pairings need not vanish.

2. A moving product of `k` separated centered roles is `U`-vanishing whenever

   ```text
   2<=k<=r-2.                                             (0.1)
   ```

   A frame bounded from one of its roles is killed by lower-order mixing;
   a frame escaping every role adds one detecting anchor and is killed at
   order `k+1<=r-1`.

3. Consequently every strict interior adjacent cut has two individually
   `U`-vanishing sides and nevertheless retains the same nonzero top
   pairing.  The two endpoint cuts retain the two R-395 profiles, but in
   different `(r-1)`-block sequences and different energy budgets.  Nesting
   does not move either endpoint profile through an interior cut.

4. For real centered indicator witnesses, all cuts form two asymptotically
   orthogonal flags.  Their normalized cross-Gram matrix is exactly

   ```text
   C=gamma L,       ||C||_(op)<=1,                       (0.2)
   gamma=rho/product_i||f_i||_2,
   L_(ab)=0                         (a<b),
   L_(aa)=1,
   L_(ab)=product_(j=b+1)^a
              [(1-2p_j)/sqrt(p_j(1-p_j))]       (a>b), (0.3)
   ```

   for `0<=a,b<=r-2` and `p_j=mu(A_j)`.  Hence

   ```text
   |gamma|<=||L||_(op)^(-1).                             (0.4)
   ```

   This can be strictly sharper than scalar Cauchy--Schwarz for biased
   indicators.  For balanced signs, however, `L=I_(r-1)`.  The abstract
   soft pure-top parity law realizes `C=gamma I` exactly for every
   `|gamma|<=1`.

Thus simultaneous nesting forces neither proposed alternative.  A bounded
frame at an endpoint is the omitted original anchor and reproduces the
order-`r` defect, not a lower-order contradiction.  At an interior cut
there are no nonzero individual profiles at all, so there cannot be two
orthogonal nonattenuated profiles inside one block budget.  What survives
is a matched diffuse residual pairing.

The literal one-transformation question remains: exclude such a matched
vanishing full-row pairing by an origin-sensitive uniform theorem.  The
all-cut contraction (0.2)--(0.4) is the strongest unconditional gain.

---

## 1. Sorted row and adjacent cuts

Take fixed bounded real centered functions `f_0,...,f_(r-1)` and an
arbitrary separated row with

```text
min_(i!=j)|n_i(m)-n_j(m)|->infinity,
int product_(i=0)^(r-1) U^(n_i(m))f_i dmu ->rho!=0.     (1.1)
```

There are only `r!` orders.  Pass to an ordinary subsequence on which one
order is fixed, relabel the fixed observables by that fixed permutation,
and write

```text
n_0(m)<n_1(m)<...<n_(r-1)(m).                           (1.2)
```

A common translation permits `n_0(m)=0`; none of the arguments requires
this normalization.  In particular the original times may have arbitrary
signs.

For `0<=a<=r-2`, put

```text
P_(a,m)=product_(i=0)^a U^(n_i(m))f_i,
Q_(a,m)=product_(i=a+1)^(r-1) U^(n_i(m))f_i.            (1.3)
```

Their means tend to zero because each is a proper separated product.
Write `P_a^o=P_a-EP_a` and `Q_a^o=Q_a-EQ_a`.  Then

```text
<P_a^o,Q_a^o> ->rho                                    (1.4)
```

in the real Hilbert space `H=L2_0(mu)`.  The complex version follows after
placing conjugates consistently in (1.3).

Lower-order mixing applied to the fixed functions `|f_i|^2` gives

```text
||P_a^o||_2^2 ->E_a:=product_(i=0)^a||f_i||_2^2,
||Q_a^o||_2^2 ->F_a:=product_(i=a+1)^(r-1)||f_i||_2^2,
E_a F_a=E:=product_(i=0)^(r-1)||f_i||_2^2.             (1.5)
```

All limits below are retained on one further ordinary subsequence.  There
are only finitely many cuts and Gram entries.

---

## 2. A common-frame finite-family profile theorem

Let `U^n->0` weakly on a separable Hilbert space `H` as `|n|->infinity`.
For a finite bounded family

```text
z_m=(z_m^(1),...,z_m^(d)) in H^d,                       (2.1)
```

apply the R-395 profile extraction to `H^d` with diagonal dislocation
`U^n direct-sum ... direct-sum U^n`.

### Theorem 2.1 (simultaneous profile and residual-Gram identity)

After a subsequence there are common integer frames `k_m^j`, coordinate
profiles `phi_j^(ell)`, and remainders `r_m^(ell,J)` such that

```text
z_m^(ell)=sum_(j=1)^J U^(k_m^j)phi_j^(ell)
             +r_m^(ell,J),                              (2.2)
|k_m^i-k_m^j|->infinity                    (i!=j),       (2.3)
sum_j||phi_j^(ell)||_2^2
 <=limsup_m||z_m^(ell)||_2^2,                           (2.4)
lim_(J->infinity) max_ell eta(r^(ell,J))=0.             (2.5)
```

After diagonalizing the finitely many Gram entries, for every fixed `J`,

```text
G_(ell ell')
 :=lim_m <z_m^(ell),z_m^(ell')>
 =sum_(j=1)^J <phi_j^(ell),phi_j^(ell')>
    +D_(ell ell')^J,                                    (2.6)
D^J=lim_m[<r_m^(ell,J),r_m^(ell',J)>] >=0.              (2.7)
```

The inequality in (2.7) means positive semidefinite.

#### Proof

The vector-valued R-395 extraction gives (2.2)--(2.5).  Different frames
are asymptotically orthogonal by weak mixing of `U`; every selected-frame
remainder is weakly zero in that frame.  Expanding a finite truncation
therefore gives (2.6).  Each finite-stage remainder Gram matrix is positive,
so its entrywise limit is positive.  QED.

The term `D^J` cannot be deleted.  Two norm-one sequences can both have
dislocation size zero and inner product one.  Profile compactness controls
pairing with a fixed translated vector, not the identity pairing of two
moving diffuse vectors.

---

## 3. Profile classification for every proper block size

Let `I` be a fixed set of `k` roles and define

```text
X_m=product_(i in I)U^(n_i(m))f_i-E[product_(i in I)U^(n_i(m))f_i]. (3.1)
```

### Lemma 3.1 (interior-block `U`-vanishing)

If `2<=k<=r-2`, then

```text
eta(X)=0.                                                (3.2)
```

#### Proof

Take an arbitrary frame `c_m`.  After a finite diagonal subsequence exactly
one of the following holds.

* `c_m-n_j(m)` is bounded for some `j in I`.  Make it constant.  Testing
  `U^(-c_m)X_m` against fixed bounded `h` leaves one zero-time cluster
  containing `h` and `f_j`, and `k-1` separated centered clusters.  This is
  an order-`k<=r-2` lower-order mixing test and its limit is zero.

* `min_(i in I)|c_m-n_i(m)|->infinity`.  A bounded test adds one escaping
  anchor to the `k` centered roles.  All `k+1<=r-1` times are separated, so
  lower-order mixing again makes the limit zero.

Bounded tests are dense and the `L2` norms are uniformly bounded by (1.5).
Every dislocated weak limit is therefore zero.  QED.

For `k=1`, (3.1) is one exact profile in its role frame.  For `k=r-1`, a
frame bounded from a role inside the block is still zero, but an escaping
frame adds the missing `r`th anchor and may survive.  Every such survivor is
another order-`r` failed row, exactly as in R-395.

Negative frames and negative original times cause no change: only bounded
differences and absolute divergence enter the proof.

---

## 4. The fully compatible all-cut profile ledger

Apply Theorem 2.1 to the `2(r-1)` sequences

```text
(P_0^o,...,P_(r-2)^o,Q_0^o,...,Q_(r-2)^o).             (4.1)
```

At the left endpoint, `P_0=U^(n_0)f_0` is a singleton.  Dislocating by
`n_0` and using (1.4), the opposite `(r-1)`-block has a profile `beta_L`
with

```text
U^(-n_0)Q_0^o ->beta_L weakly,
<f_0,beta_L>=rho,
||beta_L||_2>=|rho|/||f_0||_2.                          (4.2)
```

At the right endpoint there is a profile `beta_R` in the other
`(r-1)`-block:

```text
U^(-n_(r-1))P_(r-2)^o ->beta_R weakly,
<beta_R,f_(r-1)>=rho,
||beta_R||_2>=|rho|/||f_(r-1)||_2.                     (4.3)
```

The frame in (4.2) is the omitted role of `Q_0`, and the frame in (4.3) is
the omitted role of `P_(r-2)`.  They reproduce the original order-`r`
failure.  They are not lower-order reanchoring contradictions.

For every strict interior cut

```text
1<=a<=r-3,                                              (4.4)
```

both block sizes lie between `2` and `r-2`.  Lemma 3.1 gives

```text
eta(P_a^o)=eta(Q_a^o)=0,
lim_m<P_a^o,Q_a^o>=rho!=0.                              (4.5)
```

Thus (2.6) has no profile term in these two coordinates: the whole value
`rho` lies in the residual matrix `D^J`, even after `J->infinity`.

For `r=3` there is no interior cut.  Simultaneous profiling gives only the
two endpoint versions of R-395 and no branching.  For every `r>=4`, (4.5)
is the decisive new matched-vanishing obstruction.

The exact nesting identities

```text
P_(a+1)=P_a U^(n_(a+1))f_(a+1),
Q_a=U^(n_(a+1))f_(a+1)Q_(a+1)                          (4.6)
```

do not transport weak profiles.  Multiplication is by a different moving
operator at every `m`; weak convergence supplies no compactness for (4.6).

---

## 5. The all-cut cross-Gram contraction

The simultaneous cuts do impose one useful finite compatibility law.

### Theorem 5.1 (orthogonal flags and a contraction)

After centering as above,

```text
lim_m<P_a^o,P_b^o>=1_(a=b)E_a,
lim_m<Q_a^o,Q_b^o>=1_(a=b)F_a.                          (5.1)
```

Let

```text
C_(ab)=lim_m <P_a^o,Q_b^o>/sqrt(E_a F_b),
0<=a,b<=r-2,                                            (5.2)
```

after one finite subsequence.  Then

```text
||C||_(ell2^(r-1)->ell2^(r-1))<=1,
C_(aa)=gamma:=rho/sqrt(E).                              (5.3)
```

#### Proof

For `a<b`, the prefix inner product contains squared factors on the
overlap and at least one additional centered role.  It is a proper
lower-order mixing test and tends to zero.  The suffix proof is identical;
the diagonal norms are (1.5).  Hence the two normalized families are
asymptotically orthonormal.  The cross matrix between two orthonormal
families is a contraction; pass the finite Gram inequality to the limit.
Equation (1.4) gives the diagonal.  QED.

For arbitrary bounded witnesses the entries below the diagonal are new
order-`r` correlations with squared overlap observables.  They are not
determined by `rho`.  Centered indicators give a closed formula.

### Corollary 5.2 (exact indicator matrix)

Let `f_i=1_(A_i)-p_i`, where `0<p_i<1`, and put

```text
e_i=p_i(1-p_i),       c_i=1-2p_i,
d_i=c_i/sqrt(e_i).                                      (5.4)
```

Since

```text
f_i^2=c_i f_i+e_i,                                      (5.5)
```

lower-order mixing kills every expansion term which deletes a role.
Therefore

```text
<P_a^o,Q_b^o> ->0                         (a<b),
<P_a^o,Q_a^o> ->rho,
<P_a^o,Q_b^o> ->rho product_(j=b+1)^a c_j (a>b).        (5.6)
```

After normalization, (5.2) is `C=gamma L`, where `L` is the
`(r-1)`-by-`(r-1)` lower triangular matrix in (0.3).  Hence (0.4).
If some `d_j!=0` for `1<=j<=r-2`, then `||L||_(HS)^2>r-1`, so
`||L||_(op)>1` and the bound is strict.  Equality with the scalar Cauchy
bound occurs for the balanced case `p_i=1/2` on every transferred interior
role, when `L=I`.

This is a real simultaneous-cut gain: it couples all adjacent cuts in one
finite matrix.  It remains a coefficient bound, not a contradiction to an
arbitrarily small nonzero `rho`.

---

## 6. Why neither proposed branching alternative follows

### 6.1 No lower-order original-role frame

For a multi-role block, every frame bounded from a role inside that block
is zero by Lemma 3.1.  At an endpoint the surviving frame is the role
omitted from the `(r-1)`-block, so testing it restores all `r` roles.  It is
the original defect, not a proper row.

### 6.2 No two profiles in one budget

The endpoint profiles (4.2) and (4.3) occur in different moving block
sequences.  A direct-sum profile theorem charges them to different
coordinates and to the sum of the corresponding budgets.  Every interior
coordinate has no profile at all.  The repeated diagonal entries of `C`
are pairings of different flag vectors, not orthogonal profiles of one
fixed vector sequence.

The residual-Gram term is essential.  Vanishing of each remainder against
every fixed moving frame does not imply vanishing of the pairing of two
remainders which move together.

### 6.3 Ordered sum grids

An ordered sum of `K` independently separated copies replaces each flag by
`K` asymptotically orthogonal copies.  Its energy budget grows by `K`; after
normalization the same matrix `C` remains.  Tensor replication replaces
`C` by a tensor power and attenuates a soft diagonal as `|gamma|^K`.
Keeping one shared secret can avoid attenuation only by synchronizing the
copies, which is not supplied by an ordered grid of literal independent
power rows.  Thus one grid neither branches inside the original budget nor
improves (0.4).

---

## 7. Exact stress models and provenance

### 7.1 Abstract pure-top noisy parity

Let `X_0,...,X_(r-1)` be signs with

```text
P(X=x)=2^(-r)[1+theta product_i x_i],       |theta|<=1. (7.1)
```

Every proper marginal is fair product.  With

```text
p_a=product_(i<=a)X_i,
q_b=product_(i>b)X_i,                                    (7.2)
```

one has exactly

```text
E(p_a p_b)=1_(a=b),
E(q_a q_b)=1_(a=b),
E(p_a q_b)=theta 1_(a=b).                               (7.3)
```

Thus `C=theta I_(r-1)` and every Hilbert compatibility condition is sharp.
Taking iid copies in time gives an ergodic mixing proper-product joining of
Bernoulli marginals.

This is an abstract joining stress.  It is not known to be a separated
off-diagonal cluster of powers of one mixing transformation.  For the
Bernoulli marginal shift it cannot be one, because that shift mixes of all
orders.  Promoting (7.1) to literal one-`T` power provenance would itself be
a counterexample to the target theorem.

### 7.2 Bilateral-shift matched vanishing clouds

Let `U` be the bilateral shift on `ell2(Z)`.  Choose mutually disjoint
finite sets `S_(a,m),T_(a,m)` of size `N_m->infinity` and put

```text
v_(a,m)=N_m^(-1/2)sum_(k in S_(a,m))e_k,
w_(a,m)=N_m^(-1/2)sum_(k in T_(a,m))e_k,
x_(a,m)=v_(a,m),
y_(a,m)=theta v_(a,m)+sqrt(1-theta^2)w_(a,m).           (7.4)
```

Arrange all clouds orthogonally.  Then both families are orthonormal,
their cross matrix is `theta I`, and every coordinate sequence has
dislocation size zero: its largest coefficient is `N_m^(-1/2)->0`.
Nevertheless `<x_(a,m),y_(a,m)>=theta`.

This exactly realizes the residual matrix in (2.6).  It has a mixing
unitary but no multiplication law, fixed observables, probability joining,
or off-diagonal graph provenance.

### 7.3 Genuine Bernoulli literal powers

Let `T` be the two-sided fair Bernoulli shift and `f(omega)=omega_0`.
For genuinely distinct integers `n_i(m)`, every block product is a Walsh
character.  Different prefixes are orthogonal, different suffixes are
orthogonal, every block of at least two roles with diverging diameter is
`U`-vanishing, and

```text
int product_i U^(n_i(m))f dmu=0                         (7.5)
```

exactly.  This model has the required one fixed transformation, literal
powers, fixed observables, arbitrary signed times, and ordinary limits.  It
verifies the vanishing lemmas but cannot retain a nonzero top coefficient.

Among the three stresses, only this zero-defect Bernoulli model has verified
literal one-`T` power provenance.  The parity law and bilateral clouds test
the exact abstract gap and must not be advertised as counterexamples.

---

## 8. Quantifier and scope audit

1. Sorting uses one of finitely many permutations and hence an ordinary
   subsequence.  The observables are relabeled once and remain fixed.
2. All cuts, profile frames, and finite Gram entries are diagonalized on one
   ordinary subsequence.  No density or Cesaro subsequence is used.
3. The block-vanishing proof covers every finite `r`.  For `r=3` there is no
   interior cut; for `r>=4` every interior cut obeys (4.5).
4. Frames and original times range over all of `Z`; no positivity or ratio
   ordering of gaps is assumed.
5. Squared-observable expansions in Section 5 use fixed indicators.  No
   tuple-dependent observable is inserted into lower-order mixing.
6. A profile is only an `L2` weak limit.  It is not promoted to a factor,
   positive operator, or graph joining.
7. The finite-family theorem retains the residual Gram matrix.  Deleting it
   would be false even for the bilateral shift.
8. Ordered replication either enlarges the budget or attenuates the soft
   coefficient.  A shared-label replication has different provenance.

---

## 9. The surviving origin-sensitive statement

The simultaneous-cut route would close if literal powers of one fixed
mixing transformation implied either of the following.

```text
(A) matched-vanishing decay:
    eta(X_m)=eta(Y_m)=0 and X_m,Y_m are complementary
    fixed-observable row blocks  => <X_m,Y_m>->0;

(B) one-budget transport:
    the endpoint profiles (4.2),(4.3) can be moved, without attenuation,
    into pairwise-divergent frames of one fixed (r-1)-block sequence.
```

Statement (A) is a uniform full-row theorem, not ordinary mixing: its two
sides together contain all `r` roles.  Statement (B) is exactly the compact
multiplication/provenance step missing from R-395.  The all-cut matrix shows
that static nesting alone supplies neither.

---

## 10. Registry summary

**Mechanism.**  Simultaneously profile every adjacent prefix/suffix cut of
one sorted least-order bad row and retain all nesting-compatible Gram data.

**Strongest lemma.**  Interior block products of sizes `2,...,r-2` are
`U`-vanishing, while their complementary pairings retain `rho`; all
centered-indicator cuts form the exact contraction `C=gamma L` in
(0.2)--(0.4).

**Exact gap.**  The common profile theorem has a positive matched residual
Gram matrix.  Simultaneous `U`-vanishing does not control mutual pairing,
and endpoint profiles live in different block budgets.

**Strength.**  This is a genuine all-cut compatibility theorem beyond
R-395 and can sharpen the allowed normalized coefficient for biased
indicators.  It does not force lower-order mixing or multiple profiles in
one energy budget.

**Examples and objections.**  Abstract soft/hard pure-top parity saturates
the balanced matrix; bilateral-shift clouds realize matched vanishing;
literal Bernoulli powers verify every vanishing conclusion but have zero
top response.  Only the last has verified one-`T` power provenance.

**Files.**  This report is `simultaneous_cut_profiles_r593.md`; the exact
finite Gram, biased-indicator triangular, contraction, and diffuse-cloud
ledgers are checked by `verify_r593_simultaneous_cut_profiles.py`.

**Status.**  Completed as an exact negative resolution of static
simultaneous-cut branching, with matched-vanishing decay isolated as the
origin-sensitive successor.
