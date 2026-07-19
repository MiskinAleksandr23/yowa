# R-776: linear noisy features and the exact Markov/cross-chart trilemma

## 0. Verdict

An independent Gaussian or Bernoulli tag does give a clean new **external
linear-feature lemma**, but it does not change the physical provenance gate.

Let `X_1,...,X_N` be centered orthogonal word vectors of squared norm
`sigma^2`, put

```text
v=N^(-1/2)sum_w X_w,
```

and let `G` be centered, orthogonal to the word span, with
`||G||_2^2=tau^2`.  For

```text
L=G+epsilon v,
s^2=||L||_2^2=tau^2+epsilon^2 sigma^2,
P_lin=P_1+|L><L|/s^2,                               (0.1)
```

where `P_1` projects onto the constants, one has exactly

```text
Phi_N(P_lin)
 :=<v,P_lin v>-N^(-1)sum_w<X_w,P_lin X_w>
 =epsilon^2 sigma^4/s^2 (1-1/N).                  (0.2)
```

Thus a rank-two linear observation retains a uniform fraction of the flat
energy, has the ideal `1/N` word diagonal, uses no hard atom boundary and
needs no high-degree polynomial.  Moreover, every one-arm response
coefficient in (0.2) is determined by the two-point word Gram.  This is a
genuine positive lemma.

The proposal then meets an exact trilemma.

1. `P_lin` has fixed rank and (0.2), but it is not positivity preserving in
   general.  Although it fixes `1`, it is not a conditional expectation or
   a Markov arm operator.  Its external square is a signed compression, not
   an unweighted R-425 joining.
2. Replacing it by the conditional expectation onto the complete noisy
   observation `sigma(L)` restores the Markov property, but the range has
   growing rank for a discrete observation and infinite rank for a
   Gaussian observation.
3. Replacing it by a fixed finite-state stochastic channel whose transition
   probabilities are globally affine in the untruncated Rademacher flat
   restores both the Markov property and finite rank, but positivity forces
   the retained flat energy to be at most `1/N`.  Constant retention requires
   saturation/clipping, which is again the branch-dependent nonlinear
   stochastic feature of R-772Q.

There is also an exact two-chart formula.  If `L_L,L_R` are the two physical
linear readers, the whole deleted cross response is

```text
Phi_N(P_L,P_R)
 =epsilon^2 sigma^4 <L_L,L_R>/(s_L^2 s_R^2)
    (1-1/N).                                       (0.3)
```

All sidewise moving-test algebra has disappeared, but the missing physical
input is now precisely the scalar cross chart `<L_L,L_R>`.  Identical
one-arm laws allow this normalized scalar to be `+1`, `0`, or `-1`.
On the Bernoulli product extension a tag at two distinct physical times is
independent, while one literally common tag is the repeated time-zero
anchor.  Deleting that anchor makes the remote tags independent; retaining
it gives the exact shared-anchor bare square and its cancelling residual.

Indeed, for every orthogonal projection `P`, including `P_lin` and a
stochastic-label conditional expectation,

```text
Phi_N(I)=0,
Phi_N(I-P)=-Phi_N(P).                               (0.4)
```

Therefore independent noise neither removes the R-758/R-762 residual nor
creates a legal full-top tag contribution.  It only separates the already
known external compression from the unknown cross chart more transparently.

Relative to R-775, the fixed-rank grouped matching firewall becomes even
cleaner, but a positive physical critical matching still has to live in a
grouped-to-physical transport defect.  The noisy reader does not release
that defect to a previsible selector or a reader-last term.

The minimal surviving statement is `G_linear-cross-origin`: on one legal
disjoint interleaved row, before the matching/sector selector is exposed,
the two linear readers must have a uniformly positive cross chart carried
by the inherited full-top base response rather than by a repeated tag
address or a proper face.  Nothing proved here supplies that statement.

No proof or counterexample for universal multiple mixing is obtained.

---

## 1. The product extension and the location of the tag

Let `(X,mu,T)` be the hypothetical least-failure system and let
`(Omega,beta,S)` be a Bernoulli shift carrying either fair signs or standard
Gaussian coordinates `(G_n)_(n in Z)`.  Passing to

```text
R=T times S                                             (1.1)
```

preserves every old correlation when the old observables are lifted from
`X`.  It also preserves every already valid mixing order: on pure tensors
the correlation splits into its `T` and Bernoulli factors, and bounded
approximation finishes.  Thus the product extension is a legitimate place
to test the proposal.

At distinct graph times the Bernoulli tags are exactly independent.  The
same tag occurs twice only when the two occurrences have the same literal
time coordinate.  This gives the binding address dichotomy:

```text
same tag coordinate       -> repeated physical address;
disjoint legal endpoint   -> independent tag coordinates.     (1.2)
```

There is no nonconstant global random seed invariant under `R`: adjoining
one would destroy ergodicity and hence mixing.  Consequently a phrase such
as “use one common independent `G` in both charts” is not neutral physical
bookkeeping.  It either means the repeated anchor in (1.2), or it means an
external coupling not generated by powers of the one transformation.

---

## 2. Exact external noisy-feature lemma

Work first in one real Hilbert space.  The complex case follows by the
usual finite phase polarization.  Assume

```text
<1,X_w>=0,
<X_u,X_w>=sigma^2 1_(u=w),
<G,1>=0,
<G,X_w>=0,
||G||_2^2=tau^2.                                  (2.1)
```

Then `||v||_2^2=sigma^2` and

```text
<X_w,L>=epsilon sigma^2/sqrt(N).                   (2.2)
```

Since every word is centered, the constant part of `P_lin` is invisible,
and

```text
P_lin X_w
 =epsilon sigma^2/(sqrt(N)s^2) L.                  (2.3)
```

Hence every entry of the projected word Gram is

```text
<P_lin X_u,P_lin X_w>
 =epsilon^2 sigma^4/(N s^2).                       (2.4)
```

### Proposition 2.1 (fixed-rank noisy flat retention)

Under (2.1),

```text
T_lin:=<v,P_lin v>=epsilon^2 sigma^4/s^2,
D_lin:=N^(-1)sum_w<X_w,P_lin X_w>
      =epsilon^2 sigma^4/(N s^2),                  (2.5)

Phi_N(P_lin)=T_lin-D_lin
 =epsilon^2 sigma^4/s^2(1-1/N).                   (2.6)
```

The projection has rank at most two and operator norm one.

#### Proof

Sum (2.3) over `w` with coefficient `N^(-1/2)` to get

```text
P_lin v=epsilon sigma^2/s^2 L.                     (2.7)
```

Its inner product with `v` is the first expression in (2.5).  Equation
(2.4) gives the second.  Subtraction proves (2.6).  QED.

For fixed positive `epsilon,tau,sigma`, (2.6) is bounded away from zero.
The noise is not needed for the algebra: `tau=0` gives the rank-one flat
projection of R-759/R-763.  Its only possible purpose is to add constants,
boundedness or a chart shared between the two physical arms.  The next
sections show exactly why it supplies none of those three physical facts.

### 2.1 Linearity removes only the one-arm moving test

The coefficient (2.2) uses only a two-point Gram entry.  Therefore, in any
completed history with the same orthogonal word ledger, its numerical value
is independent of the order in which that history was completed.  No hard
boundary, atom mass, reciprocal weight or polynomial approximation occurs.

This is the precise positive content of “linearity makes AFS exact.”  It
makes the **two separate one-arm columns** exact.  It does not identify the
two columns inside one physical coupling space.  That identification is the
cross chart in Section 5.

---

## 3. Fixed rank is not a Markov realization

`P_lin` fixes constants, but an orthogonal projection onto a linear
regression space need not preserve the positive cone.

### Proposition 3.1 (four-point positivity failure)

Let `G,X` be independent fair signs, take `epsilon=1/2`, and put

```text
L=G+X/2,
P=projection onto span{1,L}.                       (3.1)
```

For `f=1_(G=1,X=1)`,

```text
Pf=1/4+(3/10)L.                                    (3.2)
```

At `(G,X)=(-1,-1)`, where `L=-3/2`, this equals `-1/5`.
Thus `P` is not positive and hence is neither a conditional expectation nor
a Markov operator.

#### Proof

The four values of `L` are `3/2,1/2,-1/2,-3/2`, each with mass `1/4`, so

```text
E L=0,       E L^2=5/4,
E f=1/4,     E(fL)=3/8.                            (3.3)
```

The linear regression coefficient is `(3/8)/(5/4)=3/10`, proving (3.2)
and the negative value.  QED.

Equivalently, the formal kernel of `P_lin` is

```text
W_lin(x,y)=1+L(x)L(y)/s^2.                         (3.4)
```

In the example it takes negative values.  With a Gaussian tag it is
unbounded below for every nonzero coefficient.  Thus Gaussian noise makes
the signed-kernel problem stronger, not weaker.

### 3.1 Full conditioning loses fixed rank

The genuine conditional expectation

```text
P_obs=E(.|sigma(L))                                (3.5)
```

is positive, unital and Markov.  But a nondegenerate Gaussian tag makes
the law of `L` nonatomic, so `L2(sigma(L))` is infinite dimensional and
`P_obs` has infinite rank.  For a discrete tag and an `N`-word Rademacher
flat, the observation has a number of values growing with `N` for every
generic choice of `epsilon`; its conditional-expectation rank grows
accordingly.

Projecting only onto `span{1,L}` recovers fixed rank precisely by giving up
the Markov property.  Calling (3.5) a “linear observation” does not make its
conditional expectation a linear-regression projection for a non-Gaussian
flat.

---

## 4. Globally affine finite-state Markov channels dilute exactly

There is a sharp version of the boundedness problem which covers a bounded
affine stochastic label, not merely the projection (0.1).

Let `X_1,...,X_N` be iid fair signs and set

```text
S=sum_w X_w,              v=S/sqrt(N).             (4.1)
```

Let `Y` take values in a fixed finite alphabet `Gamma`, and suppose its
transition probabilities are globally affine in the untruncated flat:

```text
P(Y=gamma|S)=p_gamma+b_gamma S,                    (4.2)
sum_gamma p_gamma=1,       sum_gamma b_gamma=0.    (4.3)
```

### Proposition 4.1 (affine Markov dilution)

If (4.2) is a probability for every value of `S`, then

```text
||E(v|Y)||_2^2
 =N sum_gamma b_gamma^2/p_gamma
 <=1/N.                                            (4.4)
```

Terms with `p_gamma=0` are omitted; positivity then forces their
`b_gamma` to be zero.

#### Proof

The extreme events `S=N` and `S=-N` both have positive probability.
Therefore

```text
p_gamma+Nb_gamma>=0,
p_gamma-Nb_gamma>=0,
|b_gamma|<=p_gamma/N.                              (4.5)
```

Since `E S=0` and `E S^2=N`, the atom mass is `p_gamma` and

```text
E[v 1_(Y=gamma)]
 =E[v(p_gamma+b_gamma S)]
 =b_gamma sqrt(N).                                 (4.6)
```

Thus `E(v|Y=gamma)=b_gamma sqrt(N)/p_gamma`, which gives the
equality in (4.4).  Using (4.5),

```text
N sum_gamma b_gamma^2/p_gamma
 <=N sum_gamma p_gamma/N^2=1/N.                   (4.7)
```

QED.

The binary extremizer is

```text
P(Y=ell|S)=(1+ell S/N)/2,          ell in {-1,1}, (4.8)
```

for which equality holds in (4.4).  Its deleted word response is only
`O(1/N)`.

The same conclusion can be phrased with probabilities affine in `v`:
the slope is forced to be `O(N^(-1/2))` because
`||v||_infinity=sqrt(N)`.  Adding a bounded independent tag to the input
does not improve this extreme-value constraint.  With an unbounded Gaussian
tag, a globally affine nonconstant probability on the whole support is
impossible.

### 4.1 Why saturation returns exactly to R-772Q

One can retain constant energy by replacing `v` with a bounded odd
saturation `h_K(v)`, for example `clip_K(v)`, and setting

```text
P(Y=ell|v)=[1+alpha ell h_K(v)]/2.                 (4.9)
```

Uniform fourth-moment control lets `E[v h_K(v)]` retain most of
`||v||_2^2` for a suitable fixed `K`, so (4.9) is a valid rank-two lower
frame.  But the event sampled from (4.9) depends nonlinearly on the current
whole-depth flat.  On branch `j` it is a different event
`Y_j=Q(h_K(v_j),A_j)`.  This is precisely the universally boundary-null
stochastic quantizer of R-772Q, including its fixed-rule versus fixed-feature
firewall.  Smoothness of `h_K` removes hard discontinuities; it does not
make the source reader common across histories.

Thus no fixed-rank Markov option remains between Proposition 4.1 and the
already audited R-772Q route.

---

## 5. Exact two-chart reduction

Suppose the left and right physical charts are realized in one Hilbert
space and carry word packets `X_w^L,X_w^R`, tags `G_L,G_R`, flats
`v_L,v_R`, and readers

```text
L_L=G_L+epsilon v_L,
L_R=G_R+epsilon v_R.                               (5.1)
```

Assume the sidewise versions of (2.1), with norms `s_L,s_R`.  Let `P_L`
and `P_R` be the corresponding projections onto constants plus their
linear reader.  Then

```text
P_L X_u^L=epsilon sigma^2/(sqrt(N)s_L^2)L_L,
P_R X_w^R=epsilon sigma^2/(sqrt(N)s_R^2)L_R.       (5.2)
```

### Proposition 5.1 (linear AFS equals one cross scalar)

The projected deleted cross response is exactly

```text
Phi_N(P_L,P_R)
 :=N^(-1)sum_(u!=w)<P_LX_u^L,P_RX_w^R>

 =epsilon^2 sigma^4 <L_L,L_R>/(s_L^2s_R^2)
    (1-1/N).                                       (5.3)
```

For `s_L=s_R=s`, write

```text
kappa_LR=<L_L,L_R>/s^2.                            (5.4)
```

Then (5.3) is the grouped value (2.6) multiplied by `kappa_LR`.

#### Proof

Insert (5.2).  Every off-diagonal entry is the same, and there are
`N(N-1)` ordered pairs under the normalization `N^(-1)`.  QED.

This proposition is the strongest exact positive output of the noisy
proposal.  It eliminates atom boundaries, rare atoms, high degree and every
one-arm moving coefficient.  The full grouped-to-interleaved question has
become the single identity

```text
Re kappa_LR=1-o(1)                                 (5.5)
```

for comparison-preserving AFS, or merely

```text
Re kappa_LR>=c_0>0                                 (5.6)
```

for a positive endpoint.  Neither condition follows from the side laws.

### 5.1 Exact `+1/0/-1` cross-chart stress

Take a symmetric pair `(G,v)` satisfying (2.1).  The following three
couplings have identical left and right one-arm laws:

```text
(G_R,v_R)=(G_L,v_L),                 kappa_LR=+1;
(G_R,v_R) independent of (G_L,v_L),  kappa_LR= 0;
(G_R,v_R)=(-G_L,-v_L),               kappa_LR=-1.  (5.7)
```

Every sidewise response coefficient, feature rank, norm and diagonal ledger
is identical.  Thus fixed rank plus an identical noisy observation rule
does not determine even the sign of the physical cross response.

Even one common tag is insufficient.  If `G_R=G_L=G`, while `v_R` is
independent of `v_L` and of `G`, then

```text
kappa_LR=tau^2/(tau^2+epsilon^2 sigma^2).          (5.8)
```

If instead `v_R=-v_L`,

```text
kappa_LR=(tau^2-epsilon^2 sigma^2)
          /(tau^2+epsilon^2 sigma^2),              (5.9)
```

which can be positive, zero or negative.  A common source of noise is not
a common response feature.

### 5.2 A literal same-`T` synchronization stress

Let one Bernoulli shift carry a fixed sign payload `q_n`, an independent
tag `G_n`, and choose a finite set of distinct word offsets `S_N`.  Put

```text
X_(w,n)=q_(n+s_w),
v_n=N^(-1/2)sum_w X_(w,n),
L_n=G_n+epsilon v_n.                               (5.10)
```

At one fixed `n`, the words are orthogonal and Proposition 2.1 applies.
Choose `m-n` outside the finite difference set `S_N-S_N` and nonzero.  The
two word blocks and the two tags are then independent, so

```text
<L_n,L_m>=0.                                       (5.11)
```

Consequently the synchronized projected response is (2.6), while the
separated cross response (5.3) is exactly zero.  All functions are powers
of fixed payloads of one all-orders-mixing transformation.

This is not the actual R-425 adjacent exchange and not a graph
counterexample.  It is the exact noisy analogue of the R-749/R-759
synchronization firewall: one-`T` syntax, linearity and fixed rank do not
turn a collision-supported response into a separated response.

---

## 6. Anchor deletion and the residual do not change

Return to the R-758 notation.  Let `K` send a complete remote-arm function
to its conditional mean over the exact anchor.  On the anchor word sector
write the same orthogonal family `X_w=KF_w` and its flat `v`.

For any orthogonal projection `P` on the anchor space define

```text
Phi_N(A)=<v,Av>-N^(-1)sum_w<X_w,AX_w>.             (6.1)
```

Orthogonality gives

```text
Phi_N(I)=||v||_2^2-N^(-1)sum_w||X_w||_2^2=0.       (6.2)
```

### Proposition 6.1 (universal exact-anchor cancellation)

For every orthogonal projection `P`,

```text
Phi_N(I-P)=-Phi_N(P).                               (6.3)
```

In particular, for `P=P_lin`, the residual is the negative of (2.6).
The same identity holds when `P` is the conditional expectation associated
with a stochastic finite label.

#### Proof

Use `I=P+(I-P)` in the linear functional (6.1), then apply (6.2).  QED.

Physically the exact shared-anchor square has operator `K^*K`.  Its
decomposition is

```text
K^*K=K^*PK+K^*(I-P)K.                              (6.4)
```

The first term is the desired external noisy compression and the second is
the within-feature anchor residual.  Equation (6.3) says their deleted
responses cancel exactly.  Noise has not made the arms independent over
the two-dimensional linear regression space; they remain conditionally iid
over the entire finer anchor.

If one instead coarsens the law over a genuine stochastic label, the
operator `K^*PK` is Markov-compatible but belongs to the weighted
coarsened-label law, not the unweighted exact-anchor square.  This is the
same R-758 distinction with a soft label in place of a hard quantizer.

---

## 7. Proper faces and why common noise is not a full-top gain

Independence of the Bernoulli factor from the base gives, whenever all
terms are physically typed,

```text
<L_L,L_R>
 =<G_L,G_R>+epsilon^2<v_L,v_R>;                    (7.1)
```

the two mixed tag/base terms vanish.  There are only two possibilities.

1. On a disjoint legal endpoint, `G_L,G_R` are distinct Bernoulli time
   coordinates, so `<G_L,G_R>=0`.  The noise contributes no cross signal;
   (5.3) is governed by the still-unknown full-base term `<v_L,v_R>`.
2. If `<G_L,G_R>=tau^2`, the two occurrences use the same literal tag
   address.  This is the time-zero anchor collision.  Keeping it does not
   give the complete-injective endpoint, and after the exact shared anchor
   is deleted its two remote tag copies become independent.

In a Hoeffding expansion, a contribution supported only by the tag equality
is a lower/proper base face: it survives even when the two base arms are
independent.  It cannot witness the inherited top-order nonproduct
coefficient.  Removing proper faces removes exactly this artificial noise
baseline.  The remaining full-top part is (7.1)'s second term and has gained
no positivity.

This also explains why multiplying both physical arms by `L` is not a
repair.  The resulting raw square contains a product-law tag baseline, just
as the `v^2` compiler in R-763 contains a product-law self-contraction.
After centering/proper-face deletion, one is left with an uncontrolled
excess covariance and a growing whole-flat payload.

---

## 8. Comparison with the registered gates

### R-749 and R-750

Proposition 2.1 reproduces the positive grouped off-word response with a
rank-two feature and no quantizer.  It proves the two sidewise numerical
columns required by R-750, but not that the actual physical interleaved
kernel is their inner product in one common chart.  Proposition 5.1 shows
that the omitted datum is exactly `kappa_LR`.

Declaring both scalar output coordinates to be the same copy of `C` merely
multiplies two separate integrals.  It constructs the external grouped
rank-one kernel; it does not identify that product with one same-source
physical graph integral.  This is still `G_feat/G_cross-FER`, now in one
dimension.

### R-758 and R-762

The noisy reader does not alter the exact-anchor trilemma:

```text
one shared exact anchor -> common L, bare square, residual cancellation;
two deleted anchors      -> independent tag copies, unknown cross chart;
identify scalar feature coordinates externally
                         -> replace the unknown cross chart by 1.       (8.1)
```

Equation (5.4) is the one-dimensional version of R-762's matrix
`S=C_LC_R^*`.  Dimension one does not force `S=1`; a one-dimensional
contraction may be any scalar in the unit disk.

### R-767 and R-772Q

The hard-boundary and rare-atom problems disappear for `P_lin`, but only
because it is not Markov.  A genuine bounded stochastic label either loses
the response by Proposition 4.1 or saturates and returns to R-772Q.  A
common stochastic rule still produces branch-dependent events, and the
root reader still moves with the completed flat.

### R-775

On the grouped side `P_lin` has fixed rank, so R-775 gives uniformly for
every matching `S`

```text
M_N^(-1/2)sum_({u,w} in S)
 |<P_lin X_u,P_lin X_w>|=O(1/N).                   (8.2)
```

If the physical critical scalar were literally a matching restriction of
these same bounded one-arm feature columns, it would vanish as well.  A
positive critical matching therefore still forces either a loss of the
common chart/Bessel provenance or an order-one transport defect.  The
linear tag supplies no previsible selector and no uniform reader-last
control of that defect.

---

## 9. Exact handoff

The complete ledger is

```text
independent tag + current flat
 -> rank-two unital linear projection with constant grouped response;
                                                            PROVED

linear projection
 -> positivity / conditional expectation / Markov operator; FALSE

full conditional expectation onto noisy observation
 -> fixed rank;                                             FALSE

globally affine finite-state Markov channel
 -> constant flat retention;                                FALSE
                                               at most 1/N

nonlinear saturated stochastic channel
 -> universal boundary-null lower frame;                     PROVED R-772Q
 -> one common physical feature;                             FALSE

linear one-arm coefficients
 -> exact order-independent side ledgers;                    PROVED

identical side ledgers
 -> positive physical cross chart;                           FALSE
                                               +1/0/-1 stress

common tag in both physical arms
 -> legal disjoint endpoint;                                 FALSE
                                               repeated address

exact shared anchor
 -> removal of within-feature residual;                      FALSE
                                               cancellation (6.3)

noisy fixed-rank grouped feature
 -> stronger grouped matching firewall;                      PROVED
 -> release of physical matching transport defect;           NO ARROW
```

The shortest new sufficient input exposed by the calculation is:

> **`G_linear-cross-origin`.**  On cofinally many actual unweighted,
> pairwise-separated interleaved rows, before selecting the critical
> matching, sector and phase, the two physically typed linear readers admit
> one common response chart satisfying `Re kappa_LR>=c_0>0`; after deleting
> repeated tag addresses and every proper face, that lower bound is carried
> by the inherited full-top base term and remains in the bounded protected
> payload catalogue.

Under this hypothesis Proposition 5.1 gives a positive physical deleted
response, after which the registered effective-diagonal and release gates
may be applied.  But (7.1) shows that independent noise does not prove the
hypothesis: on legal tag addresses it simply exposes the original unknown
base cross response.

The noisy linear observation therefore sharpens the bottleneck but does not
bypass it.  No universal multiple-mixing theorem and no dynamical
counterexample is claimed.

---

## Frozen inputs

```text
r749_afs_hostile_memo.md
  abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8
r750_cross_fer_shortcut_audit.md
  da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559
r758_mark_extension.md
  294496f4185233e4479c99bb5f96982d6a2dc91d0e59ecb31f09e934143c2ecf
r762_stagewise_atom_feature_coupling.md
  e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77
r767_adaptive_quantizer_chronology_attack.md
  ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80
r772_universal_randomized_quantizer_attack.md
  25c2f445b7fdeb3cad9fa4e4923aa21c633a86e0395fb047e5d47544ce601c12
r775_grouped_matching_defect_attack.md
  98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8
```
