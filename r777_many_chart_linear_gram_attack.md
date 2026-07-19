# R-777: many-chart noisy Gram averaging and the sharp simplex firewall

## 0. Verdict

Using many simultaneous linear readers produces one genuine positive
averaging lemma, but the currently licensed all-anchor provenance does not
supply its multiplicity premise.

Let `g` be a real unit vector and let `h_1,...,h_M` be physically typed
response functions in one anchor Hilbert space such that

```text
<g,h_j>=rho,                 ||h_j||<=B.             (0.1)
```

Then

```text
max_(i!=j) Re<h_i,h_j>
 >=rho^2-(B^2-rho^2)/(M-1).                         (0.2)
```

The bound is sharp.  A regular-simplex residual family attains equality.
In particular:

```text
M rho^2>B^2
 -> at least one positive off-diagonal pair;         (0.3)

M rho^2<=B^2
 -> PSD, permutation symmetry and (0.1) allow
    every off-diagonal pair to be exactly zero.      (0.4)
```

Thus arbitrarily many **distinct physical mixed-anchor charts** with the
same inherited response component would salvage the rank-two idea.  For a
fixed nonzero `rho`, one could choose one finite `M>B^2/rho^2`, place all
pair tests in the catalogue before taking the graph row, and then select a
positive pair.

That premise is not presently available.

R-724 gives, in one licensed ordered all-anchor grid,

```text
M_(ab)=<h_a,h_b>
      =rho^2+<v_a,v_b>,        h_a=rho g+v_a.        (0.5)
```

Its indices are the fixed rerooted roles of the least-failure joining.
Conditional independence is over the full anchor, and the rerooted kernels
may differ.  It neither makes the residuals positive-correlated nor creates
arbitrarily many mixed-anchor response functions.  The simplex in (0.4)
is exactly compatible with (0.5), even with finite exchangeability and a
full-state conditional-star realization.

Infinite conditional replicas do give nonnegative squares, but only for
repetitions of the **same** kernel over the same full anchor.  Their two-arm
marginal is the already known same-anchor R-425 square.  It does not identify
the physically interleaved mixed charts, and three or more complete replicas
do not have all proper individual-role faces product: a proper face may
retain two complete dependent arms.

For noisy readers

```text
L_j=G_j+epsilon h_j,                                (0.6)
```

independent legal Bernoulli/Gaussian tags satisfy

```text
<L_i,L_j>=epsilon^2<h_i,h_j>       (i!=j).          (0.7)
```

They add only diagonal energy and cannot improve (0.2).  Reusing one tag
would add a positive common Gram component, but that is the repeated anchor
address/proper tag face excluded in R-776.  A literal Bernoulli one-`T`
stress has arbitrarily many pairwise-separated noisy readers with identical
one-arm rank-two lower frames and Gram matrix exactly diagonal.

Neither Welch bounds nor PSD repair the loss.  Welch controls absolute
correlations under a finite-dimensional rank hypothesis, not their real
sign or their full-top provenance; the regular simplex saturates the
classical bound with negative residual correlations.  In the actual anchor
`L2` space no useful finite dimension is registered.

There are two clean sufficient reopen inputs.

1. `G_many-anchor-response`: construct one fixed finite
   `M>B^2/rho^2` family satisfying (0.1), with every pair represented on one
   previsible legal disjoint full-top row.  To feed R-776, each `h_j` must
   additionally be the actual current flat/response direction of a licensed
   orthogonal word packet, not merely an abstract R-724 conditional mean.
   Then (0.2), R-776's linear cross formula and finite selection give a
   positive physical pair.
2. `G_one-anchor-response-purity`: on one R-724 role prove the approximate
   diagonal equality

   ```text
   ||h_i-rho g||<=eta,
   eta sqrt(B^2-rho^2)<rho^2.                       (0.8)
   ```

   Then every mixed-anchor partner `j` obeys
   `<h_i,h_j>>0`.  Exact equality is R-724 response purity and makes the
   whole row equal `rho^2`.

The first is a multiplicity/origin lemma; the second is a response-purity
lemma.  Neither follows from PSD, finite exchangeability, conditional
replica syntax, noisy tags or the current all-anchor grid.

No proof or counterexample for universal multiple mixing is obtained.

---

## 1. Exact many-response averaging

Work in a real Hilbert space `H`.  The complex Hermitian version follows by
taking real parts, but R-724 itself is registered only for real signs.
Assume (0.1) and write the orthogonal decomposition

```text
h_j=rho g+v_j,                 v_j perpendicular g. (1.1)
```

Then

```text
||v_j||^2=||h_j||^2-rho^2<=B^2-rho^2.              (1.2)
```

### Proposition 1.1 (sharp common-component pair bound)

For `M>=2`,

```text
max_(i!=j) Re<h_i,h_j>
 >=rho^2-(B^2-rho^2)/(M-1).                        (1.3)
```

Consequently, if `M rho^2>B^2`, some off-diagonal pair has strictly
positive real inner product.  If

```text
M-1>=2(B^2-rho^2)/rho^2,                           (1.4)
```

some pair has inner product at least `rho^2/2`.

#### Proof

The residual Gram is positive semidefinite, so

```text
0<=||sum_j v_j||^2
 =sum_j||v_j||^2+sum_(i!=j)Re<v_i,v_j>.             (1.5)
```

Using (1.2),

```text
sum_(i!=j)Re<v_i,v_j>
 >=-M(B^2-rho^2).                                  (1.6)
```

There are `M(M-1)` ordered off-diagonal pairs.  At least one therefore
satisfies

```text
Re<v_i,v_j>>=-(B^2-rho^2)/(M-1).                   (1.7)
```

Add the common component `rho^2`.  The two consequences are immediate.
QED.

The proof uses only the finite Gram displayed before the pair is chosen.
It needs neither a compactness limit nor an exchange of two weak limits.
Its physical use nevertheless requires every entry in that Gram to have
the same-row provenance asserted in the hypothesis; an algebraic family of
response vectors is not enough.

There is a further typing condition when this lemma is combined with R-776.
R-776's exact rank-two word formula assumes that the vector added to the tag
is the current word flat

```text
h_j=N^(-1/2)sum_w X_(j,w),                          (1.10)
```

with the declared sidewise word Gram.  R-724 calls its vectors `h_a`, but
they are conditional response functions obtained after rerooting.  The
shared letter does not identify these two types.  A physical application
must either prove (1.10) for the R-724 response directions or supply the
corresponding response-weighted word coefficients separately.

### 1.1 Independent noise can only attenuate the conclusion

Let `G_1,...,G_M` be mutually orthogonal centered tag functions of squared
norm `tau^2`, orthogonal to every `h_j`, and put (0.6).  These orthogonality
relations are exact for disjoint coordinates of a Bernoulli product factor.
Then

```text
||L_j||^2=tau^2+epsilon^2||h_j||^2,
<L_i,L_j>=epsilon^2<h_i,h_j>       (i!=j).          (1.8)
```

Thus Proposition 1.1 gives

```text
max_(i!=j)Re<L_i,L_j>
 >=epsilon^2[rho^2-(B^2-rho^2)/(M-1)].             (1.9)
```

The tag enlarges every diagonal norm but leaves every off-diagonal signal
unchanged apart from the fixed factor `epsilon^2`.  After normalizing the
readers it makes the lower bound smaller.

If instead `G_i=G_j=G`, (1.8) gains `tau^2`.  On a one-`T` graph this means
the two readers use the same literal tag time.  It is the repeated anchor
address, not an off-diagonal legal tag contribution.  Deleting the exact
anchor makes the remote tag coordinates independent, exactly as in R-776.

---

## 2. The regular simplex makes the estimate sharp

Let `e_1,...,e_M` be the vertices of a centered regular simplex, normalized
by

```text
<e_i,e_i>=1,
<e_i,e_j>=-1/(M-1)             (i!=j),
sum_i e_i=0.                                        (2.1)
```

Take `e_i perpendicular g` and set

```text
v_i=sqrt(B^2-rho^2)e_i,
h_i=rho g+v_i.                                     (2.2)
```

Then

```text
||h_i||^2=B^2,
<g,h_i>=rho,
<h_i,h_j>
 =rho^2-(B^2-rho^2)/(M-1)       (i!=j).            (2.3)
```

This proves sharpness of Proposition 1.1.

### Corollary 2.1 (sharp zero-cross firewall)

If `M rho^2<=B^2`, there are vectors satisfying (0.1) with

```text
<h_i,h_j>=0                         for every i!=j. (2.4)
```

#### Proof

Use a simplex residual of squared norm `(M-1)rho^2`, leaving unused norm
capacity `B^2-Mrho^2`.  Equivalently, in `R^M` take

```text
g=M^(-1/2)(1,...,1),
h_i=sqrt(M)rho delta_i.                            (2.5)
```

Then `<g,h_i>=rho`, `||h_i||^2=M rho^2<=B^2`, and the `h_i` are mutually
orthogonal.  QED.

The Gram in (2.4) is `M rho^2 I_M`.  It is positive semidefinite, invariant
under every permutation of the chart names, and has no nonzero
off-diagonal entry for a phase choice to recover.  It therefore defeats
PSD, finite exchangeability, averaging and post hoc polarization at once.

For `M rho^2<B^2`, one may also use the full-norm simplex (2.2); then every
off-diagonal value in (2.3) is negative.  The zero construction (2.5) is
the stronger stress because even an allowed sign/phase change cannot make a
selected pair nonzero.

### 2.1 A bounded conditional-star realization

The Hilbert stress can be realized with the same full-state conditional
independence syntax used to audit R-724.  Let `g,Z_1,...,Z_M` be independent
fair signs and put

```text
Zbar=M^(-1)sum_j Z_j,
v_i=sqrt(M)|rho|(Z_i-Zbar),
h_i=rho g+v_i.                                     (2.6)
```

Then

```text
<g,h_i>=rho,
<v_i,v_j>=-rho^2                  (i!=j),
||v_i||^2=(M-1)rho^2,
<h_i,h_j>=0                       (i!=j).           (2.7)
```

For sufficiently small nonzero `rho`, for instance

```text
|rho|[1+2sqrt(M)]<=1,                              (2.8)
```

all `|h_i|<=1`.  Given the full latent state, let the `i`th remote two-sign
arm have conditional law

```text
kappa_x^[i](y_1,y_2)
 =1/4[1+h_i(x)y_1y_2].                             (2.9)
```

Every one-coordinate remote marginal is fair, its complete parity has
conditional mean `h_i`, and any two chosen arms are independent over the
full state.  Their complete crossing is exactly `<h_i,h_j>=0`.

The law is invariant under simultaneous permutation of the `Z_i` and arm
labels.  Thus finite exchangeability plus full-state conditional
independence still permits the sharp zero-cross pattern.

This is a finite probability-law stress, not a separated graph cluster of
the Bernoulli shift and not a multiple-mixing counterexample.  Its role is
to show that the soft probabilistic premises do not imply response purity.

---

## 3. What R-724 supplies, and what it does not

For the registered three-role sign joining, R-724 defines the rerooted
conditional responses

```text
h_a(x)=E[product_(k!=a)g(x_k)|x_a=x],              (3.1)
```

and proves on one ordered all-anchor grid

```text
M_(ab)=<h_a,h_b>,
h_a=rho g+v_a,
M-rho^2J=Gram(v_0,v_1,v_2)>=0.                    (3.2)
```

This is exactly the setting of Proposition 1.1 with `M=3` and `B<=1`.
The only unconditional lower bound is

```text
max_(a!=b)M_(ab)>=rho^2-(1-rho^2)/2.               (3.3)
```

It is positive only when `3rho^2>1`.  A least-failure coefficient has no
registered universal lower bound of that size.  For every
`rho^2<=1/3`, Corollary 2.1 gives a PSD residual ledger with all six mixed
entries zero and positive diagonal entries `3rho^2`.

R-724's same-anchor diagonal has

```text
M_(aa)=||h_a||^2>=rho^2.                            (3.4)
```

But the off-diagonal cells use two generally different rerooted kernels.
Conditional independence over the full anchor computes their product as
`h_a(x)h_b(x)`; it does not replace that product by `h_a(x)^2` or by
`rho^2`.

Nor does R-724 identify `h_a` with an R-776 orthogonal word flat.  It gives
the common-component Gram needed for Proposition 1.1, but an additional
word-packet/feature identification is required before (5.3) of R-776 may be
invoked.  This is another part of the physical chart provenance, not a
consequence of the scalar Gram formula.

The calculation formally extends to whatever finite role set is already
licensed by the least-failure joining.  It does not authorize adding
arbitrarily many new rerooted roles.  The role count is fixed before the
response size `rho` is known to satisfy any inequality like (0.3), and
adding auxiliary tag tracks creates features, not new base rerootings.

### 3.1 The exact response-purity propagation

R-724 also proves the strongest useful diagonal equality:

```text
M_(aa)=rho^2
 iff v_a=0
 iff h_a=rho g.                                    (3.5)
```

If (3.5) holds, then for every other role `b`,

```text
M_(ab)=rho^2.                                      (3.6)
```

This is not a consequence of PSD; it is the missing response-purity input.
There is a stable approximate form.

### Proposition 3.1 (one approximately pure anchor)

Suppose `||h_b||<=B` for every `b`, and for one role `a`,

```text
||h_a-rho g||=||v_a||<=eta.                        (3.7)
```

Then for every `b!=a`,

```text
Re<h_a,h_b>
 >=rho^2-eta sqrt(B^2-rho^2).                      (3.8)
```

In particular it is positive under (0.8).

#### Proof

By (1.1),

```text
<h_a,h_b>=rho^2+<v_a,v_b>.                         (3.9)
```

Cauchy--Schwarz and (1.2) give

```text
Re<v_a,v_b>>=-||v_a||||v_b||
             >=-eta sqrt(B^2-rho^2).              (3.10)
```

QED.

The diagonal excess `M_(aa)-rho^2=||v_a||^2` measures exactly the purity
error needed in this proposition.  No noisy-feature or replica argument
currently makes that excess small.

---

## 4. Conditional replicas: the positive theorem has the wrong chart

There is a valid positive statement which must not be conflated with the
mixed-anchor Gram.

Let a complete arm `Y` have conditional law `kappa_Theta` over a full
anchor `Theta`, and let `Y_1,Y_2,...` be iid conditional on `Theta`.  For a
bounded complete-arm payload `F`, put

```text
H(Theta)=E[F(Y)|Theta].                             (4.1)
```

Then for `i!=j`,

```text
E[F(Y_i)F(Y_j)]=E[H(Theta)^2]=||H||_2^2>=0.        (4.2)
```

If a unit anchor sign satisfies `<g,H>=rho`, then

```text
E[F(Y_i)F(Y_j)]>=rho^2.                            (4.3)
```

This is the same-kernel R-425 conditional square.  It is already the
diagonal `a=b` case of R-724.  For mixed anchors the responses are
`H_a,H_b`, and (4.2) becomes `<H_a,H_b>`, returning to (3.2).

### 4.1 Why infinite exchangeability appears stronger

Suppose, abstractly, residual response functions `v_j` had an exchangeable
Gram with diagonal `d` and common off-diagonal `c`, consistently for every
`M`.  PSD gives eigenvalues

```text
d-c,                 d+(M-1)c.                    (4.4)
```

Consistency for unbounded `M` forces `c>=0`.  Hence an infinitely
extendible exchangeable response family with the common component
`rho g` would have

```text
<h_i,h_j>=rho^2+c>=rho^2.                          (4.5)
```

The finite simplex fails infinite extendibility for exactly this reason.

But the available exchangeability is exchangeability of remote arms with
one fixed kernel, not exchangeability of all rerooted response functions in
one common physical chart.  R-758 already separates these notions.  An
edge-marked or arm-replica array does not manufacture one fixed mixed-anchor
feature through every graph history.

Moreover, for three or more complete conditional replicas, a proper subset
of all individual physical roles may retain two complete arms and omit a
role only from a third.  Those two complete arms still have the nonproduct
relative-square law (4.2).  Therefore the full many-replica law is not a
new least-failure proper-product joining.  Selecting any two replicas merely
returns the already known same-anchor square.

Thus the implication

```text
conditional replica exchangeability
 -> infinitely exchangeable mixed physical response charts             (4.6)
```

is false as a provenance step.

---

## 5. PSD, simplex/Welch bounds and averaging

### 5.1 PSD alone

For any Gram matrix `K`, PSD gives

```text
|K_(ij)|^2<=K_(ii)K_(jj).                           (5.1)
```

This is an upper bound.  It gives no positive lower bound on an
off-diagonal entry.  The diagonal matrix in Corollary 2.1 is the sharp
counterexample even after the common response component (0.1) is imposed.

### 5.2 Finite exchangeability

An exchangeable real Gram with diagonal `d` and off-diagonal `c` is PSD
exactly when

```text
d-c>=0,
d+(M-1)c>=0.                                      (5.2)
```

Thus finite exchangeability permits

```text
-d/(M-1)<=c<=d.                                   (5.3)
```

It does not force `c>0`.  The regular simplex is the lower endpoint; the
orthogonal zero-cross construction is the middle value.

### 5.3 Welch does not give the needed sign or provenance

For `M` unit vectors spanning dimension at most `D<M`, the Welch inequality
forces a lower bound on an average of

```text
|<u_i,u_j>|^2.                                     (5.4)
```

It does not force a positive real part.  The `D`-dimensional regular
simplex with `M=D+1` has every off-diagonal inner product `-1/D` and
saturates the familiar coherence scale.  More importantly, the physical
anchor response space is an unrestricted `L2` space; no depth-uniform
finite `D` is registered.  Applying Welch to the rank-two **output
coordinate** of each separate reader would again identify their unknown
cross charts by hand.

If finite polarization permits changing the phase of a selected nonzero
coefficient, (5.4) can remove a sign.  It still cannot help against the
exact zero pattern (2.4), and it does not prove that the selected coefficient
is a full-top same-row graph term.

### 5.4 Averaging is useful only after physical typing

Proposition 1.1 is stronger and more relevant than a Welch estimate because
it uses the inherited common response `rho g`.  Its selector causes no
finite combinatorial problem if the premise is supplied as follows:

1. choose `M` from the already fixed nonzero `rho` and bound `B`;
2. construct one law carrying all `M(M-1)/2` mixed entries;
3. put every pair test in the determining catalogue;
4. take the legal graph diagonal; and
5. select a pair attaining (1.3).

Here `M` is fixed before the graph row, so ordinary finite diagonalization
is enough.  What is missing is Step 2 with distinct full-top mixed charts.

If instead the chart family or its matching is generated only after a
later physical response array has been exposed, the selector becomes the
R-775 adaptive matching problem.  Fixed-test convergence does not control
a growing post-selected catalogue.  The averaging inequality itself does
not move the selector to an earlier sigma-field.

---

## 6. A literal one-`T` independent-chart stress

Let one fair Bernoulli shift carry two fixed coordinate payloads `q` and
`G`.  For a finite word-offset set

```text
S_N={s_1,...,s_N} subset Z                         (6.1)
```

and a block start `t_j`, put

```text
X_(w,j)=U^(t_j+s_w)q,
v_j=N^(-1/2)sum_w X_(w,j),
L_j=U^(t_j)G+epsilon v_j.                          (6.2)
```

Choose `t_1,...,t_M` so the translated sets `t_j+S_N` are pairwise disjoint
and the tag times `t_j` are distinct from every word coordinate.  Then all
coordinates used by different `j` are independent and

```text
<L_i,L_j>=0                        (i!=j),
||L_j||^2=1+epsilon^2.                             (6.3)
```

Within each packet, the words are orthonormal and R-776 Proposition 2.1
gives the identical rank-two grouped deleted response

```text
epsilon^2/(1+epsilon^2)(1-1/N)>0.                  (6.4)
```

The joint law of the `M` packets is iid and hence finitely and infinitely
exchangeable.  Its reader Gram is PSD and exactly diagonal.  All block
starts may be chosen arbitrarily far apart, so this is literal pairwise-
separated one-`T` syntax with independent legal tags.

The ambient Bernoulli shift mixes of all orders, so the construction is not
a bad off-diagonal cluster and not a counterexample.  It proves the sharp
soft failure

```text
independent legal tags
+ identical one-arm rank-two lower frames
+ PSD and exchangeability of the packet law
 -> one positive off-diagonal physical reader pair;             FALSE.
                                                               (6.5)
```

The stress lacks the common inherited projection `<g,h_j>=rho`.  That is
not a defect in the audit: it is precisely the extra R-724 response
provenance which must be carried simultaneously through all proposed
charts.  Proposition 1.1 records what would follow if it were supplied.

---

## 7. Repeated addresses, proper faces and full-top provenance

There are three superficially similar sources of a positive common Gram
component.

1. **Common auxiliary tag.**  Reusing `G` gives `tau^2J`.  It is a literal
   repeated tag address and survives with independent base arms.  Hence it
   is a collision/proper-base-face contribution, not inherited full-top
   response.
2. **Same full anchor and same kernel.**  Conditional replicas give the
   square `||H||^2`.  This is a valid R-425 same-anchor square, but retaining
   the exact anchor also retains the R-758 residual; it is not the mixed
   interleaved chart whose cross scalar R-776 left open.
3. **R-724 common inherited component.**  Every rerooted response has
   projection `rho g`, so the formal baseline is `rho^2J`.  This component
   has the correct base origin, but the physically licensed value also
   contains the residual Gram `<v_a,v_b>`, which can cancel it exactly.

Only the third source is relevant to the proposed salvage, and only after
the whole pair is known to lie in the declared full-top, disjoint-address
catalogue.  Neither dropping residuals nor replacing mixed kernels by one
same-kernel replica is a proper-face operation; both change the physical
law.

For noisy readers with independent tag times, all auxiliary tag-only terms
vanish on an off-diagonal pair.  Thus any positive pair obtained from
Proposition 1.1 would automatically be carried by the base response Gram.
What remains to be proved is that the pair itself is one of the actual
interleaved full-top coefficients before collision and Hoeffding deletion.

---

## 8. Minimal sufficient lemmas

### `G_many-anchor-response`

Let `rho!=0` be the frozen inherited real-sign coefficient and let `B` be a
uniform response norm bound.  There is one fixed integer

```text
M>B^2/rho^2                                         (8.1)
```

and one licensed ordered graph construction carrying response functions
`h_1,...,h_M` such that:

1. all functions live in one physically identified anchor Hilbert space;
2. `<g,h_j>=rho` and `||h_j||<=B` for every `j`, and `h_j` is the actual
   current flat of a licensed orthogonal word packet (or carries the exact
   response-weighted word coefficients required by R-776);
3. every pair `<h_i,h_j>` is the exact coefficient of one previsible,
   unweighted, disjoint-address, full-top physical chart on the same row;
4. all auxiliary tags are at independent legal times;
5. the finite pair catalogue is frozen before the graph diagonal and before
   any critical matching/sector/phase selection.

Then Proposition 1.1 supplies a positive pair.  Equation (0.7) transfers it
to the noisy readers, and R-776 Proposition 5.1 turns it into a positive
rank-two physical deleted response.  Later diagonal/release gates remain
separate.  Without clause 2's word-packet typing, the conclusion is only a
positive R-724 response Gram entry, not a rank-two R-776 endpoint.

### `G_one-anchor-response-purity`

Alternatively, retain the actual R-724 fixed role set and prove for one
role the approximate equality

```text
M_(aa)-rho^2=||h_a-rho g||^2<=eta^2,
eta sqrt(B^2-rho^2)<rho^2.                         (8.2)
```

Proposition 3.1 makes every mixed entry in that row positive.  Exact
response purity `M_(aa)=rho^2` gives the registered equality
`M_(ab)=rho^2` for the whole row.

The first lemma asks for enough genuinely distinct response charts; the
second asks for one nearly one-dimensional conditional response.  They are
strictly origin-sensitive.  PSD, finite exchangeability, all-anchor
conditional independence, independent noise, simplex/Welch estimates and
same-kernel replica exchangeability prove neither.

---

## 9. Final ledger

```text
M common-component response functions with norm <=B
 -> pair bound (0.2);                                      PROVED, SHARP

M rho^2>B^2
 -> one positive off-diagonal response pair;               PROVED

M rho^2<=B^2
 -> PSD/exchangeable zero-cross family;                     AVAILABLE
                                                   regular simplex

independent legal tags
 -> positive off-diagonal help;                             FALSE
                                                   diagonal only

one common tag
 -> legal disjoint full-top help;                           FALSE
                                                   repeated address/face

full-state conditional independence with different kernels
 -> Gram entries <h_i,h_j>;                                 PROVED R-724
 -> nonnegative mixed entries;                              FALSE

same-kernel conditional replicas
 -> positive square ||h||^2;                                PROVED
 -> mixed interleaved chart provenance;                     FALSE

finite exchangeability / PSD
 -> positive off-diagonal entry;                            FALSE

infinite exchangeable residual response embedding
 -> off-diagonal residual >=0;                              PROVED
 -> available for physical rerooted charts;                 NOT GIVEN

Welch/coherence lower bound
 -> positive real full-top graph coefficient;               NO ARROW

R-724 exact diagonal equality
 -> response-pure row M_(ab)=rho^2;                          PROVED

G_many-anchor-response or G_one-anchor-response-purity
 -> positive noisy physical pair;                            PROVED
                                                   conditionally
```

The many-chart idea therefore exposes a real quantitative opportunity, not
a closure: enough properly originated charts would beat every simplex
cancellation.  The current hierarchy supplies neither that multiplicity nor
one-anchor response purity.  No universal multiple-mixing theorem and no
dynamical counterexample is claimed.

---

## Frozen inputs

```text
all_anchor_sum_grid_provenance_r724.md
  4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c
audit_r724_all_anchor_sum_grid_provenance.md
  64e47b6be01c0405a577a71757f279402ab7654009c684032a51d00eb7d411bb
r749_afs_hostile_memo.md
  abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8
r750_cross_fer_shortcut_audit.md
  da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559
r758_mark_extension.md
  294496f4185233e4479c99bb5f96982d6a2dc91d0e59ecb31f09e934143c2ecf
r762_stagewise_atom_feature_coupling.md
  e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77
r776_linear_noise_feature_attack.md
  8f9acdef16cced18db3e1f6541dc428912c5d1d1a924a72aa6bbff5332c7c8bf
```
