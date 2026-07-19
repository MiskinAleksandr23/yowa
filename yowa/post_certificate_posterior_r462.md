# R-462: posterior hardening after a frozen return certificate

## 0. Question and exact answer

Let `r=s+1>=3`, normalize a least-order bad row as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)|->infinity,                  (0.1)
```

and suppose the graph laws converge to a proper-product joining

```text
lambda(dx,dy)=mu(dx)kappa_x(dy).                      (0.2)
```

Assume first that this joining has a finite hard quotient: for a finite
alphabet `A` there are

```text
Z=d(X) in A,                 H:X^s->A                 (0.3)
```

such that

```text
H(Y)=d(X)                         lambda-a.s.          (0.4)
```

The question is whether one may first inspect a finite Latin or Bezout
return certificate for one physical row, then choose a sufficiently large
conditional-arm posterior so that its error beats the now known
certificate load.

The exact answer separates a positive observation theorem from a negative
rule-error theorem.

1. **All posterior observation errors can be chosen after the
   certificate.**  For any frozen finite set `V` of secret sites and any
   `delta>0`, one may choose, in the legal order

   ```text
   finite decoder partition L, then arm number K,
   then physical row indices M,                            (0.5)
   ```

   so that every `Z o T^v`, `v in V`, is decoded with total error below
   `delta`.  Every added remote cell is a power of the same `T`; the added
   cells are pairwise separated from each other and from the frozen finite
   certificate support.  Only finitely many ordered row limits are used,
   so no mixing order above the least failed order is assumed.

2. **This does not reduce the error of the frozen local rule.**  If the
   certificate uses `C_m` occurrences of a physical row predicate whose
   failure probability is `epsilon_m`, posterior arms resample observations
   of the common secret conditional on the source.  They do not resample
   the source event on which that physical predicate fails.  After all
   posterior errors have been made `o(1)`, the exact endpoint ledger is

   ```text
   P(Z_(u_m)!=Z_(v_m))<=C_m epsilon_m+o(1).            (0.6)
   ```

   Thus the posterior-after-certificate order removes every auxiliary
   observation term but leaves the same `C_m epsilon_m` floor.

3. **Refining the product decoder after freezing the row does not repair
   that floor.**  The remote graph law at a fixed row is singular to
   `mu^s`.  For every fixed row and every `eta>0`, there are finite
   rectangular decoders which differ on less than `eta` of the product
   base and on more than `1-eta` of that graph carrier.  Product-space
   approximation controls a row only when the approximation is fixed
   before the row index tends to infinity.

4. **Fresh conditional arms have the wrong shapes for the frozen
   certificate.**  A same-anchor conditional replica must use a later row
   `p(n)`, not another copy of the fixed row `p(m)`.  An XOR certificate
   `1+u^D=A p(m)` is not a certificate for `p(n)`; a Latin state return for
   the span and update of `p(m)` is not a return for the update of `p(n)`.
   Globally oriented-Sidon row families make this mismatch literal: no
   later translated row shares two sites with the frozen translated row.

The only cases in which the reversed choice succeeds are cases with an
additional origin identity: a bounded certificate already stable under
all later row replacements, an exact physical local rule, or genuinely
condition-independent replicas of the *same* physical rule.  None is
supplied by an arbitrary separated off-diagonal sequence.

The same conclusions hold for a general standard hard factor after taking
one nontrivial finite measurable quotient.  Observation hardening therefore
is not the missing hard-sector bridge; the missing datum is stability of a
return certificate under the new physical shapes, or a product-base return
as isolated in R-455.

---

## 1. Finite multi-anchor conditional stars after a frozen certificate

For a bounded rectangle function `h` on `X^s`, write

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x),
Qh(x)=int h(y)kappa_x(dy).                            (1.1)
```

Graph convergence means `Q_mh->Qh` weakly against fixed bounded anchor
tests when `h` is a finite linear combination of product rectangles.  A
countable determining rectangle algebra is enough to construct every
joining below.  No assertion is made for an arbitrary `L-infinity(mu^s)`
representative on the singular finite graph carriers.

Let `V subset Z` be finite.  It represents all secret sites appearing in
a return certificate which has already been frozen.  For `K>=1`, define
the multi-anchor star law

```text
Lambda_(V,K)(dx,(dy^(v,a))_(v in V,a<=K))
 =mu(dx) product_(v in V) product_(a=1)^K
      kappa_(T^v x)(dy^(v,a)).                       (1.2)
```

### Proposition 1.1 (same-T physical realization after freezing `V,K`)

For every fixed finite `V` and `K`, `Lambda_(V,K)` is an ordinary ordered
limit, on a countable determining rectangle algebra, of powers of the same
`T`.  More precisely, there are row indices

```text
n_(v,a)(M),              v in V, 1<=a<=K,            (1.3)
```

such that the added physical cell times

```text
tau_(v,a,i)(M)=v+p_i(n_(v,a)(M)),
v in V, 1<=a<=K, 1<=i<=s,                            (1.4)
```

satisfy

```text
min |tau_(v,a,i)(M)-tau_(w,b,j)(M)|->infinity        (1.5)
```

over distinct added cells, and

```text
min_(tau added, q in B)|tau-q|->infinity             (1.6)
```

for every frozen finite set of base/certificate times `B`.  The joint law
of `x` and the orbit cells in (1.4) converges to (1.2).

The anchors in `V` themselves may have fixed mutual gaps; (1.5) concerns
the newly added conditional-arm cells.  Every new cell also escapes its
own anchor because `|p_i(n)|->infinity`.

#### Proof

Order the finite pairs `(v,a)`.  For tests from the fixed rectangle
algebra, successively send their row indices to infinity in that order.  At
the step for `(v,a)`, all previous factors are one fixed bounded function
of `x`, while

```text
Q_nh(T^v x)->Qh(T^v x)                                (1.7)
```

weakly against fixed anchor tests.  Iteration gives (1.2), exactly as in
the fixed-anchor star construction of R-452.

Use a countable determining algebra and take one diagonal through these
finitely many ordered limits.  When choosing a new index, impose in
addition internal row separation greater than `M`, and separation greater
than `M` from the finite collection of cells already chosen and from `B`.
This is possible because every `|p_i(n)|` and every internal difference
escape.  The resulting ordinary diagonal proves (1.4)--(1.6) and the law
convergence.  QED.

No higher-order mixing theorem is used here.  The input is the already
extracted one-row graph limit, used only finitely many times with fixed
tests.

---

## 2. Posterior observation can beat any frozen finite load

Choose finite-valued rectangular decoders `h_L:X^s->A` such that

```text
alpha_L
 :=P_(lambda)(h_L(Y)!=d(X))
  =P_(mu^s)(h_L(Y)!=H(Y))->0.                         (2.1)
```

Such decoders are obtained by conditional expectations or simple-function
approximation to each fiber `H^{-1}(a)`, followed by a measurable
tie-breaking rule.

Put

```text
e_L(x)=kappa_x{y:h_L(y)!=d(x)}.                       (2.2)
```

Then

```text
int e_Ldmu=alpha_L.                                  (2.3)
```

For `K` conditionally iid arms at one anchor, let
`D_(L,K)` be the plurality value among
`h_L(Y^1),...,h_L(Y^K)`, with a fixed tie-breaking rule.

### Proposition 2.1 (finite hard-secret posterior bound)

For every `L,K`,

```text
P_(Lambda_({0},K))(D_(L,K)!=d(X))
 <=4alpha_L+exp(-K/8).                                (2.4)
```

The same estimate holds at every translated anchor `v`.

#### Proof

The set `{x:e_L(x)>1/4}` has measure at most `4alpha_L` by Markov's
inequality.  Outside it, each arm is wrong with conditional probability at
most `1/4`.  If strictly more than half of the arms are correct, the
plurality output is correct, irrespective of how the erroneous values are
split among the other symbols.  Conditional Hoeffding gives

```text
P(number of errors>=K/2|x)<=exp(-K/8).                (2.5)
```

Integrate and add the exceptional anchor set.  Translation invariance and
autonomy replace `x` by `T^v x` without changing either integral.  QED.

### Corollary 2.2 (the legal after-certificate choice order)

Let `V` be frozen and finite, and let `delta>0`.  One can choose `L`, then
`K`, then the physical diagonal parameter `M`, so that posterior estimates
`D_v` built from the cells (1.4) satisfy

```text
P(exists v in V:D_v!=d(T^v x))<delta.                 (2.6)
```

#### Proof

First choose `L` with

```text
4|V|alpha_L<delta/3.                                  (2.7)
```

Then choose `K` with

```text
|V|exp(-K/8)<delta/3.                                 (2.8)
```

For these fixed finite choices, Proposition 1.1 gives convergence of every
finite atom event defining all plurality outputs.  Choose `M` so that the
physical joint error differs from its star-law value by less than
`delta/3`.  A union bound proves (2.6).  QED.

Thus, after a certificate and all of its secret sites are known, the
posterior observation term can be made smaller than the reciprocal of its
load, its number of vertices, or any other fixed finite parameter.  The
failure of the route cannot be attributed to the statistical observation
rate.

---

## 3. The frozen rule error is not resampled

Let a finite certificate at stage `m` use local predicates

```text
R_(m,t_j)(z)=1,                1<=j<=C_m,             (3.1)
```

on a stationary name.  Assume the pointwise implication

```text
R_(m,t_j)(z)=1 for every j
       => z_(u_m)=z_(v_m)                              (3.2)
```

and put

```text
epsilon_m=P(R_(m,0)(Z)=0).                            (3.3)
```

Stationarity makes every translated predicate have the same error.

Suppose the certificate is evaluated using posterior observations at a
finite vertex set `V_m` containing all sites it reads.  Let `E_obs` be the
event that at least one observed symbol differs from the true `Z` symbol.

### Theorem 3.1 (two-error ledger after a frozen certificate)

One always has

```text
P(Z_(u_m)!=Z_(v_m))
 <=C_m epsilon_m+P(E_obs).                            (3.4)
```

Using Corollary 2.2 after the certificate is frozen can make
`P(E_obs)` arbitrarily small, but it does not change `epsilon_m`.

#### Proof

If every true local predicate in (3.1) holds, (3.2) gives endpoint
equality directly.  Hence endpoint inequality implies that some true
predicate fails.  If instead a physical implementation reasons with
posterior symbols, the reasoning can disagree with this true-name
implication only on `E_obs`.  Therefore

```text
{Z_(u_m)!=Z_(v_m)}
 subset E_obs union union_(j<=C_m){R_(m,t_j)(Z)=0}.   (3.5)
```

Take probabilities and use stationarity.  QED.

Conditionally iid arms resample their observation noise given the source
`x`.  The event `{R_(m,t)(Z)=0}` is already a function of that same source
name and is shared by every arm.  Majority voting cannot reduce the
probability of a shared event.

If `|u_m-v_m|->infinity` and the finite secret has distribution `(p_a)`,
twofold mixing and (3.4), after choosing posterior error `o(1)`, give

```text
1-sum_a p_a^2
 <=liminf_m C_m epsilon_m.                            (3.6)
```

This is exactly the R-455 certificate inequality.  The reversed posterior
choice proves that no additional observation loss is hidden in it; it does
not improve its right side.

### 3.1 If the physical rule is exact

If `epsilon_m=0` and the certificate has an escaping endpoint gap, (3.4)
and Corollary 2.2 do give a contradiction.  In fact the posterior is then
unnecessary: the true-name certificate already forces endpoint equality.
The difficult case is an asymptotically exact moving rule
`epsilon_m->0` whose certificate load is selected by the same row and may
grow faster than `1/epsilon_m`.

---

## 4. Singular graph representatives cannot be refined after the row

The previous section treated the local rule error as an honest physical
quantity.  There is a separate representative issue when the hard decoder
`H` is known only as a `mu^s`-class.

Fix one row index `m` and let

```text
gamma_m=(T^(p_1(m)),...,T^(p_s(m)))_*mu             (4.1)
```

be its remote graph law.  In every nontrivial mixing probability system
`mu` is nonatomic.  Since `s>=2`, the first two remote coordinates in
`gamma_m` lie on the graph of the invertible map
`T^(p_2(m)-p_1(m))`, a `mu^2`-null set.  Hence

```text
gamma_m perpendicular mu^s.                          (4.2)
```

For a finite rectangular approximation `h_L` from Section 2, the two
errors which must not be conflated are

```text
alpha_L=P_(mu^s)(h_L!=H),
epsilon_(m,L)=P_mu(h_L(T^(p_i(m))x)!=d(x)).           (4.2a)
```

Joining convergence gives the iterated statement

```text
for every fixed L,       epsilon_(m,L)->alpha_L
                         as m->infinity.              (4.2b)
```

It gives no statement about `epsilon_(m,L(m))` when `L(m)` is chosen after
the row and its certificate.

### Proposition 4.1 (finite rectangular spike on a frozen graph)

For every `eta>0` there is a set `A_eta` in a finite algebra generated by
product rectangles such that

```text
mu^s(A_eta)<eta,
gamma_m(A_eta)>1-eta.                                 (4.3)
```

Consequently, if `h:X^s->A` is any finite rectangular decoder with
`|A|>=2` and `sigma` is a fixed-point-free permutation of `A`,
then

```text
h_eta= sigma o h on A_eta,       h_eta=h off A_eta    (4.4)
```

is another finite rectangular decoder satisfying

```text
P_(mu^s)(h_eta!=h)<eta,
P_(gamma_m)(h_eta!=h)>1-eta.                          (4.5)
```

#### Proof

By (4.2), choose a measurable `E` with
`gamma_m(E)=1` and `mu^s(E)=0`.  The finite product-rectangle algebra
generates the product sigma algebra.  Approximate `E` in
`L1(gamma_m+mu^s)` by a set `A_eta` in that algebra.  With approximation
error smaller than `eta` this gives (4.3).  Formula (4.4) is measurable on
the common finite refinement of the rectangular partitions defining
`h` and `A_eta`, and (4.5) is immediate.  QED.

This proposition is not a claim that every good product decoder is bad on
the graph.  It proves that product error alone gives no bound after the row
has been frozen.  The legal convergence order is

```text
fix h_L, then send m->infinity.                       (4.6)
```

The desired reversed order

```text
fix m and its certificate, then refine h_L            (4.7)
```

has no graph control.  Later conditional arms avoid this representative
problem because `h_L,K` are fixed first and their new row indices are sent
to infinity afterward, as in Proposition 1.1.  They still do not change
the old row predicate.

---

## 5. Fresh arms do not replicate the frozen row shape

The remaining possible shortcut is to treat later conditional arms as
independent repetitions of the old local rule.  Their probability law is
conditionally iid in the limit, but their physical shapes differ.

### Proposition 5.1 (same-anchor replicas require new normalized shapes)

Fix a normalized row `p(m)`.  A common translate of that row which retains
the same anchor at time zero is the row itself.  Thus one `Z`-orbit gives
only one physical occurrence of that normalized shape over the specified
anchor.  The conditional replicas in Proposition 1.1 necessarily use
cofinally later normalized shapes `p(n_a)`.

If the family of normalized supports is globally oriented Sidon across
stages, then every translate of `p(n_a)`, `n_a!=m`, meets every translate
of `p(m)` in at most one site.  In particular no later arm instantiates the
same two-anchor local rule or any fixed multi-site portion of it.

#### Proof

A translate `p(m)+t` contains the old anchor zero in its anchor role only
when `t=0`.  If roles are ignored, two common sites between translates
give equality of one nonzero oriented internal difference.  Global
oriented-Sidon uniqueness forces the same stage, the same ordered pair,
and then the same translation.  QED.

Role rerooting gives at most `r` orientations and changes which secret is
predicted; it does not supply arbitrarily many conditionally iid copies of
one specified anchor rule.

### 5.1 XOR ledger

Let the frozen homogeneous sign row have Laurent polynomial `p_m` and a
return certificate

```text
1+u^(D_m)=A_m(u)p_m(u),       C_m=wt(A_m).             (5.1)
```

Its pointwise endpoint identity uses translated residuals of **that same
polynomial** `p_m`.  A later conditional arm has polynomial `p_n`, so its
residual is `chi_(p_n)`.  Replacing a factor in (5.1) by `chi_(p_n)` changes
the boundary from `1+u^(D_m)` to

```text
1+u^(D_m)+u^t(p_m+p_n),                               (5.2)
```

for the corresponding translation `t`.  There is no endpoint certificate
unless a new algebraic relation involving `p_n` is proved.  Computing that
new relation after choosing the arms is exactly computing a new
certificate, with a new load.

In the R-433 globally-Sidon trinomial family, the old minimum load is
`3^k-1`, and no later row is a translate of the old one.  Conditional-arm
posterior accuracy therefore cannot be substituted into the old Bezout
identity.

### 5.2 Latin ledger

A frozen Latin recurrence is a permutation `Phi_m` of the length-`L_m`
state space, and its return order is the order `D_m` of that permutation.
A later arm has a different lag set, generally a different state span and
a different update `Phi_n`.  Conditional independence of its output given
the anchor does not imply that it is a second noisy evaluation of
`Phi_m`.  Replacing `Phi_m` by `Phi_n` at even one transition breaks the
logical implication `Phi_m^(D_m)=Id`; a mixed word in several updates has
to be certified anew.

Thus in both algebraic languages the quantifier cycle is

```text
choose physical row/decoder
 -> compute its certificate and load
 -> choose new arms/shapes for a better posterior
 -> old certificate no longer describes the new local rules.             (5.3)
```

---

## 6. Cartesian copies do not supply a shared-secret repetition

One might keep the same time shape by replacing `T` with `T^(times K)`.
At the row `p(m)`, the `K` product coordinates then give independent copies
of the entire source point.  Their anchor secrets

```text
d(x_1),...,d(x_K)                                      (6.1)
```

are independent, not repeated observations of one common `d(x)`.  Majority
therefore estimates a population statistic of independent secrets rather
than the secret appearing in the frozen endpoint certificate.

Identifying the `K` anchors would require the diagonal measure
`x_1=...=x_K`, which is not the product invariant measure and is singular
to it.  Hence Cartesian powers preserve the old shape but lose the shared
anchor; conditional stars preserve the shared anchor but require new
shapes.  This is an exact geometry/information tradeoff, not an issue of
posterior rate.

---

## 7. General standard hard factors

Let the hard common factor take values in an arbitrary nontrivial standard
probability space `(Z,nu)`.  Choose a finite measurable partition

```text
q:Z->A                                                   (7.1)
```

whose law has at least two positive atoms.  Then

```text
d_q=q o d,               H_q=q o H                    (7.2)
```

satisfy the finite hard relation

```text
d_q(X)=H_q(Y)                         lambda-a.s.       (7.3)
```

and all results of Sections 1--6 apply.  At an anchor `v`, the secret is
`q(d(T^v x))`; no invariance of the individual partition atoms is needed.

If a proposed return is genuinely a return of the full standard secret,
it remains a return after applying `q`, and its remote endpoint mismatch
under mixing tends

```text
1-sum_(a in A)nu(q^(-1)(a))^2>0.                     (7.4)
```

Thus a finite quotient already detects the contradiction.  Conversely,
posterior observation of every preassigned finite quotient can be made
arbitrarily accurate after a frozen finite certificate, but this never
changes the original physical rule errors or their shapes.

---

## 8. Exact sufficient reopening criteria

The reversed-choice idea would close the hard branch if one separately
proved any one of the following.

1. **Same-rule conditional replicas.**  After freezing a physical row and
   its certificate, construct arbitrarily many conditionally independent
   repetitions of that exact local rule over the same secret, with all
   repetitions realized by powers of one `T` and without changing its
   normalized shape.
2. **Certificate stability.**  Prove that the frozen logical return remains
   valid after every later row replacement used by Proposition 1.1, with a
   load bounded independently of the replacements.
3. **Representative uniformity.**  Control every sufficiently accurate
   product decoder on all later and already frozen graph carriers by one
   estimate strong enough to choose the decoder after its certificate.
4. **Product-base return.**  Promote the moving graph identity to the
   nonscalar product-base return excluded by R-455 Theorem 2.1.

Items 1--3 fail for the mechanisms audited here: Proposition 5.1 blocks
same-shape replicas on globally-Sidon rows, (5.2) and the mixed Latin word
show certificate instability, and Proposition 4.1 blocks representative
uniformity at a fixed row.  Item 4 remains the sharply typed origin problem.

---

## 9. Quantifier and provenance audit

1. `m` and its finite certificate are frozen before `L,K,M` in
   Corollary 2.2.  Thus the positive observation statement really tests the
   requested reversed choice order.
2. `L` is fixed before the new physical row indices tend to infinity.
   This is why the added arms have controlled graph error.  No such claim
   is made for refining `L` on the already fixed row `m`.
3. Every added time is explicitly `v+p_i(n_(v,a)(M))`.  The new remote
   times are pairwise separated by construction; fixed certificate anchors
   may form a dense or consecutive finite block.
4. Proposition 1.1 uses only finitely many ordered applications of the
   original graph limit.  It does not invoke order `r`, an infinite-arity
   joining, Cesaro convergence, or a uniform mixing rate.
5. Observation error, physical graph-realization error, frozen rule error,
   and certificate load are never combined into one unnamed `o(1)`:

   ```text
   endpoint error
    <= C_m*(frozen rule error)
       + |V_m|*(posterior observation error)
       + finite-star graph approximation error.       (9.1)
   ```

   The last two terms can be selected after the certificate; the first
   cannot.
6. The singular-spike lemma is a representative/quantifier stress, not a
   claimed obstruction to every carefully chosen decoder.
7. Globally-Sidon rows and varying recurrence systems are used only to
   falsify a universal same-shape or bounded-load inference.  No
   counterexample to multiple mixing is asserted.

**Status.**  The posterior may indeed be chosen after an arbitrary frozen
finite Latin/Bezout certificate, and all of its observation and new-star
realization errors can be made negligible with explicit same-`T` separated
times.  This does not beat the certificate: the original physical rule
error is a shared source event, and the new conditional arms have different
normalized shapes.  The exact surviving requirement is certificate
stability or product-base transport, not a faster posterior convergence
rate.  No unrestricted order descent is claimed.
