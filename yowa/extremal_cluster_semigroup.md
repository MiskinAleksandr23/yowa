# R-111: extremal cluster semigroups and the transient top channel

## 0. Verdict

Let `T` be an invertible mixing automorphism, let `r=s+1>=3` be the
least order at which mixing is assumed to fail, and let

```text
p(m)=(0,p_1(m),...,p_s(m)),
sep(p(m))=min_(i<j)|p_i(m)-p_j(m)| -> infinity
```

be an ordinary bad sequence whose off-diagonal joinings converge to a
nonproduct joining `lambda`.  Every proper marginal of `lambda` is product.
This note tests whether compact-semigroup extremality, joining composition,
or channel amplification can turn the resulting soft top channel into a
norm-one channel.

There are four definitive conclusions.

1. There is an exact associative operation, but its elements are **Ellis
   lifts**, not cluster joinings.  If

   ```text
   A_a eta=(Id,T^(a_1),...,T^(a_s))_*eta,
   P=lim A_(a(m)),     Q=lim A_(b(n)),
   ```

   pointwise on the joining compactum, then the operation is composition
   `P o Q`.  At the diagonal joining it is the ordered sum limit

   ```text
   (P o Q)Delta=lim_m lim_n Delta_(a(m)+b(n)).
   ```

   This iterated value can always be realized by an **ordinary** separated
   sequence `a(m_k)+b(n_k)` of powers of the same `T`.  Thus the operation
   retains genuine one-generator off-diagonal provenance at its value on
   `Delta`.

2. Nonproductness does not survive this operation.  If `P,Q` are
   directional, then

   ```text
   (P o Q)Delta=mu^r.
   ```

   In particular `P Delta=lambda` but `P^2 Delta=mu^r`.  Every genuinely
   directional Ellis idempotent, and every minimal left ideal in the
   directional tail semigroup, sends `Delta` to product.  Idempotent
   selection therefore erases the defect rather than rigidifying it.

3. The joining channel

   ```text
   Q_lambda:L^2(mu^s)->L^2(mu)
   ```

   is a fixed-domain contraction only after the remote marginal has become
   `mu^s`.  Its positive compositions `Q_lambda^*Q_lambda` and
   `Q_lambda Q_lambda^*` are legitimate and their nonzero centered parts
   survive every finite power.  They are not coordinate-sum Ellis
   compositions and are not limits of the corresponding finite relative
   squares.  At a finite graph row the middle law is singular and changes
   with the row; relative squaring is discontinuous at exactly this change
   of domain.

4. Conditionally iid replicas do amplify every nonconstant row kernel to a
   deterministic infinite-sample directing variable.  This does not give a
   finite norm-one channel or a fixed remote observable.  The full-support
   noisy-parity sunflower has one-row maximal correlation `|rho|<1`, every
   finite replica channel still has maximal correlation below one, and the
   infinite row parities recover the anchor by the law of large numbers.
   Its time lift is Bernoulli.  Thus even successful tail amplification can
   produce a mixing Bernoulli factor, while the decoder uses a growing
   number of complete rows and does not descend to a two-point off-diagonal
   coefficient.

The failed implication is consequently precise:

```text
nonzero transient directional cluster
    does not imply
nonzero recurrent/idempotent directional cluster,
```

and neither relative composition nor infinite-replica decoding preserves
the required finite, unweighted, one-generator graph origin.

---

## 1. Normalization and the joining compactum

Work on a standard probability space `(X,B,mu)`.  Put `p_0(m)=0`.  This is
obtained from an arbitrary tuple by subtracting its zeroth time; it is a
common translate and changes no correlation.  The remaining times may be
positive, negative, or interlaced.  Invertible mixing gives

```text
U^n f -> integral f dmu                         (1.1)
```

weakly in `L^2(mu)` whenever `|n|->infinity`, in either sign.

Let `J_r(T)` be the compact space of diagonal-`T`-invariant `r`-fold
self-joinings with all one-coordinate marginals `mu`.  One may metrize it
by rectangle moments from a countable dense probability algebra.  Denote
the diagonal and product joinings by

```text
Delta=Law_mu(x,...,x),        Pi=mu^r.             (1.2)
```

For `a=(a_1,...,a_s) in Z^s`, with the implicit coordinate `a_0=0`, define

```text
A_a:J_r(T)->J_r(T),
A_a eta=(Id x T^(a_1) x ... x T^(a_s))_*eta.       (1.3)
```

Each `A_a` is a continuous affine homeomorphism,

```text
A_a A_b=A_(a+b),        A_a Delta=Delta_a,          (1.4)
```

where `Delta_a` is the usual off-diagonal joining.  Also `A_a Pi=Pi`.

After passing to an ordinary subsequence in `J_r(T)`, assume

```text
Delta_(p(m)) -> lambda != Pi.                         (1.5)
```

The original failure supplies fixed bounded functions whose rectangle
moment stays away from product, so the subsequence can be chosen without
losing badness.  Leastness of `r` gives

```text
(pi_I)_*lambda=mu^I       for every proper I subset [r].  (1.6)
```

In particular, the remote marginal on coordinates `1,...,s` is `mu^s`.

For later use define

```text
sep(a)=min({|a_i|:1<=i<=s}
           union {|a_i-a_j|:1<=i<j<=s}),             (1.7)
C_od=intersection_(R>=1) closure{Delta_a:sep(a)>=R}.  (1.8)
```

Thus `C_od` is exactly the compact set of separated ordinary off-diagonal
cluster joinings.  Since `J_r(T)` is metrizable, every point of `C_od` is
the limit of one ordinary sequence `Delta_(a(k))` with `sep(a(k))->infinity`;
no net or density quantifier remains in that assertion.

### 1.1 Ordering and cancellation

There are finitely many total orders of the labeled coordinates
`0,p_1(m),...,p_s(m)`.  A subsequence has one fixed order.  On that
subsequence every difference `p_i(m)-p_j(m)` has a fixed sign.  Hence every
positive row sum

```text
q=sum_(ell=1)^k p(m_ell)                              (1.9)
```

is separated, and

```text
|q_i-q_j|=sum_ell |p_i(m_ell)-p_j(m_ell)|.            (1.10)
```

This optional chamber thinning removes all cancellation from finite
positive sums without declaring any original time positive.  It does not
control signed sums.

Without the thinning, simultaneous sums can cancel: rows ordered in
opposite chambers may have large differences whose sum is zero.  The
ordered-limit proofs below need less.  For a fixed row `a`,

```text
|b_i(n)-b_j(n)|->infinity
  implies |(a_i-a_j)+(b_i(n)-b_j(n))|->infinity.       (1.11)
```

Thus the inner index can always be chosen after the outer row.  This is the
sign-safe reason that iterated sums can be diagonalized.  No assertion is
made for an arbitrary common-scale pairing of two unthinned sequences.

---

## 2. The exact operation: composition of Ellis lifts

Let

```text
E=closure{A_a:a in Z^s} subset J_r(T)^(J_r(T))         (2.1)
```

in the topology of pointwise convergence.  This is the Ellis enveloping
semigroup.  Its operation has the exact typed domain

```text
o:E x E -> E,             (P,Q) |-> P o Q.             (2.2)
```

It is associative and only one-sided continuous in general.  It is not an
operation on the values `P Delta` and `Q Delta`: those two values do not
specify how either map acts at any other joining.

For a directional sequence `a(m)` and a free ultrafilter `u`, define its
Ellis lift by

```text
P_(a,u)(eta)=u-lim_m A_(a(m))eta,       eta in J_r(T). (2.3)
```

All quantifiers in (2.3) are pointwise in `eta`.  Compactness gives the
limit, but the resulting map need not be continuous.  If
`Delta_(a(m))->alpha` ordinarily, then `P_(a,u)Delta=alpha` for every `u`.

For two lifts `P=P_(a,u)` and `Q=P_(b,v)`, continuity of each finite
`A_(a(m))` and (1.4) give

```text
(P o Q)Delta
 =u-lim_m v-lim_n Delta_(a(m)+b(n)).                  (2.4)
```

The inner `n`-limit is taken first.  Formula (2.4), not a common diagonal,
is semigroup multiplication.

### Theorem 2.1 (ordinary one-generator closure at the origin)

Suppose `sep(a(m))->infinity` and `sep(b(n))->infinity`.  For every pair of
free ultrafilters `u,v`, there are increasing indices `m_k,n_k` such that

```text
q(k)=a(m_k)+b(n_k),
sep(q(k))->infinity,
Delta_(q(k))->(P_(a,u) o P_(b,v))Delta.                (2.5)
```

Every joining in (2.5) is an unweighted off-diagonal joining made from
integer powers of the original single transformation `T`.  The same is true
for any fixed finite composition of directional Ellis lifts, with `q(k)` a
sum of one selected row from each tag.

#### Proof

Write `alpha=Q Delta` and `beta=P alpha`.  Let
`Phi_1,Phi_2,...` be a determining family of continuous functions on
`J_r(T)`.  For each `k`, choose `m_k` in the relevant `u`-large set, larger
than the previous index, so that

```text
|Phi_j(A_(a(m_k))alpha)-Phi_j(beta)|<1/(2k),  j<=k.    (2.6)
```

For this now fixed `m_k`, the `v`-limit of
`Delta_(a(m_k)+b(n))` is `A_(a(m_k))alpha`.  Choose an increasing `n_k` in
the corresponding `v`-large set so that the first `k` tests differ by less
than `1/(2k)`.  Increase `n_k` further so that `sep(a(m_k)+b(n_k))>=k`; this
is possible by (1.11), simultaneously for the finitely many coordinate
differences.  The triangle inequality gives (2.5).

For finitely many lifts, repeat the selection from the outermost index to
the innermost one.  At each stage all previously selected rows contribute a
fixed integer vector, so the last directional row defeats every possible
cancellation.  QED.

This is the promised closure theorem.  It is deliberately a theorem about
the value of a composition at `Delta`.  It does not claim that a relative
square, an ergodic component, or a convex component is an off-diagonal
cluster.

---

## 3. Two directional steps annihilate the defect

The following fixed-domain lemma is the decisive calculation.

### Lemma 3.1 (product-remote annihilation)

Let `eta in J_r(T)` have remote marginal

```text
(pi_(1,...,s))_*eta=mu^s.                              (3.1)
```

If `a_i(k)` satisfies `|a_i(k)|->infinity` for every `1<=i<=s`, with no
assumption on the differences `a_i(k)-a_j(k)`, then

```text
A_(a(k))eta -> Pi                                      (3.2)
```

ordinarily in `J_r(T)`.

#### Proof

Condition on the anchor and define the Markov contraction

```text
V_eta:L^2(mu^s)->L^2(mu),
V_eta F(x_0)=E_eta(F(x_1,...,x_s)|x_0).                (3.3)
```

The domain in (3.3) is `L^2(mu^s)` precisely because of (3.1).  For a
rectangle test, the nontrivial part of its moment under `A_(a(k))eta` is
obtained by applying `V_eta` to

```text
U^(a_1(k))f_1 tensor ... tensor U^(a_s(k))f_s.         (3.4)
```

Mixing in both time directions makes every factor in (3.4) converge weakly
to its mean.  The tensor in (3.4) therefore converges weakly in
`L^2(mu^s)` to the tensor of the means: first test on elementary tensors,
where the matrix coefficient is a product of one-coordinate matrix
coefficients, and then use density and the uniform norm bound.  The fixed
bounded map `V_eta` preserves weak convergence.  Pairing with the anchor
test gives the product rectangle moment.  A monotone-class argument gives
all joining tests.  QED.

### Theorem 3.2 (square-zero directional orbit)

Let `D` denote the set of Ellis elements represented by nets or sequences
whose coordinate separation tends to infinity.  At a least failed order,

```text
(P o Q)Delta=Pi                    for every P,Q in D. (3.5)
```

In particular, if `P=P_(p,u)` is any lift of the ordinary bad sequence,

```text
P Delta=lambda != Pi,
P^2 Delta=Pi,
P^k Delta=Pi                         for every k>=2.   (3.6)
```

#### Proof

The joining `Q Delta` is a separated cluster, so least-order mixing makes
every proper marginal product.  Its remote marginal is therefore `mu^s`.
Every directional representative of `P` has `|a_i|->infinity`; apply Lemma
3.1.  Product is fixed by every `A_a`, which proves all later powers.  QED.

Combining Theorems 2.1 and 3.2 gives a particularly concrete statement.
There are increasing `m_k,n_k`, with `n_k` chosen after `m_k`, such that

```text
sep(p(m_k)+p(n_k))->infinity,
Delta_(p(m_k)+p(n_k))->Pi.                            (3.7)
```

Thus the semigroup square is not merely an abstract product point; it has a
genuine ordinary one-generator sum-row realization.  What fails is defect
survival.

### 3.1 Iterated is not diagonal

Expanding (3.6) gives

```text
Pi=lim_m lim_n Delta_(p(m)+p(n)),                      (3.8)
```

whereas the literal common-scale sum is

```text
lim_m Delta_(2p(m)),                                   (3.9)
```

if that limit exists.  Nothing above identifies (3.8) with (3.9).  In
ultrafilter language, (3.8) uses the Fubini product of two copies of the
filter, while (3.9) uses its diagonal image.  Multiplication in `E` is not
jointly continuous, so

```text
lim_m (A_(p(m)) A_(p(m)))
```

need not equal `(lim_m A_(p(m)))^2`.

The selected diagonalization (3.7) does not repair this: its inner index is
allowed to depend on the outer row and on the first `k` joining tests.  It
proves existence of a product sum sequence, not convergence of every sum
pairing and certainly not persistence of the bad coefficient.

---

## 4. Directional idempotents and minimal ideals

The idempotent proposal can be made completely honest, and it gives the
opposite of the desired conclusion.

After the fixed-order thinning from Section 1.1, let `tau` be the order of
the labeled coordinates.  For `R>=1`, set

```text
S_R={a in Z^s:
     a_(tau(j+1))-a_(tau(j))>=R for every adjacent j}, (4.1)
```

where `a_0=0` and the inequalities are read in the chosen order.  Each
`S_R` is an additive semigroup: the adjacent gaps of a sum are at least
`2R`.  Let

```text
E_R=closure{A_a:a in S_R} subset E,
E_infty=intersection_(R>=1) E_R.                       (4.2)
```

The closure of a subsemigroup of the acting group in the Ellis semigroup is
a compact subsemigroup.  Hence `E_infty` is a nonempty compact
right-topological semigroup.  Every element of it has a representing net
with separation tending to infinity.  Ellis--Numakura supplies an
idempotent `e in E_infty`.

### Proposition 4.1 (all directional idempotents are product at the origin)

For every idempotent `e in E_infty`,

```text
e Delta=Pi.                                             (4.3)
```

Moreover, if `e` is a minimal idempotent and
`L=E_infty e` is its minimal left ideal, then

```text
q Delta=Pi                 for every q in L.            (4.4)
```

#### Proof

The first directional image `e Delta` has all proper marginals product.
Lemma 3.1 applied to a directional net representing `e` gives

```text
e(e Delta)=Pi.
```

Idempotence makes the left side `e Delta`, proving (4.3).  If `q=h e`, then
`q Delta=h Pi=Pi`, proving (4.4).  QED.

The same conclusion is visible in the monogenic compact semigroup generated
by the bad lift `P`.  Its orbit at `Delta` is

```text
Delta --P--> lambda --P--> Pi --P--> Pi.               (4.5)
```

An idempotent in the closure of `{P^k:k>=1}` cannot be `P`, because
`P^2 Delta!=P Delta`; every other power and every nontrivial cluster of
powers sends `Delta` to `Pi`.  Thus minimal-ideal selection retains only the
absorbing product state.

### 4.1 Exact missing largeness statement

To obtain a nonproduct idempotent one would need the set of directional
parameters on which a fixed top correlation exceeds `epsilon` to support an
idempotent ultrafilter, or at least to contain enough finite sums to form a
compact bad subsemigroup.  A single bad sequence supplies neither IP
largeness nor recurrence.  In fact (3.8) shows that two ordered copies of
the bad direction land at product.

Selecting an idempotent from the whole directional cone is valid, but that
idempotent is product.  Selecting an idempotent that still evaluates to
`lambda` is exactly the unproved and generally false recurrence promotion.

### 4.2 One-generator compact countermodel

The transient behavior is not an artifact of noncommutativity or lack of
positivity.  Let `S` be the shift on `{0,1,2}^Z`.  Let `a` have value `2` at
zero, value `1` at `+/-3^k` for `k>=1`, and zero elsewhere; let `b` have one
`1` at zero; and let `z` be the zero point.  On

```text
Y=closure{S^j a:j in Z},                               (4.6)
```

the pointwise limit

```text
p=lim_(k->infinity) S^(3^k)                            (4.7)
```

satisfies, for every `j`,

```text
p(S^j a)=S^j b,
p(S^j b)=z,
p(z)=z,
p^2=c_z.                                               (4.8)
```

The gaps make (4.7) immediate on every finite window.  They also show that
the only new orbit-limit layers are the translates of `b` and `z`; in this
symmetric construction `p` is continuous at those layers as well.

Push forward probability measures on `Y`.  The maps `S_*^n` are affine
positive homeomorphisms of the compact Bauer simplex `Prob(Y)`, while
`p_*` is nonconstant, preserves extreme points, and satisfies

```text
p_*^2(nu)=delta_z          for every nu in Prob(Y).     (4.9)
```

Starting from `delta_a`, the first directional cluster is `delta_b` and the
second is the absorbing `delta_z`.  This is a literal one-generator compact
flow with the same transient/idempotent ledger.  It is not claimed to be an
off-diagonal joining flow of a mixing automorphism; it refutes precisely the
abstract implication from one-generator compactness, positivity, affinity,
continuity, and extremal preservation to survival at a minimal ideal.

---

## 5. Why composition of joinings is a different operation

There is a second, standard composition, but its type exposes the origin
loss.

Let `Y=X^s`, `nu=mu^s`, and regard `lambda` as a coupling between
`(X,mu)` and `(Y,nu)`.  Define

```text
Q=Q_lambda:L^2(nu)->L^2(mu),
QF(x)=E_lambda(F(Y)|X=x),                               (5.1)
```

with adjoint

```text
Q^*f(y)=E_lambda(f(X)|Y=y).                             (5.2)
```

Then `Q^*Q` is a Markov operator on `L^2(nu)` and `QQ^*` is a Markov
operator on `L^2(mu)`.  Probabilistically:

* `Q^*Q` samples two conditionally independent remote blocks over one
  common anchor;
* `QQ^*` samples two conditionally independent anchors over one common
  remote block.

These relative products have exact fixed domains only because the remote
marginal of `lambda` is `nu`.

At a finite row `a`, put

```text
j_a(x)=(T^(a_1)x,...,T^(a_s)x),
gamma_a=(j_a)_*mu.                                     (5.3)
```

The off-diagonal graph joining `Delta_a=(Id,j_a)_*mu` is a coupling between
`mu` and `gamma_a`, not between `mu` and `mu^s`.  Its channel has domain
`L^2(gamma_a)`.  Since any one remote coordinate determines `x`, this graph
channel is deterministic.  Relatively squaring two anchors over `gamma_a`
gives the diagonal self-joining for every `a`.

Along a least-order separated sequence,

```text
gamma_(p(m)) -> mu^s,
Delta_(p(m)) -> lambda,                                (5.4)
```

but the finite domains `L^2(gamma_(p(m)))` are singular graph spaces and do
not form a canonically trivialized copy of `L^2(mu^s)`.  The limiting
relative square is generally the joining associated with `QQ^*`, not the
diagonal.  Hence

```text
relative-square(lim Delta_(p(m)))
 != lim relative-square(Delta_(p(m)))                  (5.5)
```

in general.  This is disintegration discontinuity, not a missing routine
compactness argument.

Consequently there are two sharply different compositions:

| operation | exact domain | finite one-generator closure | fate of defect |
|---|---|---|---|
| `P o Q` | Ellis maps on `J_r(T)` | yes, by selected ordinary row sums | product after two directional steps |
| `Q_lambda^*Q_lambda`, `Q_lambda Q_lambda^*` | fixed coupling `mu`--`mu^s` | no; finite middle laws are `gamma_a` | finite spectral powers can stay nonzero |
| iid replicas | kernel `x |-> eta_x`, target `Y^k` | each fixed `k` may occur only through a separate joint extraction | infinite tail becomes deterministic, arity grows |

The table also explains why replacing Ellis composition by `Q^*Q` silently
changes the problem.

---

## 6. The top channel, maximal correlation, and spectral powers

The proper marginals give a precise Hoeffding type for `Q`.  Write

```text
H=L^2_0(mu),
L^2(mu^s)=direct_sum_(I subset [s]) H_I,
H_I=(tensor_(i in I) H) tensor constants elsewhere.   (6.1)
```

If `emptyset!=I proper [s]`, the marginal on the anchor together with the
roles in `I` is product, so `Q H_I=0`.  Therefore

```text
Q=Pi_0+N,
N:H_[s]=H^(tensor s) -> H,                             (6.2)
```

where `Pi_0` is the constant channel.  Moreover,

```text
lambda!=Pi  iff N!=0.                                  (6.3)
```

The full-coalition maximal correlation is

```text
beta(lambda)=||N||.                                    (6.4)
```

On constants and centered spaces respectively,

```text
Q^*Q=Pi_Y+N^*N,
QQ^*=Pi_X+NN^*.                                        (6.5)
```

If `N!=0`, every finite power `(N^*N)^k` and `(NN^*)^k` is nonzero.  Thus
nonproductness **does** survive every finite serial spectral iteration.  But

```text
||(N^*N)^k||=beta^(2k),
(N^*N)^k -> E_1 strongly,                              (6.6)
```

where `E_1` is the spectral projection of `N^*N` at eigenvalue one.  Hence:

* if `beta<1`, the centered channel dies in operator norm;
* if `beta=1` but the norm is not attained, every power still has norm one
  while the strong idempotent limit may be zero;
* if `E_1!=0`, the surviving idempotent is exactly deterministic common
  data.

Indeed, equality `||NF||_2=||F||_2` in conditional expectation holds exactly
when `F(Y)=f(X)` almost surely for some `f`.  Because `F` lies in the top
Hoeffding sector, this common variable is independent of every proper
coalition.  It is a perfect-secret factor, not automatically a compact or
zero-entropy factor.  A mixing Bernoulli system can carry such a factor.

This spectral idempotent is unrelated to a directional Ellis idempotent.
The former lives in the strong closure of powers of a positive selfjoining
operator formed by relative squaring; the latter lives in the pointwise
closure of coordinate-power maps on `J_r(T)`.  Section 3 proves that the
latter is already product at `Delta`.

### 6.1 Why compact extremality does not force `beta=1`

Joining convergence makes `lambda |-> Q_lambda` weak-operator continuous.
The norm `beta` is a supremum of matrix coefficients and is lower
semicontinuous, not upper semicontinuous.  Compactness does not ensure that
its supremum is attained.  Maximizing one fixed bad rectangle coefficient
does give a cluster point, but no semigroup invariance of that maximizing
set: the next directional step sends it to `Pi`.

Convex extremality loses the origin tag in a different way.  The set of all
couplings with the prescribed proper marginals is convex, while the set of
unweighted off-diagonal cluster points need not be a face or even convex.
A Choquet or ergodic component of `lambda` is therefore not automatically a
cluster point of the graph rows.  Even an extreme coupling need not be a
graph in general multistochastic coupling spaces.  The explicit parity
calculation in Section 7 shows the precise temptation: a soft channel is a
convex combination of norm-one parity channels, but compactness gives no
subsequence realizing either component.

Normalizing `(N^*N)^k` by its shrinking norm is also unavailable.  It
destroys the unital Markov normalization and has no off-diagonal graph
realization.  Thus neither operator extremality nor joining extremality
bridges the typed gap in Section 5.

---

## 7. Relative iid replicas: exact amplification and exact failure

Disintegrate

```text
lambda(dx,dy)=mu(dx) eta_x(dy),       y in Y=X^s.      (7.1)
```

For `k>=1`, the relative iid replica law is

```text
Lambda_k(dx,dy_1,...,dy_k)
 =mu(dx) product_(j=1)^k eta_x(dy_j).                  (7.2)
```

This operation has the exact domain of a measurable kernel
`x |-> eta_x`; it is not an operation on the scalar top moment alone.

### Proposition 7.1 (infinite replicas determine the directing kernel)

Let `Lambda_infty` be the projective limit of (7.2), and define

```text
D(x)=eta_x in Prob(Y).                                  (7.3)
```

Then `D(x)` is measurable with respect to the sigma-field generated by the
infinite replica sequence `(Y_j)_(j>=1)`.  If `lambda!=mu tensor mu^s`, then
`D` is nonconstant.  Consequently the maximal correlation `beta_k` between
`X` and `(Y_1,...,Y_k)` satisfies

```text
beta_k -> 1                                             (7.4)
```

on the nontrivial factor `sigma(D)`.

#### Proof

Choose a countable determining family `(h_l)` of bounded functions on `Y`.
Conditional on `x`, the strong law gives simultaneously

```text
(1/k)sum_(j=1)^k h_l(Y_j) -> integral h_l d eta_x.     (7.5)
```

These limits determine `eta_x`, proving the first claim.  If `D` were
constant, its barycenter identity would give `eta_x=mu^s` almost surely and
`lambda` would be product.

Choose a nonconstant bounded centered `f(D(x))`.  Since this random
variable is measurable from all replicas, the martingale convergence
theorem gives

```text
E(f(D(X))|Y_1,...,Y_k) -> f(D(X)) in L^2.              (7.6)
```

The normalized correlation with the conditional expectation in (7.6)
tends to one, proving (7.4).  QED.

This is a genuine amplification theorem.  It still does not produce a
finite deterministic channel.  The target space changes from `Y` to `Y^k`,
the decoder changes with `k`, and the limit uses infinitely many complete
rows.  Pulling a `k`-row decoder back along physical graph rows creates a
moving observable depending on `ks` remote sites.  Ordinary twofold mixing
controls a fixed observable at one escaping time, not this growing family.

### 7.1 Full-support noisy parity

The obstruction can be calculated completely.  Let the anchor `A` be a
fair sign, let `Y=(Y_1,...,Y_s)` be uniform on `{+/-1}^s`, put
`chi(Y)=product_i Y_i`, and for `0<|rho|<1` define

```text
lambda_rho(A=a,Y=y)=2^(-(s+1))(1+rho a chi(y)).         (7.7)
```

Equivalently, conditional on `A=a`, choose the first `s-1` signs uniformly,
choose an independent sign `Z` with `E Z=rho`, and set

```text
Y_s=a Z product_(i<s)Y_i.                              (7.8)
```

Integrating out any one of the `s+1` signs kills the perturbation in (7.7).
Thus every proper marginal is product, while

```text
E(A chi(Y))=rho.                                       (7.9)
```

On the Walsh basis, the channel in (5.1) is exactly

```text
Q 1=1,
Q chi=rho A,
Q chi_I=0             (emptyset!=I proper [s]).        (7.10)
```

Hence `beta=|rho|`, `Q^*Q` has the one nonzero centered eigenvalue
`rho^2`, and its centered powers tend to zero.  This is a nonproduct soft
top channel with no one-row norm-one sector.

For relative iid rows, let `R_j=chi(Y^(j))`.  Conditional on `A`, the `R_j`
are iid signs of mean `rho A`.  Therefore

```text
(1/k)sum_(j=1)^k R_j -> rho A                         (7.11)
```

almost surely, and the infinite replicas determine `A`.  For each finite
`k`, full support prevents any nonconstant deterministic common variable,
so `beta_k<1`.  More explicitly, with `c=arctanh(rho)`,

```text
E(A|R_1,...,R_k)=tanh(c sum_j R_j),
beta_k^2=E[tanh^2(c sum_j R_j)]<1,
beta_k ->1.                                            (7.12)
```

The same model makes the convex-extremal gap explicit:

```text
lambda_rho=((1+rho)/2)lambda_1
           +((1-rho)/2)lambda_(-1).                   (7.13)
```

The two endpoints are deterministic parity channels of norm one.  Nothing
in an ordinary off-diagonal convergence to `lambda_rho` implies that either
endpoint is an off-diagonal subsequential limit.  Taking an extreme point
of the ambient coupling segment is an external random deconvolution, not a
compactness operation on the graph orbit.

Finally take an iid copy of all variables in (7.7) at every `t in Z` and
let the ordinary time map be the bilateral shift.  This is a Bernoulli,
hence mixing, system.  The infinite row-parity processes recover the anchor
process coordinatewise, but the recovered process is itself Bernoulli, not
compact.  The row labels are extra coordinate directions; they are not
maps `T^(p_i(m))` acting on the literal anchor copy.  This model therefore
does not disprove multiple mixing.  It proves that proper faces, soft top
dependence, equivariance, conditional iid replicas, maximal-correlation
amplification, and even a deterministic infinite-replica factor do not by
themselves supply the missing one-generator descent.

---

## 8. Quantifier and provenance audit

1. **Ordinary bad limit.**  The bad joining in (1.5) is obtained along an
   ordinary subsequence.  Every later subsequence used to preserve it is
   cofinal, so its one-row limit remains `lambda`.

2. **Ordinary sum realization.**  Ellis composition is first an iterated
   ultralimit, but Theorem 2.1 returns an ordinary deterministic sequence of
   sum tuples.  This does not turn all common diagonals into iterated limits.

3. **Negative times.**  All separation statements use absolute values.
   Lemma 3.1 uses two-sided mixing.  A fixed chamber is used only to make
   arbitrary positive sums cancellation-free; the main diagonal selection
   works without it.

4. **Cancellation.**  At a nested stage the outer rows are fixed before the
   innermost directional row is chosen.  Formula (1.11) is the exact reason
   cancellation cannot persist.  Simultaneous signed sums and differences
   are not covered.

5. **Least failed order.**  Leastness is used only to make every proper
   marginal of the first directional image product.  Lemma 3.1 itself uses
   ordinary twofold mixing once its product-remote hypothesis is available.

6. **Ellis versus Markov composition.**  `P o Q` acts on `J_r(T)` and adds
   time vectors.  `Q_lambda^*Q_lambda` acts on `L^2(mu^s)` and identifies a
   full middle block.  They have different domains and neither is a
   rewriting of the other.

7. **Finite graphs versus the limiting channel.**  A finite graph row has
   remote law `gamma_a`, not `mu^s`.  Its norm-one deterministic channel
   lives on `L^2(gamma_a)`.  No fixed-domain norm semicontinuity can be
   invoked across (5.4).

8. **Nonproductness under iteration.**  Ellis iteration loses it at the
   second step.  Positive spectral iteration retains a nonzero centered
   operator at every finite step but may have zero idempotent limit.
   Relative iid parallel iteration reaches norm one only at a changing,
   ultimately infinite target.

9. **No generic pairwise-independent endpoint.**  The negative verdict is
   not based merely on the existence of a pairwise-independent nonproduct
   joining.  It includes the exact sum operation, its ordinary
   one-generator closure, the two-step product theorem, the directional
   idempotent calculation, the varying-domain obstruction for relative
   squares, the spectrum of `Q^*Q`, and an explicit replica-amplification
   calculation.

10. **Exact reopening condition.**  This route can reopen only with a new
    theorem forcing a nonzero bad level set to be recurrent under addition,
    or with a continuous fixed-domain realization of relative composition
    by unweighted separated graph rows.  The former contradicts the proved
    two-step behavior unless it uses a different common-scale operation; the
    latter is precisely the missing disintegration/origin theorem.  Merely
    choosing an extreme point, an Ellis idempotent, a spectral idempotent, or
    an infinite replica tail does not provide it.

## 9. Final status

The compact-semigroup branch is closed at the proposed extremal promotion.
The correct semigroup of directional coordinate powers is square-zero at
the diagonal modulo the product point, and all of its directional
idempotents and minimal left ideals are product there.  Its multiplication
has an ordinary, separated, one-transformation sum-row realization, so the
negative result does not come from discarding the off-diagonal tag.

The only operations that can retain or amplify the soft channel are typed
relative compositions and conditional iid replication.  They respectively
identify a complete middle block or increase the number of complete remote
rows.  Neither operation is closed in the category of finite unweighted
off-diagonal joinings of the original transformation.  Proving such closure
would itself be the missing order-reduction theorem.
