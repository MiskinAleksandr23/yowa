# R-618: extremal geometry, tensor likelihoods, and the synchronized graph wall

**Status:** completed structural theorem and sharp no-go audit.  No order
descent and no counterexample to multiple mixing is claimed.

## 0. Verdict

Let `r>=3`, let `T` be mixing through order `r-1`, and suppose that an
arbitrary signed, pairwise-separated row has a nonproduct graph-cluster
limit

```text
Delta_(v_m)=(x |->(T^(v_i(m))x)_(i<r))_*mu ->lambda!=pi=mu^r,
min_(i!=j)|v_i(m)-v_j(m)|->infinity.                  (0.1)
```

A common translation permits `v_0(m)=0`; no other time is assumed positive
or ordered.  Minimality of the failed order gives product on every proper
face of `lambda`.

The convex/extremal route gives several exact theorems, but not productness.

1. The genuine graph-cluster set `C_r(T)` is compact and invariant under
   every fixed rolewise power.  Its closed convex hull `K_r(T)` lies in the
   proper-product face.  Product is its unique fixed point and the only
   invariant probability barycenter.  Every continuous invariant
   functional is constant.  Nevertheless, if the hull is nontrivial, it
   has a nonproduct extreme point which is itself an actual ordinary graph
   cluster.  Extremality selects a transient point, not a recurrent one.

2. The key fixed-joining lemma needs no mixing of the joining system.  If a
   joining `eta` has product remote marginal and every remote scalar power
   escapes, then its coordinate translate tends to product.  The proof uses
   only a fixed conditional-expectation contraction and weak mixing of the
   scalar `T` factors.  A bounded-difference block extraction gives the
   corresponding result for arbitrary quotient escape when all proper
   marginals are product.

3. Actual graph origin supplies the exact noncommuting-limit ledger

   ```text
   lim_m lim_l A_(-v_m)Delta_(v_l)=pi,
   A_(-v_m)Delta_(v_m)=Delta                 for every m.       (0.2)
   ```

   This is the strongest synchronized identity found.  It does not imply
   `lambda=pi`: (0.2) also holds for a Bernoulli automorphism, when
   `Delta_(v_m)->pi`.  The moving inverse actions are necessarily
   nonequicontinuous at the weak limit.

4. The invariant Lebesgue decomposition is canonical:

   ```text
   lambda=a pi+(1-a)eta_s,
   eta_s perpendicular pi,
   (eta_s)_I=mu^I for every proper I.                 (0.3)
   ```

   Diagonal ergodic components also retain all proper product marginals,
   because those marginals are ergodic.  Neither the singular residual nor
   an ergodic component is known to retain unweighted graph origin.  If a
   nonproduct point is extreme in the convex graph hull and `0<a<1`, its
   residual is necessarily outside that hull.

5. Tensor powers preserve the graph tag exactly.  Countably many copies
   make every nonproduct `lambda` singular to product.  At a fixed finite
   partition, if `D=chi^2(p||q)>0`, then

   ```text
   1+chi^2(p^(tensor N)||q^(tensor N))=(1+D)^N.       (0.4)
   ```

   One can choose growing finite copy depths and actual graph stages whose
   finite classifiers have graph probability tending to one and product
   probability tending to zero.  The classifier necessarily moves with
   copy depth.  On countably many copies the exchangeable tail labels the
   entire cell law, so the limiting tensor law is singular to every finite
   graph approximant as well as to product.

6. Likelihood hardening and Markov hardening are different.  For the
   anchor-versus-coalition conditional operator `K`, maximal correlation
   tensorizes as

   ```text
   rho(lambda^(tensor N))=rho(lambda),                (0.5)
   ```

   while its finite-alphabet Hilbert--Schmidt energy is exactly (0.4).
   Exponentially many orthogonal copy sectors create the likelihood energy;
   no individual singular value grows.  At a graph stage the coalition
   marginal is a singular graph law, so the norm-one deterministic channel
   has a changing `L2` domain.  It is not a sequence of contractions on the
   limiting product domain.

7. Full-support noisy XOR and noisy affine laws pass every static
   proper-face, singular-tensor, diagonal-ergodicity, and likelihood test,
   while their maximal correlations stay strictly below one.  Their iid
   time lifts are finite-state mixing and extreme invariant joinings.  They
   are not separated graph clusters of their Bernoulli marginals.

8. More sharply, for every prescribed large `N` there is one primitive
   finite-state Markov process whose actual graph row `(0,N,2N)`, under a
   fixed one-letter observable, is exactly noisy XOR (or noisy affine).
   Thus no gap-only estimate, no finite graph-stage identity, and no fixed
   finite quantization can distinguish the target.  The construction
   changes with `N`; making it one fixed process at infinitely many scales
   with nonattenuating bias is precisely the forbidden step.

The surviving theorem-strength gap is not “pairwise-independent joining is
product,” which is false.  It is an origin-sensitive infinite-scale
statement for one fixed `T` and the same sparse row sequence: it would have
to convert the transient graph approach, or the moving full-role likelihood
classifiers, into recurrence/invariance of the fixed limit or into a fixed
proper-role observable.  Convex selection, singular components, tensor
powers, and fixed Markov kernels do not perform that conversion.

---

## 1. Genuine graph clusters and signed normalization

Work on a standard probability space `(X,B,mu)`.  For
`v=(v_0,...,v_(r-1)) in Z^r`, put

```text
Delta_v=(T^(v_0),...,T^(v_(r-1)))_*mu,
sep(v)=min_(i!=j)|v_i-v_j|.                           (1.1)
```

Common translation changes neither the law nor a correlation:

```text
Delta_(v+c(1,...,1))=Delta_v.                         (1.2)
```

Thus signed and interlaced rows can always be anchored at `v_0=0` without
making the other entries positive.

Let `J_r(T)` be the compact metrizable space of diagonally invariant
`r`-fold self-joinings with marginals `mu`.  Define

```text
C_r(T)=intersection_(R>=1) closure{Delta_v:sep(v)>=R}. (1.3)
```

This is exactly the set of ordinary limits along sequences with separation
tending to infinity.  Indeed, one implication is immediate; for the other,
diagonalize through a countable determining family of rectangle tests.

Let

```text
P_r={eta in J_r(T):eta_I=mu^I for every proper I subset [r]}. (1.4)
```

### Lemma 1.1 (compact origin tag and proper faces)

If `T` mixes through order `r-1`, then `C_r(T)` is compact and

```text
C_r(T) subset P_r.                                   (1.5)
```

For every fixed `a in Z^r`, the coordinate action

```text
A_a eta=(T^(a_0),...,T^(a_(r-1)))_*eta               (1.6)
```

maps `C_r(T)` onto itself.

#### Proof

The nested sets in (1.3) are closed subsets of the compact joining space,
so their intersection is compact.  If `eta=lim_m Delta_(v_m)` and `I` is
proper, the projected row remains pairwise separated and has size at most
`r-1`; the assumed lower-order mixing gives `eta_I=mu^I`.  Finally,

```text
A_a Delta_(v_m)=Delta_(v_m+a),                       (1.7)
```

and adding a fixed vector preserves asymptotic separation.  Applying the
same statement to `-a` proves onto-ness.  QED.

No convexification has occurred in Lemma 1.1: every point retains an
ordinary unweighted row sequence of powers of the same `T`.

---

## 2. The fixed-joining escape lemma

The following is the decisive valid use of twofold mixing.  It must not be
misdescribed as multiple mixing of the joining system.

### Lemma 2.1 (product-remote escape)

Let `eta` be any probability law on `X^r` with anchor marginal `mu` and
remote marginal

```text
eta_(1,...,r-1)=mu^(r-1).                             (2.1)
```

Diagonal invariance and graph origin are not required.  If

```text
|a_i(m)|->infinity                  (1<=i<r),          (2.2)
```

then, for a twofold-mixing `T`,

```text
A_(0,a_1(m),...,a_(r-1)(m)) eta ->mu^r.               (2.3)
```

#### Proof

Disintegrate over the anchor and define the fixed Markov contraction

```text
Q_eta:L2(mu^(r-1))->L2(mu),
Q_eta F(x_0)=E_eta(F(x_1,...,x_(r-1))|x_0).           (2.4)
```

For bounded `f_i`, the remote tensor in the rectangle moment is

```text
H_m=tensor_(i=1)^(r-1) U^(a_i(m))f_i.                (2.5)
```

Mixing gives `U^(a_i(m))f_i ->(int f_i)1` weakly in
`L2(mu)`, in either sign.  Against elementary tensors, the matrix
coefficient of (2.5) is a product of the scalar matrix coefficients.
Density and the uniform norm bound then give

```text
H_m ->product_(i=1)^(r-1)(int f_i dmu) 1
                                      weakly in L2(mu^(r-1)). (2.6)
```

The fixed bounded map `Q_eta` is weak-to-weak continuous.  Pairing its
image with `f_0` gives the product rectangle moment.  Bounded rectangle
approximation completes the proof.  QED.

This proof survives both adversarial stresses mentioned in the task.

* A fixed algebraic simplex or higher-rank proper-product joining still
  collapses under the scalar role shifts in (2.2).  Its static relation
  does not prevent the product-domain tensor (2.5) from becoming weakly
  constant.
* The full-coalition channel `Q_eta` may have common spectrum with `U` and
  may be nonzero on the pure top sector.  It remains one fixed bounded
  operator, so it cannot turn a weakly null input into a non-weakly-null
  output.  The only possible escape is a synchronized family of changing
  graph-stage domains, treated in Sections 5 and 6.

There is a sign-safe quotient version.

### Lemma 2.2 (bounded-difference blocks)

Let `eta in P_r`.  If `a(m) in Z^r` satisfies

```text
osc(a(m))=max_(i,j)|a_i(m)-a_j(m)|->infinity,         (2.7)
```

then

```text
A_(a(m))eta->pi.                                     (2.8)
```

#### Proof

From every subsequence, treat the finitely many integer difference
sequences successively.  Pass to a further subsequence on which each is
either constant or has absolute value tending to infinity.  Equality by a
constant difference partitions the roles into at least two blocks
`B_0,...,B_(k-1)`.  Within each block all offsets are fixed; between block
representatives all differences escape.

Subtract the representative time of `B_0`.  For a rectangle test, absorb
the fixed within-block offsets into functions
`F_j in L2(mu^(B_j))`.  Put `C=[r]\B_0`.  Both `B_0` and `C` are proper, so
their `eta` marginals are product and disintegration gives a fixed
contraction

```text
Q:L2(mu^C)->L2(mu^(B_0)).                             (2.9)
```

On the product domain `mu^C`, the moving input is

```text
tensor_(j=1)^(k-1)(U_(T^(times B_j)))^(b_j(m))F_j,    (2.10)
```

with `|b_j(m)|->infinity`.  Every finite Cartesian power of a mixing `T`
is mixing: verify first on rectangle functions by multiplying scalar
two-point coefficients, then use `L2` density.  Thus (2.10) converges
weakly to the tensor of its means.  Apply the fixed `Q` as in Lemma 2.1.
Every subsequence has a product-convergent further subsequence, so the
original sequence converges.  QED.

The only extra hypothesis in Lemma 2.2, beyond twofold mixing, is the
proper-product marginal condition needed when bounded coordinate blocks
contain more than one role.  For the pairwise-separated rows in (0.1),
Lemma 2.1 already applies after anchoring.

---

## 3. Convex hulls, extreme points, and unique barycenters

Let

```text
K_r(T)=closed convex hull C_r(T) subset P_r.           (3.1)
```

The inclusion follows from the affine proper-face constraints.

### Theorem 3.1 (complete convex graph-hull ledger)

For a twofold-mixing `T` which mixes through order `r-1`:

1. `pi belongs to C_r(T)`.
2. `pi` is the only point of `K_r(T)` fixed by every `A_a`.
3. On every nonempty compact `A`-invariant subset of `P_r`, the only
   invariant Borel probability is `delta_pi`.
4. Every continuous `A`-invariant real function on `P_r` is constant.
5. Milman's theorem gives

   ```text
   Ext(K_r(T)) subset C_r(T).                         (3.2)
   ```

   If `C_r(T)` contains a nonproduct point, then `K_r(T)` has a nonproduct
   extreme point with genuine graph origin.

#### Proof

Choose any `eta in C_r(T)` and any sequence `a(m)` escaping in the quotient
`Z^r/Z(1,...,1)`.  Lemma 2.2 gives `A_(a(m))eta->pi`.
Every translated point lies in `C_r(T)` by Lemma 1.1, and the latter is
closed, proving item 1.  The same limit proves item 2.

For item 3, let `Theta` be invariant and let `F` be continuous.  Invariance,
Lemma 2.2, and dominated convergence give

```text
int F dTheta=int F(A_(a(m))eta)dTheta(eta)->F(pi).    (3.3)
```

Hence `Theta=delta_pi`.  If `F` itself is invariant, then
`F(eta)=F(A_(a(m))eta)->F(pi)`, proving item 4.  The compact set
`C_r(T)` generates the compact convex set (3.1), so Milman's converse to
Krein--Milman proves (3.2).  If every extreme point were `pi`, then
Krein--Milman would give `K_r(T)={pi}`, contrary to the assumed nonproduct
point.  QED.

There is also a quantified density statement.  Identify the quotient with
`Z^(r-1)` by anchoring role zero and let
`B_N=[-N,N]^(r-1)`.  For fixed `eta in P_r`, continuous `F`, and
`epsilon>0`, choose `R` so that

```text
osc(g)>R => |F(A_g eta)-F(pi)|<epsilon.               (3.4)
```

Then for every translate `h`,

```text
1/|B_N| sum_(g in h+B_N)|F(A_g eta)-F(pi)|
 <=epsilon+2||F||_infinity (2R+1)^(r-1)/(2N+1)^(r-1). (3.5)
```

Thus every invariant mean and every translated Følner average sees only
product.  A bad graph row can still visit a nonproduct extreme point on an
arbitrarily sparse sequence.  Convex averaging deletes exactly the datum
one is trying to preserve.

### 3.2 Finite-partition extremal selection

Let `P={P_e:e in E}` be a finite partition with positive atom law `nu`,
and let `p_eta` be its `r`-role law under `eta`.  Put `q=nu^r` and

```text
D_P(eta)=chi^2(p_eta||q)
 =sum_(z in E^r)(p_eta(z)-q(z))^2/q(z).               (3.6)
```

This is continuous and convex on the joining space.  If `eta!=pi`, a
common refinement of a rectangle which distinguishes them gives a `P`
with `D_P(eta)>0`.  Therefore `D_P` attains its maximum on `C_r(T)`; by a
Choquet representation and Jensen, a maximizing point may also be chosen
in `Ext(K_r(T)) subset C_r(T)`.

This is honest extremal selection on actual graph clusters.  It yields no
equality case.  The orbit of the maximizer still converges to product by
Lemma 2.2, and maximality supplies only the already known inequality
`D_P(A_a eta)<=max D_P`.

---

## 4. Singular components and tensor likelihood hardening

### Lemma 4.1 (canonical invariant Lebesgue split)

Every nonproduct `lambda in P_r` which is invariant under
`S=T^(times r)` has a unique decomposition

```text
lambda=a pi+(1-a)eta_s,       0<=a<1,
eta_s perpendicular pi,      (eta_s)_I=mu^I (I proper). (4.1)
```

#### Proof

Write `lambda=f pi+lambda_s`.  Uniqueness of Lebesgue decomposition makes
both terms `S`-invariant.  Since a mixing `T` has mixing finite Cartesian
powers, `pi` is `S`-ergodic; hence the invariant density `f` is the
constant `a`.  A nonproduct law has `a<1`.  Projecting
`lambda=a pi+(1-a)eta_s` to a proper face gives the last assertion.  QED.

Diagonal ergodic components of `lambda` also retain the proper faces.
Indeed, their projections decompose the ergodic invariant measure `mu^I`;
extremality of `mu^I` in the invariant-measure simplex forces the projected
component to equal `mu^I` almost surely, simultaneously for the finitely
many proper `I`.  What is lost is not the face condition but the unweighted
graph tag.

This distinction has an exact convex consequence.  If `lambda` is extreme
in `K_r(T)`, `0<a<1`, and its residual `eta_s` also belonged to `K_r(T)`,
then (4.1), with `pi in K_r(T)`, would contradict extremality.  Thus

```text
lambda extreme in K_r(T), 0<a<1 => eta_s notin K_r(T). (4.2)
```

Extremal selection therefore does not license residual selection.

For a nontrivial invertible mixing system, `mu` is atomless.  Consequently
every finite graph joining `Delta_v` is singular to `pi`: it is supported
on a measurable graph over any one coordinate, a `pi`-null set.  This is
true even for Bernoulli systems with `Delta_(v_m)->pi`.  Prelimit
singularity is therefore universal and carries no higher-order defect.

### Lemma 4.2 (pure-top finite likelihood)

For `lambda in P_r`, a finite partition as in (3.6), and

```text
L=p_lambda/q,                                         (4.3)
```

one has, for every proper role set `I`,

```text
E_q(L|z_I)=1.                                        (4.4)
```

Thus `L-1` lies in the pure top Hoeffding sector
`tensor_(i<r)L2_0(nu)`.  If `D=D_P(lambda)>0`, then

```text
L_N=product_(c=1)^N L(z^c),
1+chi^2(p_lambda^(tensor N)||q^(tensor N))=(1+D)^N.  (4.5)
```

#### Proof

Summing `p_lambda` over the omitted coordinates gives `q_I`, which is
exactly (4.4).  The product Hilbert-space Hoeffding decomposition then
kills every sector except the empty and full sets.  Independence across
copies gives

```text
E_(q^N)L_N^2=(E_q L^2)^N=(1+D)^N.                    (4.6)
```

QED.

### Theorem 4.3 (origin-preserving tensor hardening and its quantifiers)

If `Delta_(v_m)->lambda`, then for every fixed finite or countable copy set

```text
Delta_(v_m)^(tensor N)->lambda^(tensor N)             (4.7)
```

is the same graph row for `T^(tensor N)`.  Every proper role marginal
remains product.  If `lambda!=pi`, then on countably many copies

```text
lambda^(tensor N) perpendicular pi^(tensor N).        (4.8)
```

For a fixed detecting finite partition, let `p_m->p` be the cell laws of
`Delta_(v_m)` and `lambda`, let `q` be product, and set

```text
delta_m=d_TV(p_m,p),
alpha=sum_z sqrt(p(z)q(z))<1.                         (4.9)
```

Then

```text
d_TV(p_m^N,p^N)<=N delta_m,
d_TV(p^N,q^N)>=1-alpha^N.                            (4.10)
```

Consequently there are `N_k->infinity` and graph stages `m_k->infinity`
such that

```text
d_TV(p_(m_k)^(N_k),q^(N_k))->1.                      (4.11)
```

#### Proof

Identity (4.7) is obtained by regrouping role and copy coordinates.  For
(4.8), choose a bounded cell test whose expectation differs under
`lambda` and `pi`; the strong law for the iid copy cells gives disjoint
full-measure empirical-mean events.

The first inequality in (4.10) follows by coupling each copy optimally and
using the union bound.  For the second, use

```text
d_TV(P,Q)=1-sum_z min(P(z),Q(z))
          >=1-sum_z sqrt(P(z)Q(z)),                  (4.12)
```

and tensorization of Hellinger affinity.  Choose `m_k` so that
`N_k delta_(m_k)->0` and combine the triangle inequality with (4.10).
QED.

Thus a full-role finite classifier with graph probability tending to one
and product probability tending to zero is genuinely available.  It moves
with `N_k` and `m_k`.  On countably many copies the tail sigma-field is even
more rigid: iid empirical frequencies identify the entire cell law, so
`lambda^N` is singular to `eta^N` for every `eta!=lambda`.  In particular,
it is singular to every finite graph approximant `Delta_(v_m)^N`.  Weak
cylinder convergence in (4.7) and tail classification occur in opposite
orders.  Tensorization has not frozen a graph-stage test.

---

## 5. Markov kernels: exponential energy, constant maximal correlation

Split the roles into anchor `0` and coalition `Y=(1,...,r-1)`.  For
`lambda in P_r`, define

```text
K_lambda:L2(mu^(r-1))->L2(mu),
K_lambda g(x)=E_lambda(g(Y)|X_0=x).                   (5.1)
```

This is a Markov contraction with `K1=K^*1=1`.  If `g` depends on a strict
subset of the remote roles, the joint marginal of that subset with the
anchor is proper product, so

```text
K_lambda g=int g dmu^(r-1).                          (5.2)
```

Thus its centered part lives only on the full remote Hoeffding sector, and
`K_lambda` is the constant projection if and only if `lambda=pi`.

Put

```text
rho(lambda)=||K_lambda:L2_0(mu^(r-1))->L2_0(mu)||.    (5.3)
```

### Theorem 5.1 (exact tensor separation of norms)

For every finite `N`,

```text
rho(lambda^(tensor N))=rho(lambda).                  (5.4)
```

The same equality holds on countably many copies.  At a finite partition,
if `C` is the centered conditional matrix, then

```text
||C||_(HS)^2=chi^2(p||q),
||K^(tensor N)-P_constants||_(HS)^2=(1+D)^N-1,       (5.5)
```

whereas its operator norm on centered functions is always `rho(lambda)`.

#### Proof

Write each one-copy Hilbert space as `C1 direct_sum H_0`.  The `N`-copy
centered space is the orthogonal sum of sectors indexed by nonempty copy
sets `S`.  On sector `S`, the centered conditional operator is
`C^(tensor |S|)`, of norm `rho^|S|`.  Since `0<=rho<=1`, the largest is the
one-copy value `rho`.  Finite-copy conditional expectations approximate
every `L2` function on countably many copies, so the same upper and lower
bounds pass to the limit.

In the finite law, `L-1` is the integral kernel of `C`; its squared
`L2(q)` norm is both chi-square and the Hilbert--Schmidt norm.  The tensor
kernel is `L_N-1`, and Lemma 4.2 gives (5.5).  QED.

Likelihood hardening is therefore the growth of exponentially many
orthogonal copy sectors, not growth of a singular value.

At each full graph stage the situation is categorically different.  The
remote marginal

```text
gamma_m=(T^(v_1(m)),...,T^(v_(r-1)(m)))_*mu          (5.6)
```

is a singular graph law, not `mu^(r-1)`.  The coalition determines the
anchor, so the conditional map

```text
L2(gamma_m)->L2(mu)                                  (5.7)
```

is an isometry (indeed one remote coordinate already determines the
source).  The spaces `L2(gamma_m)` change with `m` and converge only at the
level of laws to the product-domain space in (5.1).  Treating (5.7) as a
norm-one sequence on one fixed `L2(mu^(r-1))` is a type error.

For finite alphabets, `rho=1` is attained if and only if the anchor and
coalition have a nonconstant deterministic common variable: equality in
conditional-expectation variance forces `g(Y)=h(X_0)` almost surely.  In
general spaces the supremum can equal one without being attained.  Even an
attained common variable is not productness; hard XOR is the basic stress.

---

## 6. The exact synchronized graph identity

Let `Delta` denote the full diagonal joining and anchor the row at zero, so

```text
Delta_(v_m)=A_(v_m)Delta->lambda.                    (6.1)
```

### Theorem 6.1 (synchronized return versus iterated product)

For every actual separated graph cluster,

```text
A_(-v_m)Delta_(v_m)=Delta                            (6.2)
```

at every stage, while

```text
lim_(m->infinity) lim_(l->infinity)
 A_(-v_m)Delta_(v_l)=pi.                             (6.3)
```

#### Proof

Equation (6.2) is the group identity.  For fixed `m`, continuity of the
fixed homeomorphism `A_(-v_m)` gives

```text
lim_l A_(-v_m)Delta_(v_l)=A_(-v_m)lambda.            (6.4)
```

The remote marginal of `lambda` is product and every `|v_i(m)|` tends to
infinity, so Lemma 2.1 sends (6.4) to `pi` as `m->infinity`.  QED.

The failure of interchange is quantitatively nonzero in every nontrivial
system.  Choose `A` with `0<mu(A)<1` and the fixed continuous rectangle
test (after probability-algebra approximation)

```text
Phi_A(eta)=eta(A^r).                                  (6.5)
```

Then

```text
Phi_A(A_(-v_m)Delta_(v_m))=mu(A),
Phi_A(A_(-v_m)lambda)->mu(A)^r,                       (6.6)
```

so the orbitwise discrepancy tends to

```text
mu(A)-mu(A)^r>0.                                     (6.7)
```

This proves that weak convergence of graph joinings is never uniform under
the synchronized inverse coordinate actions.  It is not merely that such
uniformity is unknown: it is false when `T` is Bernoulli and
`lambda=pi`.  For Bernoulli, every separated graph row converges to product
on fixed cylinders, while (6.2) and (6.7) remain exact.

The same distinction explains why a fixed full-coalition common spectral
channel cannot help.  In the iterated limit it is the fixed `K_lambda` and
Lemma 2.1 applies.  On the synchronized diagonal it is the moving
deterministic graph channel (5.7), whose inverse cancels before any limit.
Convexity does not justify exchanging these operations.

### Corollary 6.2 (the exact recurrence criterion)

If `eta in P_r` and some quotient-escaping `g_m` satisfied

```text
A_(g_m)eta->eta,                                     (6.8)
```

then `eta=pi` by Lemma 2.2.  Thus an origin theorem converting extremal
graph approach into recurrence of the *fixed limit* would prove product.
Actual origin gives approach of `Delta` to `lambda` and the synchronized
return (6.2), not recurrence of `lambda`; its translates instead converge
to product.

---

## 7. Exact finite stresses

### 7.1 Noisy parity/XOR

For signs `x=(x_0,...,x_(r-1))` and `|rho|<=1`, let

```text
p_rho(x)=2^(-r)(1+rho product_i x_i),
q(x)=2^(-r).                                         (7.1)
```

Summing over any omitted sign kills the perturbation, so every proper
marginal is fair product.  With `H=product_i x_i`,

```text
L=1+rho H,
chi^2(p_rho||q)=rho^2,
d_TV(p_rho,q)=|rho|/2.                               (7.2)
```

For the anchor-versus-remotes channel, every nonconstant remote Walsh
character is killed except full remote parity, which is sent to
`rho x_0`.  Therefore

```text
rho_max=|rho|.                                       (7.3)
```

For every finite `N`,

```text
chi^2(p_rho^N||q^N)=(1+rho^2)^N-1,
rho_max(p_rho^N)=|rho|.                              (7.4)
```

For `0<|rho|<1`, the countable tensor is singular to product but the
anchor/coalition deterministic sigma-field intersection is trivial: a
nonconstant common variable would give correlation one, contradicting the
countable version of (7.3).

Put iid `p_rho` letters at times `t in Z`.  Every proper collection of role
processes is a product of fair Bernoulli shifts, while the joint diagonal
shift is itself Bernoulli and hence mixing and ergodic.  Its joining is an
extreme invariant probability measure.  For `0<rho<1`, the one-letter law
is the nonextreme mixture `(1-rho)q+rho p_1`, but its iid time lift is not
the corresponding global mixture; fresh choices at every time make it
ergodic.  Thus diagonal ergodicity/extremality does not harden the finite
Markov kernel.

At `rho=1`, the XOR law is uniquely exposed in the proper-product face by
maximizing `E H`: equality forces `H=1` almost surely and the proper face
determines the law.  It is still nonproduct.  None of these iid process
joinings is a separated graph cluster of its Bernoulli coordinate
automorphism, which mixes of all orders.

### 7.2 Finite affine pairwise-independent laws

Let `q` be a prime power and let `A,B` be independent uniform elements of
`F_q`.  The variables

```text
X_t=B+tA                                               (7.5)
```

are pairwise independent for distinct `t`, because the corresponding two
linear forms are invertible.  Three distinct roles satisfy one affine
relation.  After an invertible change of variables, use the hard law

```text
h=Law(A,B,A+B)                                       (7.6)
```

and its full-support softening

```text
p_theta=(1-theta)q^(-3)+theta h,       0<=theta<=1.   (7.7)
```

Every pair marginal is uniform product, and with
`R={z=a+b}`,

```text
L=1+theta(q 1_R-1),
chi^2(p_theta||product)=theta^2(q-1),
d_TV(p_theta,product)=theta(1-1/q).                  (7.8)
```

For every centered `f:F_q->C`,

```text
E(f(A)|B=b,Z=z)=theta f(z-b),                         (7.9)
```

so maximal correlation is exactly `theta`, unchanged by tensor powers.
At `theta=1`, the relation indicator uniquely exposes the hard affine law
inside the pairwise-independent face.  Iid time lifts again give finite
alphabet Bernoulli, hence mixing and extreme, process joinings.

For arity greater than three, the two-seed affine family is only pairwise
independent, not proper-face product; it is a stress specifically against
the false shortcut “pairwise independent implies product.”  The parity
family (7.1) supplies every proper face at arbitrary arity.

### 7.3 Primitive finite-state processes with an arbitrarily remote spike

The preceding soft laws are not merely static.  Fix `N>=1` and
`0<rho<1`.  Define a stationary binary process by the order-`2N`
transition

```text
P(X_(t+2N)=s | X_t,...,X_(t+2N-1))
   =(1+rho s X_t X_(t+N))/2.                          (7.10)
```

The state chain on `{-1,1}^(2N)` shifts left and appends `s`.  Its uniform
law is stationary.  Indeed, for a target word `y`, the two incoming words
differ only in their first sign `a`, and

```text
sum_(a=+-1)(1+rho y_(2N-1)a y_(N-1))/2=1.            (7.11)
```

Every allowed append has positive probability.  Appending the `2N`
symbols of any target word reaches it from any source word, so the chain is
irreducible; the all-plus word has a self-loop, so it is aperiodic.  The
two-sided Markov shift is therefore invertible and mixing (indeed its
primitive finite transition matrix gives mixing of all orders).

The uniform state makes `X_t,...,X_(t+2N-1)` iid fair.  From (7.10),

```text
E X_t X_(t+N) X_(t+2N)=rho,                          (7.12)
```

and the full triple law at the actual graph row `(0,N,2N)` is exactly
`p_rho` from (7.1).

There is an exact affine version on `F_q`:

```text
P(X_(t+2N)=z | state)
 =(1-theta)/q+theta 1_{z=X_t+X_(t+N)}.                (7.13)
```

Summing over the incoming first symbol gives one, so the uniform
`2N`-word law is stationary.  Full noise makes the de Bruijn chain
primitive, and the triple law at `(0,N,2N)` is exactly (7.7).

Hence, for every arbitrarily large gap, an actual graph correlation of an
invertible finite-state all-orders-mixing system realizes the complete
noisy-parity or noisy-affine finite ledger.  The system depends on `N`.
No uniform estimate depending only on the gap, no finite list of graph
identities, and no one-partition extremal theorem can prove the target.
The target asks for one fixed `T`, fixed observables, and infinitely many
escaping rows; the finite construction deliberately does not cross that
quantifier.

All identities in Sections 7.1--7.3 are checked with exact rational
arithmetic in `verify_r618_extremal_joining.py`.

---

## 8. False implications and theorem-strength classification

The following proposed lemmas are false.

| Proposed implication | Exact obstruction |
|---|---|
| extreme or exposed proper-product joining `=>` product | hard XOR and hard affine laws are exposed; their iid lifts are mixing and ergodic |
| diagonal ergodicity `=>` hard one-letter kernel | iid noisy XOR/affine is ergodic while the finite kernel has norm `<1` |
| singular joint law `=>` deterministic common data | countable noisy XOR is singular to product, has maximal correlation `|rho|<1`, and has trivial common sigma-field |
| tensor likelihood hardening `=>` a growing Markov singular value | (5.4)--(5.5): Hilbert--Schmidt energy grows exponentially while operator norm is constant |
| a singular graph prelimit selects a singular limiting component | every atomless graph joining is singular even when Bernoulli graph rows converge to product |
| synchronized graph return `=>` nonproduct fixed limit or recurrence | (6.2) holds in every system; both iterated limits are product and Bernoulli has `lambda=pi` |
| finite graph origin plus arbitrarily large gaps `=>` small top defect uniformly over mixing systems | the primitive recurrences (7.10) and (7.13) have fixed defect at any prescribed gap |
| an ergodic or singular component automatically retains graph origin | proper faces survive component selection, but only weighted/conditional graph approximants are automatic |

Two statements remain conditional, not proved.

* “Every nonproduct extreme point of the actual graph hull is impossible”
  is simply a reformulation of the desired order descent after Theorem 3.1;
  ambient extremality and all available convex dynamics do not prove it.
* An operation which made a fixed nonproduct graph cluster recurrent under
  quotient escape would prove product by Corollary 6.2.  Weak graph origin
  supplies the opposite ledger (6.2)--(6.3), and orbit-uniform convergence
  is outright false even in the Bernoulli case.

The strongest unconditional result of this report can be summarized as
follows.

### Theorem 8.1 (extreme hardening with a transient limit)

Under a least-order failure, one may choose a nonproduct extreme point
`lambda_*` of the closed convex hull of actual separated graph clusters.
For a finite partition detecting it and every `N`, the same row on
`T^(tensor N)` gives an actual graph cluster with chi-square value
`(1+D)^N-1`; countably many copies give an unweighted singular graph
cluster.  Nevertheless:

```text
every quotient-escaping translate of lambda_* tends to pi;
every invariant barycenter of its graph hull is delta_pi;
the anchor/coalition maximal correlation is unchanged by tensoring;
the synchronized inverse graph return is Delta, while the iterated value is pi.
                                                               (8.1)
```

Every assertion in (8.1) is exact and compatible.  What remains is a new
one-fixed-source theorem converting the moving full-role information into
a fixed proper-role observable or a recurrence of the fixed limit.  No
convex, likelihood, singular-component, tensor, or fixed-kernel operation
established here supplies that conversion.  Therefore this mechanism is a
sharp structural/no-go result, not a proof that twofold mixing implies
mixing of all orders.

