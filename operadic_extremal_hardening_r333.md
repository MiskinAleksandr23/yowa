# R-333 — Operadic extremization, replica information, and the fixed-arity origin barrier

## 0. Scope and exact verdict

Let `r=s+1>=3` be a least possibly failed order, let `T` be mixing of
every order below `r`, and let

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),       y in X^s,              (0.1)
```

be a nonproduct pairwise-separated off-diagonal cluster joining whose
proper marginals are product.  The purpose of this note is to test a
specific soft-to-hard proposal:

1. retain only operations which preserve an unweighted graph origin;
2. compactify all conditional-replica and operadic depths at once;
3. maximize a continuous normalized defect;
4. use same-marked-row recursion to turn the maximizer into a
   multiplicative-domain, hard-Latin channel.

The compactification and a continuous normalized defect can both be made
completely explicit.  Conditional forward replication also gives a
genuine strict statistical hardening.  The proposed extremal conclusion
nevertheless does not follow.  The exact failure is a type/origin failure,
not a lack of a useful scalar inequality.

* For every `N`, the conditional star

  ```text
  lambda^[N](dx,dy^1,...,dy^N)
   =mu(dx) product_(j=1)^N kappa_x(dy^j)                    (0.2)
  ```

  is an honest ordinary separated graph cluster of `T`, at arity
  `1+sN`.  This is the R-235 same-anchor theorem.
* The graph of all finite stars has a canonical compact coordinatewise
  closure.  Every coordinate of every boundary point still has an
  ordinary graph-cluster origin, and the row-deletion maps remain
  projectively consistent.
* For fixed binary root and remote tests, the normalized explained
  variance

  ```text
  d_N=Var(E(1_A(X)|1_B(Y^1),...,1_B(Y^N)))
      /Var(1_A(X))                                      (0.3)
  ```

  is a continuous finite-coordinate functional.  A uniformly weighted
  sum of the `d_N` is continuous on the compact star hull.
* If `q(x)=kappa_x(B)` is nonconstant and
  `A={q>t}` for a non-atomic threshold, then

  ```text
  d_N increases to 1.                                  (0.4)
  ```

  Thus the licensed finite stars really do harden the binary statistical
  experiment.
* This hardening is not a self-map of the fixed-`r` graph-cluster class.
  It raises the number of physical roles from `r` to `1+sN`; the new
  joining contains the old nonproduct `r`-joining as a proper marginal.
  Reblocking the `N` rows into `s` superroles makes the remote-only proper
  marginal nonproduct.  Hence neither presentation is a least-order
  proper-product joining, and the typed Latin/medial endpoint cannot be
  applied.
* Tensor powers preserve graph origin but do not strictly harden maximal
  correlation.  Operadic tree composition contracts every strict norm.
  The genuine complete-slab depth shift preserves the old posterior square
  exactly.  A likelihood-square transform can amplify noisy parity, but
  generically destroys proper marginals and, even in parity, is a weighted
  conditional collision rather than an unweighted graph operation.
* The conditional-replica map is not weakly continuous.  Deterministic
  graph couplings converging to product give an exact discontinuity: their
  relative squares retain a repeated output, whereas the relative square
  of the product has independent outputs.  The full infinite-tail hardness
  functional is also discontinuous; noisy parity with coefficient
  `rho->0` is an explicit all-depth example.

Consequently there are two mutually exclusive safe choices.  Maximizing a
one-line defect on the compact fixed-`r` class retains a genuine graph
maximizer, but replication leaves that class.  Maximizing a functional on
the compact all-depth closure permits the replica coordinates, but the
maximizer need not retain the same-row conditional-replica tag.  No
licensed self-map has been found which both stays in the fixed-`r` class
and strictly increases every soft top channel.  The missing map would
already be an order-lowering theorem.

---

## 1. The genuine fixed-arity graph class

For an integer `k>=2` and a tuple `n=(n_0,...,n_(k-1))`, write

```text
Delta_n=(x |->(T^(n_0)x,...,T^(n_(k-1))x))_*mu,
sep(n)=min_(i!=j)|n_i-n_j|.                            (1.1)
```

Let `C_k(T)` be the set of all ordinary weak limits

```text
Delta_(n(m))->zeta,       sep(n(m))->infinity.         (1.2)
```

The topology is the one determined by a fixed countable `T`-invariant
generating algebra.  It is compact metrizable.  Indeed, the space of
couplings with fixed one-coordinate marginals is compact, and a diagonal
choice of one sufficiently separated row from each of a convergent
sequence of cluster points proves closedness.  This compactness does not
require mixing of orders below `k`; those hypotheses are used only to
identify proper marginals.

At the least failed order, every `lambda in C_r(T)` has

```text
(pi_I)_*lambda=mu^I             for every proper I subset [r]. (1.3)
```

Disintegrate it as in (0.1).  Then every proper marginal of `kappa_x` is
the corresponding product marginal for almost every `x`, while the map
`x |-> kappa_x` is nonconstant when `lambda` is nonproduct.

### Proposition 1.1 (licensed finite conditional stars)

For every `N>=1`, the law `lambda^[N]` in (0.2) belongs to

```text
C_(1+sN)(T).                                           (1.4)
```

Moreover one may realize it by physical times

```text
0, p_i(m_j)       (1<=i<=s, 1<=j<=N)                 (1.5)
```

whose minimum pairwise gap tends to infinity.

#### Proof

Choose one separated marked row `p(m)` realizing `lambda`, normalized by
`p_0(m)=0`.  Use `N` independently chosen scales in the ordered Hamming
grid.  At every chosen order of the scale limits, the projection to the
common center and the `N` arms has law

```text
mu(dx) product_(j=1)^N kappa_x(dy^j).                 (1.6)
```

At the `j`th scale choice impose that its within-row gaps and its distances
from all previously chosen times exceed the stage.  A diagonal choice on a
countable determining family converts the nested limit into one ordinary
sequence and proves (1.4)-(1.5).  This is exactly the conditional-iid star
part of R-235.  No relative square of limiting measures is inserted at a
finite graph stage.  QED.

The arity in (1.4) is essential.  The operation in Proposition 1.1 is
origin-preserving, but it is not an endomorphism of `C_r(T)`.

---

## 2. A compact all-depth graph-star hull

Put

```text
J_N=C_(1+sN)(T).                                       (2.1)
```

Each `J_N` is compact.  Define the actual conditional-star locus

```text
G_star(T)=
 { (lambda,lambda^[1],lambda^[2],...):lambda in C_r(T) }
 subset C_r(T) times product_(N>=1) J_N,               (2.2)
```

and its coordinatewise closure

```text
K_star(T)=closure(G_star(T)).                          (2.3)
```

### Theorem 2.1 (compact graph-coordinate closure)

`K_star(T)` is compact metrizable.  If

```text
z=(lambda,zeta_1,zeta_2,...) in K_star(T),             (2.4)
```

then every `zeta_N` is an ordinary pairwise-separated graph cluster of
`T`, and the row-deletion identities hold:

```text
(drop the last complete row)_*zeta_(N+1)=zeta_N.      (2.5)
```

Every actual point additionally satisfies the conditional-iid identity

```text
zeta_N=mu(dx)kappa_x^(tensor N)(dy^1...dy^N).         (2.6)
```

Identity (2.6) is not part of the automatic conclusion for an arbitrary
boundary point of (2.3).

#### Proof

Compactness follows from Tychonoff compactness of the countable product and
closedness in (2.3).  Membership `zeta_N in J_N` is retained because each
`J_N` is closed.  Equation (2.5) holds on the actual locus and is equality
under a fixed continuous coordinate projection, so it passes to the
closure.  Formula (2.6) is the definition of the actual locus.  The fact
that it cannot simply be passed through weak limits is proved by the exact
discontinuity in Section 7.  QED.

Theorem 2.1 is the strongest compact class obtained without silently
declaring conditional relative products continuous.  It preserves an
ordinary graph tag separately at every finite arity.  What can be lost at
the boundary is the assertion that all coordinates came from the
disintegration of the first coordinate with one common marked-row
construction.

There is a corresponding compact closure for complete R-109 Hamming
hierarchies.  The same warning remains: recursive graph evaluation has a
moving input measure, so coordinatewise weak convergence does not give a
uniform estimate for the moving graph tests.  Closing the locus preserves
every fixed finite-depth cluster coordinate, but a same-marked-row
transition is additional data, not a continuous identity of the joining
coordinates alone.

---

## 3. A continuous normalized replica defect

Fix measurable sets

```text
A subset X,       0<a=mu(A)<1,
B subset X^s.                                             (3.1)
```

On a law `zeta_N` of `(X,Y^1,...,Y^N)`, put

```text
Z=1_A(X),       W_j=1_B(Y^j).                          (3.2)
```

For `w in {0,1}^N`, let

```text
p_w=zeta_N(W=w),
c_w=zeta_N(Z=1,W=w)-a p_w.                            (3.3)
```

Define, with `0/0=0`,

```text
d_N(zeta_N)
 =1/(a(1-a)) sum_(w in {0,1}^N) c_w^2/p_w.           (3.4)
```

### Proposition 3.1 (continuity and equality cases)

The functional `d_N` is continuous on `J_N`, takes values in `[0,1]`, and

```text
d_N
 =Var(E(Z|W_1,...,W_N))/Var(Z).                       (3.5)
```

Moreover

```text
d_N=0  iff Z is independent of (W_1,...,W_N),
d_N=1  iff Z is measurable from (W_1,...,W_N).        (3.6)
```

#### Proof

On the atom `W=w`, the conditional mean of `Z-a` is `c_w/p_w`; summing its
squared norm gives (3.5).  Orthogonal projection bounds the numerator by
`Var(Z)` and gives the two equality cases.

For continuity, note that

```text
|c_w|=p_w|P(Z=1|W=w)-a|<=p_w.                        (3.7)
```

Hence `c_w^2/p_w<=p_w`, so the summand extends continuously by zero at
`p_w=0` on the probability-simplex domain.  There are finitely many atoms.
QED.

Choose positive weights `omega_N` with `sum_N omega_N=1`, for example
`omega_N=2^(-N)`, and put on `K_star(T)`

```text
Phi_(A,B)(z)=sum_(N>=1) omega_N d_N(zeta_N).           (3.8)
```

### Corollary 3.2 (continuous compact defect)

`Phi_(A,B)` is continuous on `K_star(T)`.  Its series converges uniformly,
and

```text
Phi_(A,B)=1  iff d_N=1 for every N.                   (3.9)
```

This supplies the requested continuous normalized defect.  It is deliberately
finite-partition based.  Full multiplicative-domain hardness is not a
continuous property in the weak joining topology; Section 7 gives the
exact graph sequence proving that fact.

---

## 4. Exact statistical hardening along licensed stars

Return to an actual point generated by (0.1), and define

```text
q(x)=kappa_x(B).                                       (4.1)
```

Under `lambda^[N]`, conditional on `X=x`, the variables `W_j` are iid
Bernoulli with parameter `q(x)`.

### Theorem 4.1 (replica martingale limit)

For every `A`,

```text
d_N(lambda^[N]) is nondecreasing in N,                (4.2)

lim_(N->infinity)d_N(lambda^[N])
 =Var(E(1_A(X)|q(X)))/(a(1-a)).                       (4.3)
```

If `q` is nonconstant, choose `t in (0,1)` with

```text
mu(q=t)=0,       0<mu(q>t)<1,                         (4.4)
```

and put `A={q>t}`.  Then

```text
d_N(lambda^[N])->1.                                  (4.5)
```

If `d_1<1`, some finite replica depth has strictly larger defect than
`d_1`.

#### Proof

The sigma-fields generated by `W_1,...,W_N` increase, so the squared norm
of the conditional expectation in (3.5) is nondecreasing.  The conditional
strong law gives

```text
N^(-1)sum_(j<=N)W_j ->q(X)                            (4.6)
```

almost surely.  Conversely, conditional on `q(X)`, the law of the entire
binary sample sequence depends on `X` only through `q(X)`.  Hence

```text
E(1_A(X)|W_1,W_2,...)=E(1_A(X)|q(X)).                 (4.7)
```

The martingale convergence theorem proves (4.3).  Under (4.4), `1_A` is a
function of `q`, so the right side of (4.3) is one.  If every finite value
equalled `d_1<1`, its limit could not be one.  QED.

### Lemma 4.2 (a binary full-coalition witness always exists)

If `lambda` is nonproduct, there is a measurable `B subset X^s` for which
`q(x)=kappa_x(B)` is nonconstant.  It may be chosen from a fixed countable
generating algebra of `X^s`.

#### Proof

If `kappa_x(B)` were constant for every set in a countable determining
algebra, then `kappa_x=mu^s` almost everywhere by the monotone class
theorem, making `lambda=mu^(s+1)`.  QED.

Because every proper marginal of `kappa_x` is constant product, a
nonconstant witness `B` cannot be measurable in a proper remote coalition.
Thus (4.5) is genuine full-role response information.

Theorem 4.1 is a real hardening theorem, not merely a subsequence or
Cesaro statement.  Its limitation is what object has been hardened: the
experiment consisting of a common anchor and an increasing number of
complete remote rows.

---

## 5. Why replica hardening is not a fixed-`r` self-map

Let `N>=2`.  The law `lambda^[N]` has `1+sN` physical coordinates.  For
every `j`, its marginal on `(X,Y^j)` is exactly `lambda`, hence is
nonproduct.  It follows immediately that `lambda^[N]` does not have product
proper marginals at its physical arity.

One can try to restore `r` roles by grouping the replicas rolewise:

```text
R_i=(Y_i^1,...,Y_i^N),       1<=i<=s.                (5.1)
```

The resulting law has role spaces `X,X^N,...,X^N`, so it is not a
self-joining of one common system.  More decisively, its marginal after
deleting the anchor is

```text
rho_N(dy^1...dy^N)
 =int kappa_x^(tensor N)(dy^1...dy^N)dmu(x).          (5.2)
```

### Proposition 5.1 (remote reblocking retains the old defect)

If `lambda` is nonproduct, then `rho_N` in (5.2) is not
`(mu^s)^(tensor N)` for every `N>=2`.

#### Proof

Choose `B` from Lemma 4.2 and put `q(x)=kappa_x(B)`.  Under `rho_2`,

```text
P(Y^1 in B,Y^2 in B)=int q(x)^2dmu(x),                (5.3)
```

whereas under `(mu^s)^(tensor 2)` the same probability is

```text
(int q(x)dmu(x))^2.                                  (5.4)
```

Their difference is `Var(q)>0`.  Projection gives the assertion for every
`N>=2`.  QED.

Thus deleting the root superrole leaves a nonproduct proper marginal.  The
reblocked star is not an `r`-fold proper-product joining and is not a point
of the compact class over which a least-order top defect is maximized.

Padding the root to an `X^N` role does not repair the type.  The required
root law would be the diagonal `(X,...,X)`, not `mu^N`, while graph clusters
of `T^(times N)` have product one-role marginal `mu^N`.  Replacing the
diagonal root by independent roots changes conditional replicas into the
ordinary tensor power and loses the shared anchor.

### Corollary 5.2 (maximality gives no reverse inequality)

Let `lambda_*` maximize a continuous one-line defect on `C_r(T)`.  It is
possible, and in the soft response-minimal case inevitable, that

```text
d_N(lambda_*^[N])>d_1(lambda_*).                      (5.5)
```

This does not contradict maximality, because the left side is a functional
on `C_(1+sN)(T)` and its law has nonproduct proper marginals.  There is no
point of `C_r(T)` supplied by (5.5) whose one-line defect equals the left
side.

This is the exact missing arrow in the proposed extremal proof.  Calling
the `N` complete rows one remote variable suppresses the failed
remote-only marginal (5.2); it does not remove it.

---

## 6. Audit of every proposed amplifier

### 6.1 Tensor powers

Finite tensor powers are licensed:

```text
lambda^(tensor M) in C_r(T^(times M)).                (6.1)
```

They use `M` independent anchors, not one common anchor.  Let `K` be the
anchor-to-coalition conditional operator and let

```text
beta=||K||_(L2_0->L2_0).                              (6.2)
```

The Hoeffding decomposition over the copy index makes `K^(tensor M)` act
on the nonempty copy block `J` with norm at most `beta^|J|`.  Therefore

```text
||K^(tensor M)||_(centered)=beta.                     (6.3)
```

The single-copy block attains the supremum when the norm is attained and
approximates it otherwise.  Hence tensoring never strictly increases
maximal correlation.  Restricting to a tensor using every copy gives the
smaller coefficient `beta^M`.

For noisy parity, the exact strict value `beta=|rho|<1` remains unchanged
under every finite and countable tensor power, and the deterministic
anchor/coalition intersection remains trivial.  The chi-square quantity
grows, but after normalization by the hard parity capacity its ratio tends
to zero, as in R-323.  Tensoring therefore supplies no universal
hard-endpoint functional.

### 6.2 Operadic tree composition

Let

```text
A:H_0^(tensor s)->H_0,       ||A||=beta<=1            (6.4)
```

be the pure top channel.  The licensed independently scaled depth-`k`
tree has channel `A_[k]` and

```text
||A_[k]||<=beta^(1+s+...+s^(k-1)).                   (6.5)
```

Thus every strict norm is contracted, not amplified.  When `beta=1` is
unattained, R-096's shifted-level Bernoulli channel shows that a nonzero
all-depth tail may survive without a deterministic common factor.  Tree
origin raises arity but does not produce a one-line multiplicative-domain
vector.

### 6.3 Complete-slab depth shift

At R-109 depth `d`, let `C_d` be the target-slab cochannel and
`P_d=C_d^*C_d`.  For every persistent face embedding `J_d`, the genuine
forward and adjoint same-row identities give

```text
P_dJ_d=J_dP_(d-1).                                    (6.6)
```

Consequently, for every persistent centered observable `f`,

```text
<J_df,P_dJ_df>=<f,P_(d-1)f>.                          (6.7)
```

The complete-slab depth operation copies the one-line explained variance
exactly.  It does not replace one remote row by independent conditional
replicas.  The inverse-limit lazy Gibbs operator of R-319 iterates `P`,
whereas interlevel recursion copies `P` once; identifying the two already
forces `P=I`.

### 6.4 Likelihood powers

At a finite quantization, write the proper-product law as

```text
p=qL,       L=1+h,       E_q(h|every proper role set)=0. (6.8)
```

The normalized likelihood-square transform is

```text
E_2(p)=q L^2/E_q(L^2).                                (6.9)
```

For a proper role set `I`, its marginal density is

```text
E_q(L^2|X_I)/E_q(L^2)
 =[1+E_q(h^2|X_I)]/[1+E_q(h^2)].                     (6.10)
```

The linear term disappears, but the conditional square need not be
constant.  Therefore (6.9) generically destroys the proper-product
marginals.

In the binary noisy-parity family, `h=rho H` and `H^2=1`, so the exceptional
constant-square identity gives

```text
E_2(p_rho)=p_(2rho/(1+rho^2)).                        (6.11)
```

This strictly amplifies `|rho|` for `0<|rho|<1`.  It is nevertheless not a
licensed graph operation.  Formula (6.9) is nonlinear reweighting by the
full tuple likelihood.  Realizing it by two rows requires a conditional
collision or a relative square and then conditioning on a full-row event.
Neither operation belongs to the R-323 graph closure ledger, and the root
marginal also changes unless a special constant normalizer is proved.

Thus even the one explicit universally attractive amplifier works only in
a constant-modulus model and loses unweighted graph provenance.

### 6.5 Factors and independent role noise

Factors and independent rolewise stochastic channels preserve graph
origin, possibly after adjoining Bernoulli noise.  Every standard
information or maximal-correlation defect obeys data processing under
these operations.  They can only decrease the defect.  Equality is
sufficiency for the chosen binary experiment, not deterministic
anchor/coalition recovery.

---

## 7. Exact discontinuity of conditional replication and hardness

The failure of relative replication to be a compact graph operation can be
seen already in two coordinates.

Let `T` be a nontrivial mixing automorphism of a nonatomic standard
probability space, and put

```text
gamma_n=(x |->(x,T^n x))_*mu.                         (7.1)
```

Then

```text
gamma_n ->mu tensor mu.                               (7.2)
```

Disintegrating over the first coordinate and taking two conditionally iid
outputs gives

```text
Rep_2(gamma_n)=Law(X,T^nX,T^nX).                      (7.3)
```

Choose a finite partition `P={A_1,...,A_l}` with at least two positive
atoms and define

```text
K(y,y')=sum_j 1_(A_j)(y)1_(A_j)(y').                 (7.4)
```

For every `n`,

```text
int K dRep_2(gamma_n)=1.                              (7.5)
```

Every weak cluster limit of (7.3) therefore has equal second and third
`P`-names almost surely.  On the other hand,

```text
Rep_2(mu tensor mu)=mu^(tensor 3),
int K dmu^(tensor 3)=sum_j mu(A_j)^2<1.               (7.6)
```

### Proposition 7.1 (relative products are not weakly continuous)

The map

```text
gamma |->gamma tensor_(first coordinate) gamma        (7.7)
```

is not weakly continuous, even along deterministic graph couplings
converging by ordinary twofold mixing.

This example also explains why R-235 uses different ordered scales.  If
one replicas a finite graph kernel first, its outputs coincide.  If one
first takes the graph-to-kernel limit and then chooses independently far
scales, the outputs are conditionally iid.  Exchanging these operations is
exactly the unlicensed continuity assertion.

There is a second discontinuity at infinite depth.  On signs, for
`0<=rho<1`, let

```text
P_rho(A=a,Y=y)
 =2^(-(s+1))(1+rho a product_(i=1)^s y_i),            (7.8)
```

and conditionally replicate the remote row countably many times.  Put

```text
W_j=product_(i=1)^sY_i^j.                             (7.9)
```

For every `rho>0`, the strong law for the iid BSC outputs `W_j` recovers
`A`, so

```text
Var(E(A|W_1,W_2,...))/Var(A)=1.                       (7.10)
```

At `rho=0`, the entire sequence is independent of `A`, and the same value
is zero.  Nevertheless, as `rho->0`, every fixed finite-depth star law
converges to its `rho=0` law.  Hence the infinite-tail hardening functional
is not continuous in the projective finite-cylinder topology.

The noisy-parity hierarchy has proper product marginals at one row and
satisfies every abstract conditional-iid replica identity.  Its stationary
iid process lift is Bernoulli.  It is not asserted to be an off-diagonal
cluster hierarchy of one mixing `Z`-automorphism.  Its role here is exact:
it defeats a compactness argument after the same-row graph tag has been
discarded.

Finally, full multiplicative-domain hardness itself is not weakly closed.
Every `gamma_n` in (7.1) is a deterministic graph channel with posterior
square `I`, whereas its limit is the product channel with only scalar
multiplicative domain.  Therefore no weakly continuous scalar functional
on the whole joining space can take one distinguished value on every hard
graph channel and a strictly different value on the product channel.
Finite-partition defects such as (3.4) are continuous precisely because
their equality case is only a fixed finite decoding statement.

---

## 8. The compactness/extremality dichotomy

The preceding results can be summarized as two legitimate, but
incompatible, extremal schemes.

### Scheme A: fixed arity

Choose a finite one-line defect and maximize it on `C_r(T)`.  Compactness
gives an honest `lambda_* in C_r(T)` and retains its separated graph row.
Every licensed endomorphism of this fixed class in the present ledger is a
translation, permutation, or factor/noise data-processing map.  None
strictly increases every soft channel.  Conditional replication leaves
the class by Proposition 5.1.

### Scheme B: all depths

Use `K_star(T)` and the continuous functional (3.8).  This retains an
ordinary graph-cluster tag at every finite coordinate and permits compact
maximization.  However the actual conditional-star locus is governed by a
relative-product/disintegration relation which is not weakly continuous.
An extremal point of `K_star(T)` need not satisfy (2.6), and no Choquet
argument restores it.  Restricting to the actual locus restores (2.6) but
removes the compactness needed to guarantee a maximizer of an all-depth
functional.

Even at an actual point, the scalar increase (4.5) occurs between different
arity coordinates.  There is no origin-preserving self-map

```text
Psi:C_r(T)->C_r(T)                                    (8.1)
```

whose one-line experiment is the old conditional `N`-replica experiment.
Such a map would have to delete the nonproduct remote marginal (5.2) while
retaining its extra information.  That is precisely an order-lowering
operation, not a compactness consequence.

### Proposition 8.1 (no extremal equality from the licensed arrows)

For the operations audited in Section 6, maximality of a continuous
fixed-arity defect yields at most

```text
D(Phi(lambda_*))<=D(lambda_*).                        (8.2)
```

for factors/noise, equality for translations and depth copying, or a
comparison in a different compact class for tensoring and replication.
No operation supplies the reverse inequality in the same class with
strictness away from the multiplicative domain.

#### Proof

Factors and independent noise obey data processing.  Translations and role
permutations are isomorphisms.  Equation (6.7) proves equality for the
persistent complete-slab channel.  Equations (6.1) and (1.4) change the
system or arity.  Likelihood powers are not licensed and generically leave
the proper-product class by (6.10).  These exhaust the closure ledger under
consideration.  QED.

This proposition does not assert that no unknown origin-sensitive
operation exists.  It identifies exactly what that operation must do: turn
shared-anchor information from higher arity into a fixed-`r` proper-product
graph cluster without conditioning, weighting, repeating a physical time,
or changing the one-role marginal.

---

## 9. Interaction with the hard typed endpoint

Suppose, hypothetically, that one of the statistical replica experiments
becomes finitely hard:

```text
1_A(X)=D(W_1,...,W_N) almost surely.                  (9.1)
```

This does not yet give the hard typed sector used by R-306/R-321.

1. The decoder in (9.1) uses `N` complete coalitions, not one copy of every
   complementary role.
2. The physical joining has the old nonproduct `lambda` as a proper face.
3. The rolewise reblocking has the nonproduct remote face (5.2).
4. The decoder need not provide parastrophic recovery of every role.
5. Even after passing to all response factors, no shared external
   rectangle aligns the different role codings.

Consequently the finite typed closure and countable horn theorems of
R-321/R-326 cannot be invoked.  Those theorems begin after a hard
one-line, all-orientations factor has been obtained.  Replica hardening
has produced a different object.

Conversely, the R-319 complete-slab recursion stays in the correct typed
object but conserves the one-line soft posterior.  The two constructions
therefore miss each other in opposite directions:

```text
conditional stars:  increase information, lose fixed-r proper faces;
complete slabs:      retain fixed-r typing, copy the soft posterior.     (9.2)
```

Bridging (9.2) is the exact central soft-to-hard compatibility problem.

---

## 10. Quantifier, convergence, and origin audit

1. Every physical star in Proposition 1.1 is realized by one ordinary
   sequence with all `1+sN` time differences tending to infinity.  Nested
   limits are diagonalized before the conclusion is stated.
2. The construction allows signed and interlaced original rows.  Only
   absolute differences enter the separation choice.
3. The least-order hypothesis is used only for proper product marginals of
   `lambda`; no higher-order mixing is used for the star coordinates.
4. `N` is fixed before its ordinary graph cluster is selected.  The
   countable star is an inverse-limit experiment, not a finite separated
   tuple.
5. The functionals in Section 3 depend on finitely many measurable cells.
   Their continuity is literal finite-simplex continuity, including
   zero-probability output atoms.
6. The tail limit in Theorem 4.1 is ordinary martingale convergence.  It is
   not promoted to a continuous compact functional.
7. Tensor powers use independent anchors.  Conditional replicas use one
   shared anchor.  They are never interchanged.
8. The remote-only marginal (5.2) is checked explicitly; grouping variables
   does not silently restore the proper-product hypothesis.
9. The likelihood-square calculation distinguishes algebraic positivity
   from unweighted graph provenance.  No weighted joining is called a
   cluster joining.
10. The discontinuity example uses a fixed mixing automorphism and literal
    deterministic graph couplings.  It is not a proposed counterexample to
    multiple mixing.
11. No ergodic component, relative square, or rolewise interactive
    distillation is used as a licensed operation.
12. The noisy-parity hierarchy is labeled as an abstract stationary stress,
    not as a graph realization.

---

## 11. Registry ledger

### Proposed mechanism

Maximize a continuous normalized top defect inside a compact inverse-limit
class of same-row graph clusters, then use conditional replication,
tensoring, or likelihood powers to strictly increase every nonhard channel.
Extremality would force a multiplicative-domain endpoint, after which the
typed alignment machinery would finish.

### Strongest rigorous positive result

The compact graph-coordinate star hull `K_star(T)` and the continuous
normalized defect `Phi_(A,B)` are constructed explicitly.  For every
actual nonproduct cluster there is a binary full-coalition response query
whose licensed finite conditional stars satisfy

```text
d_N ->1.                                               (11.1)
```

Every finite star retains an ordinary unweighted off-diagonal origin.

### Exact failed arrow

Conditional replication is origin-preserving only after raising arity from
`r` to `1+sN`.  Its remote-only proper marginal is nonproduct, so it cannot
be reblocked into the fixed-`r` proper-product class.  The relative-product
map needed to regard it as a continuous self-operation is itself
discontinuous on deterministic graph couplings.  Compact closure retains
the finite graph coordinates but may lose their common conditional-iid
disintegration tag.

### Other amplifiers

Tensoring keeps maximal correlation unchanged; operadic trees contract a
strict norm; complete-slab recursion conserves the posterior square; and
likelihood squaring is either marginal-destroying or an unlicensed weighted
collision.  Thus none is the required strict self-map.

### Strength classification

An operation which removes the old nonproduct proper faces of a replica
star while retaining its increased anchor information would be an
order-lowering theorem.  It is not a weaker Choquet or compactness lemma.
Once such an operation also preserved all role orientations, R-306/R-321/
R-326 would become relevant to the hard endpoint.  It has not been derived
here.

### Concrete tests

The deterministic graph-to-product discontinuity (7.1)-(7.6); binary
noisy parity at every conditional-replica depth; tensorized noisy parity;
the R-096 shifted-level norm-one-unattained channel; and the exact
posterior conservation `P_dJ_d=J_dP_(d-1)`.

**Status:** completed/registered.
