# R-290 — Diagonal anchors, return defects, and a soft parity ultralift

## 0. Scope and outcome

R-287 showed that pure hyperpower liftability does not distinguish a genuine
off-diagonal tangent from an arbitrary rational action: every
`Q^s direct_sum Z` action weakly embeds in the ultrapower of one fixed
all-orders-mixing automorphism.  The missing datum was that the source
observables of a genuine row are constant sequences in the ultrapower.

This note retains that datum explicitly.  Let `M` be the diagonal standard
probability algebra in a metric ultrapower, let `H_1,...,H_s` be pairwise
separated hyperintegers, and let `N_i` be remote role algebras.  Pull a role
back to its source by

```text
C_i=tau_(-H_i)N_i.                                   (0.1)
```

For a genuine off-diagonal row one has the labelled equality

```text
C_i=Delta M                                           (0.2)
```

for every role.  Weak cyclic ultralifts need only make each `C_i`
abstractly isomorphic to `M`.  Equality (0.2), or equivalently zero distance
from every returned source event to the diagonal copy, is the
**diagonal-anchor condition**.

The conclusions are as follows.

1. If

   ```text
   H_m=product_(i=1)^s U^(p_i(m))f_i ->q weakly,
   ```

   then in the metric ultrapower

   ```text
   E_(Delta M)(product_i tau_(H_i)Delta f_i)=Delta q. (0.3)
   ```

   The response is covariant under every standard shift, and conditional
   replicas give the usual conditionally iid response channel.  Formula
   (0.3) is the exact diagonal-anchored form of a bad row.
2. There is an exact return-defect criterion: a role embedding comes from a
   fixed standard source algebra if and only if its pullback by `-H_i`
   lands in the diagonal copy.  It is enough to test a countable dense
   Boolean algebra.  In an order-`s+1` mixing host, a centered diagonal
   response is bounded by the sum of the `L2` return defects.  Thus a
   nonzero response in an all-orders host must pay a quantitatively positive
   failure of (0.2).
3. The diagonal response itself does **not** force a compact factor, a
   deterministic relative intersection, or fixed-source provenance.  For
   every `0<|rho|<1` there is an explicit soft parity self-joining of
   Bernoulli shifts with every proper process marginal product and

   ```text
   E(product_(i=1)^s Y_i | M)=rho H.                  (0.4)
   ```

   It is covariant under all standard shifts and admits arbitrarily many
   conditional replicas.  The root/full-remote relative intersection is
   trivial, the response channel is noncompact, and `rho H` lies in no
   nontrivial compact factor.
4. More strongly, (0.4) has an explicit realization inside one fixed
   all-orders-mixing Bernoulli `Z`-system with the root process genuinely
   diagonal.  Every returned source copy is an independent moving copy of
   the same Bernoulli system, and a fair generator event has distance
   exactly `1/2` from every event of the designated diagonal root algebra.
   The construction works along any prescribed signed pairwise-separated
   integer rows and with countably many conditional replicas.

Accordingly, conditional expectation onto the diagonal, all standard-shift
identities, conditional replicas, abstract equality of the role systems,
trivial or nontrivial relative intersections, and compactness of the
response channel still do not recover (0.2).  The soft parity model cannot
arise from fixed standard observables in the all-orders host precisely
because its return defect is maximal.  Replacing its moving source copies
by the diagonal copy would be the original fixed-observable higher-order
mixing step.

---

## 1. The diagonal projection of a genuine bad row

Let `(X,B,mu,T)` be an invertible probability-preserving system and let

```text
M=L-infinity(X,mu),       H=L2(X,mu),
```

with Koopman operator `U f=f o T`.  Fix a nonprincipal ultrafilter `omega`.
Write `H^omega` for the Hilbert ultrapower and

```text
Delta H={ [h,h,...]_omega : h in H }.                 (1.1)
```

The diagonal copy is a closed Hilbert subspace.  If `z=[z_m]` is bounded in
`H`, its orthogonal projection onto `Delta H` is the diagonal copy of its
weak ultralimit:

```text
P_Delta[z_m]=Delta(w-lim_omega z_m).                  (1.2)
```

Indeed, (1.2) follows by pairing with every `Delta h`.

For a hyperinteger `K=[k_m]`, put

```text
tau_K[f_m]=[U^(k_m)f_m].                              (1.3)
```

The same notation is used on the metric probability-algebra ultrapower.

### Proposition 1.1 (diagonal response formula)

Let `p_1(m),...,p_s(m)` be integer sequences, let `f_i in L-infinity(mu)`,
and suppose

```text
product_(i=1)^s U^(p_i(m))f_i ->q
                                      weakly in L2.   (1.4)
```

Set `H_i=[p_i(m)]` and `Y_i=tau_(H_i)Delta f_i`.  Then

```text
E_(Delta M)(product_(i=1)^s Y_i)=Delta q.             (1.5)
```

Here conditional expectation means the orthogonal projection in `L2` onto
the diagonal probability algebra.  Moreover, for every standard `k in Z`,

```text
E_(Delta M)(product_i tau_(H_i)Delta(U^k f_i))
 =Delta(U^kq).                                       (1.6)
```

#### Proof

The product on the left of (1.5) is represented by the left side of (1.4),
so (1.5) is (1.2).  Since standard powers commute with every hyperpower,

```text
product_i tau_(H_i)Delta(U^k f_i)
 =tau_k(product_i tau_(H_i)Delta f_i).
```

The diagonal algebra is invariant under `tau_k`, and conditional
expectation commutes with this action.  This gives (1.6).  QED.

At a least failed order `r=s+1`, after centering all roles, the row may be
chosen so that `q!=0` and `int q dmu=0`.  Pairwise separation and the already
known orders at most `s` imply that `Delta M` together with any proper
family of the remote algebras

```text
M_i=tau_(H_i)Delta M                                  (1.7)
```

has product law.  The only nonproduct dependence can involve all `s+1`
algebras.

### Proposition 1.2 (response operator and conditional replicas)

Let `lambda` be the limiting joining of the root and the `s` remote copies,
disintegrated as

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.       (1.8)
```

Define on bounded tensors

```text
A(g_1 tensor...tensor g_s)(x)
 =int product_i g_i(y_i) kappa_x(dy).                 (1.9)
```

Then `A` extends to a contraction from `L2(mu^s)` to `L2(mu)`, satisfies

```text
A U^(tensor s)=UA,                                   (1.10)
```

and `A(f_1 tensor...tensor f_s)=q`.  If
`Y^1,Y^2,...` are conditionally iid with law `kappa_x` over the root, then
for every finite collection of bounded remote tests,

```text
E(product_a product_i g_(a,i)(Y_i^a) | Delta M)
 =product_a A(g_(a,1) tensor...tensor g_(a,s)).       (1.11)
```

#### Proof

Conditional expectation is an `L2` contraction, giving the extension.
Invariance of `lambda` under the common standard shift gives (1.10).
Equation (1.5) gives the value at the chosen tensor.  Formula (1.11) is the
definition of conditional iid sampling from `kappa_x`.  QED.

Equations (1.9)--(1.11) remember the diagonal response but not, by
themselves, that the remote copies in (1.7) were obtained from the **same
labelled diagonal algebra before taking the ultralimit**.  The next section
separates those two properties.

---

## 2. Return defects and fixed-source characterization

Let `M_0` be a separable standard probability algebra with automorphism
`U`, let `M^omega` be an ambient metric ultrapower with diagonal copy
`Delta M_0`, and let

```text
j_i:M_0->M^omega                                     (2.1)
```

be a measure-preserving Boolean embedding commuting with the standard
`Z`-actions.  Think of `j_i(M_0)` as the `i`th remote role algebra.  Fix a
hyperinteger `H_i` and define its returned embedding

```text
R_i=tau_(-H_i) j_i.                                  (2.2)
```

For an event `A in M_0`, define the unlabelled and labelled return defects

```text
delta_i(A)=inf_(B in M_0)
 d(R_i(A),Delta B),                                  (2.3)

delta_i^lab(A)=d(R_i(A),Delta A).                    (2.4)
```

For a bounded function use the analogous `L2` distances.

### Theorem 2.1 (diagonal-source criterion)

Let `D subset M_0` be a countable measure-dense Boolean algebra.

1. The returned range satisfies

   ```text
   R_i(M_0) subset Delta M_0                         (2.5)
   ```

   if and only if `delta_i(A)=0` for every `A in D`.  In that case there
   is a unique measure-preserving Boolean embedding `beta_i:M_0->M_0`
   commuting with `U` such that

   ```text
   j_i=tau_(H_i) Delta beta_i.                       (2.6)
   ```

2. One has the labelled fixed-source identity

   ```text
   j_i=tau_(H_i)Delta                                (2.7)
   ```

   if and only if `delta_i^lab(A)=0` for every `A in D`.

3. If the returned range in (2.5) is all of `Delta M_0`, then `beta_i` is
   an automorphism.  Merely knowing that `j_i(M_0)` is abstractly
   isomorphic to `M_0` does not imply (2.5).

#### Proof

The diagonal copy is closed in the metric (1.1).  Thus `delta_i(A)=0`
places `R_i(A)` in `Delta M_0` for every `A in D`.  Write
`R_i(A)=Delta beta_i(A)`.  Because `R_i` and `Delta` preserve complements,
intersections, measure, and the standard action, so does `beta_i` on `D`.
Metric continuity extends it uniquely to `M_0`, proving (2.5)--(2.6).
The converse is immediate.  The labelled assertion is the same argument
with the only possible value `beta_i(A)=A`.  Surjectivity of the range gives
surjectivity of `beta_i`, proving the last assertion.  QED.

For a genuine graph row, `j_i=tau_(H_i)Delta` from its construction, so
every labelled return defect is zero.  This is stronger than all identities
inside the limiting joining.

There is also a useful quantitative statement which explains why every
parity realization in an all-orders host must move its sources.

### Theorem 2.2 (response bounded by return defect in a higher-order host)

Assume `T` is mixing of order `s+1`.  Let
`H_1,...,H_s in *Z` have representatives for which

```text
min(|H_i|,|H_i-H_j|) is unlimited.                    (2.8)
```

Let `x_i in (L-infinity_1)^omega`, put

```text
Q=E_(Delta M)(product_i tau_(H_i)x_i),                (2.9)
```

and define

```text
epsilon_i=inf_(g in L-infinity_1(mu))
 ||x_i-Delta g||_2.                                  (2.10)
```

Then

```text
dist_(L2)(Q,constants) <=sum_i epsilon_i.             (2.11)
```

In particular, if `Q` is centered,

```text
||Q||_2<=sum_i epsilon_i.                             (2.12)
```

#### Proof

Choose `g_i` with
`||x_i-Delta g_i||_2<epsilon_i+eta`.  Mixing of order `s+1`, applied with
one arbitrary fixed diagonal test at time zero, gives

```text
E_(Delta M)(product_i tau_(H_i)Delta g_i)
 =product_i int g_i dmu.                             (2.13)
```

Conditional expectation is contractive, and telescoping products of unit
contractions gives

```text
||Q-product_i int g_i dmu||_2
 <=||product_i tau_(H_i)x_i
       -product_i tau_(H_i)Delta g_i||_2
 <=sum_i ||x_i-Delta g_i||_2.                        (2.14)
```

Let `eta->0` and then minimize over constants.  QED.

The theorem is not applied to the target transformation at a least failed
order: doing so would assume the desired order `s+1`.  It is a sharp audit
tool for alleged countermodels built in a known all-orders host.  Such a
model can have a diagonal response only by keeping a positive return
defect somewhere.

---

## 3. The stationary soft-parity response

Fix `s>=2` and `0<|rho|<1`.  At every `k in Z`, let

```text
(X_(0,k),...,X_(s,k)) in {+-1}^(s+1)                 (3.1)
```

have law

```text
P(x_0,...,x_s)=2^(-(s+1))(1+rho product_(i=0)^s x_i), (3.2)
```

independently over `k`.  Let `lambda_rho` be the resulting stationary
joining of `s+1` fair Bernoulli shifts.

### Proposition 3.1 (proper products and diagonal response)

Every proper collection of the complete process coordinates in
`lambda_rho` has product Bernoulli law.  If `M_0=sigma(X_0)` is the root
process algebra, then

```text
E(product_(i=1)^s X_(i,k) | M_0)=rho X_(0,k)         (3.3)
```

for every `k`, and, more generally, the response operator `A_rho` obeys

```text
A_rho(chi_(F_1) tensor...tensor chi_(F_s))
 = rho^|F| chi_F,       if F_1=...=F_s=F,
 = 0,                    otherwise,                  (3.4)
```

where `chi_F(x)=product_(k in F)x_k` for a finite set `F subset Z`.
It intertwines the Bernoulli shift and is noncompact.

#### Proof

Summing (3.2) over any omitted coordinate kills the parity term, proving
the proper-product assertion.  Conditioning on `x_0` gives (3.3).

For (3.4), independence over time reduces the conditional moment to one
site at a time.  At a site, a nonempty proper product of remote roles has
conditional expectation zero, while the product of all `s` remote roles
has conditional expectation `rho x_0`.  Hence a nonzero moment occurs
exactly when every role uses the same finite time set `F`, and its value is
the first line of (3.4).

For singleton sets `F={k}`, the input tensors in (3.4) are orthonormal and
their images are the orthonormal root coordinates multiplied by `rho`.
Therefore `A_rho` is not compact.  Shift equivariance is immediate.  QED.

### Proposition 3.2 (conditional replicas)

On an extension of `lambda_rho`, conditionally on the root path `X_0`, one
may take countably many iid remote tuples

```text
(X_1^a,...,X_s^a),             a=1,2,... .            (3.5)
```

For bounded cylinder tensors `G_a`,

```text
E(product_a G_a(X_1^a,...,X_s^a) | M_0)
 =product_a A_rho(G_a).                               (3.6)
```

All standard-shift covariance identities hold simultaneously.

#### Proof

Disintegrate the standard Borel joining (3.2) over `X_0` and take the
countable relative product.  Equation (3.6) is conditional independence;
stationarity of the kernel gives shift covariance.  QED.

Thus the complete conditional-expectation and replica package of
Proposition 1.2 already occurs in an ordinary, explicit proper-product
self-joining.

### Proposition 3.3 (trivial relative intersection in the soft sector)

Let

```text
R=M_0,
J=join_(i=1)^s sigma(X_i).
```

For `0<|rho|<1`,

```text
R intersect J = constants                            (3.7)
```

modulo `lambda_rho`.  Consequently the nonzero response in (3.3) is not a
deterministic common factor of the root and the full remote join.

#### Proof

Put

```text
Z_k=product_(i=1)^s X_(i,k).
```

Under (3.2), `(X_0,Z)` is the iid binary symmetric channel coupling

```text
Z_k=X_(0,k)N_k,       E N_k=rho.                     (3.8)
```

The first `s-1` remote processes may be used as independent pads; together
with `Z` they generate the same remote join `J`, and the pads are independent
of `(X_0,Z)`.  Therefore they cannot enlarge the deterministic common
factor of `X_0` and `Z`.

The conditional-expectation operator of the BSC from `X_0` to `Z` sends a
Walsh character `chi_F` to `rho^|F|chi_F`.  Its norm on the centered
subspace is `|rho|<1`.  If a centered random variable belonged to both
`R` and `J`, conditional expectation from `R` to `J` would preserve its
norm, contradicting this strict contraction.  Hence it is zero.  QED.

### Corollary 3.4 (no compact-factor conclusion)

The Bernoulli root shift is mixing and has no nontrivial compact factor.
The response `rho X_(0,0)` is nonconstant.  Therefore a diagonal response,
proper product marginals, standard-shift covariance, conditional replicas,
and even trivial root/full-remote intersection do not force the response
into a compact factor.

#### Proof

Every factor of a mixing system is mixing.  A nontrivial compact system has
nonvanishing almost-periodic matrix coefficients and cannot be mixing.
Apply this to the factor generated by any proposed compact response.  QED.

This model has positive entropy.  It does not test R-272's additional
all-noise conclusion that the orbit factor generated by an actual response
is zero entropy.  It proves that diagonal anchoring and relative
intersection arguments alone cannot establish that conclusion or replace
the all-depth graph input used there.

---

## 4. An anchored realization in one all-orders-mixing host

We now realize the complete soft-parity package with the root genuinely
diagonal while keeping every source role maximally non-diagonal.

Let `T` be the bilateral Bernoulli shift whose time-`k` alphabet contains
the following mutually independent coordinates:

```text
H_k                         fair sign;
R_(ell,k), ell>=1           fair root-background signs;
A_(m,a,i,k)                 fair signs,
                             m,a>=1, 1<=i<s;
N_(m,a,k)                   signs of mean rho;
B_(m,a,i,ell,k)             fair background signs,
                             m,a,ell>=1, 1<=i<=s.      (4.1)
```

The alphabet is countable standard, and the shift is Bernoulli, hence
invertible and mixing of all orders.  Let `M_root` be the diagonal standard
factor generated by the process `H` and the root backgrounds `R_ell`.
It is a countable-coordinate Bernoulli shift.

Let

```text
p_0(m)=0,p_1(m),...,p_s(m)                            (4.2)
```

be any prescribed signed integer rows whose pairwise differences tend to
infinity, and put `H_i=[p_i(m)]`.  For every replica label `a` define source
signs

```text
F_(i,a,m)=A_(m,a,i,-p_i(m)),              i<s,

F_(s,a,m)=H_(-p_s(m)) N_(m,a,-p_s(m))
           product_(i=1)^(s-1)A_(m,a,i,-p_s(m)).      (4.3)
```

Let `bold F_i^a=[F_(i,a,m)]` and translate them to the remote sites:

```text
Y_i^a=tau_(H_i)bold F_i^a.                            (4.4)
```

Thus, at every standard time `k`,

```text
tau_kY_i^a=[A_(m,a,i,k)]                    (i<s),

tau_kY_s^a=
 [H_k N_(m,a,k) product_(i=1)^(s-1)A_(m,a,i,k)].     (4.5)
```

Adjoin to the `i`th role the background process lines obtained from
`B_(m,a,i,ell,k)` in the same way.  Denote the generated remote role algebra
by `N_i^a`.  Each `N_i^a` is abstractly isomorphic, as a `Z`-system, to
`M_root`: both are countable-coordinate Bernoulli shifts.

### Theorem 4.1 (diagonal response with maximally moving sources)

The construction (4.1)--(4.5) has all of the following properties.

1. For each replica `a`, the joint law of `M_root,N_1^a,...,N_s^a` is the
   soft parity joining `lambda_rho` on the distinguished coordinates,
   times independent Bernoulli backgrounds.  Every proper collection of
   these complete algebras is product.
2. The replicas `(N_1^a,...,N_s^a)` are conditionally iid over `M_root`.
3. The response is the fixed diagonal function

   ```text
   E_(M_root)(product_(i=1)^s Y_i^a)=rho H_0,         (4.6)
   ```

   and after every standard shift `k` it is `rho H_k`.
4. If

   ```text
   C_i^a=tau_(-H_i)N_i^a,                            (4.7)
   ```

   then each returned algebra `C_i^a` is an abstract copy of `M_root` but
   is independent of `M_root`.  In particular, for the fair event

   ```text
   E_i^a={bold F_i^a=-1},
   ```

   one has

   ```text
   inf_(D in M_root) d(E_i^a,Delta D)=1/2.           (4.8)
   ```

5. The same value `1/2` holds if the infimum in (4.8) is taken over the
   entire diagonal algebra of the ambient Bernoulli host.

#### Proof

At a fixed time and replica, the variables

```text
H, A_1,...,A_(s-1),
Y_s=HN product_i A_i                                 (4.9)
```

have density (3.2): their full product is `N`, whose mean is `rho`, and
summation over any omitted fair sign gives a uniform proper marginal.
Independence over time gives the process law.  The background coordinates
are disjoint and independent.  This proves item 1.

Different replica labels use disjoint `A,N,B` coordinates and share only
the root process.  Conditioning on `M_root` therefore makes them
independent, proving item 2.  Multiplying (4.5) cancels every fair pad and
leaves `H_kN_(m,a,k)`.  Conditional expectation over the moving noise gives
`rho H_k`, proving item 3.

For `i<s`, the returned distinguished process is a moving `A`-process.
For `i=s`, it contains the product of at least one moving fair pad with
`H` and `N`; the pad makes the whole distinguished line conditionally fair
and iid over `M_root`.  The returned backgrounds are also independent.
Hence `C_i^a` is independent of `M_root` and has the same Bernoulli
isomorphism type.  If `E` is a fair event independent of `D`, then

```text
P(E triangle D)=1/2+P(D)-2(1/2)P(D)=1/2,             (4.10)
```

which proves (4.8).

For item 5, approximate an arbitrary fixed ambient diagonal event in
`L2` by an event depending on finitely many alphabet colors and a finite
time window.  The stage color `m` eventually lies outside that finite
color set, and the source time `-p_i(m)` escapes every fixed time window
when needed.  The fair moving pad then makes the intersection probability
tend to half the diagonal event's probability.  Equation (4.10) follows in
the ultralimit.  QED.

### Corollary 4.2 (why the realization has no fixed-source presentation)

For every `i,a`, there is no fixed standard event `D` in the ambient host
such that

```text
Y_i^a=tau_(H_i)Delta D.                              (4.11)
```

There is not even a sequence of fixed standard events whose returned
distance tends below `1/2` for the distinguished fair event.

#### Proof

Applying `tau_(-H_i)` to (4.11) would place the returned fair event in the
diagonal copy, contrary to (4.8) and item 5 of Theorem 4.1.  QED.

This is an origin-sensitive obstruction, not an appeal to the known
all-orders mixing of the host.  The latter supplies a second check: if all
sources in (4.3) could be replaced by fixed observables while preserving
(4.6), the resulting separated `(s+1)`-fold correlation would contradict
the already proved all-orders mixing of the Bernoulli host.  The return
distance identifies exactly where that impossible replacement enters.

### Corollary 4.3 (quantitative consistency with Theorem 2.2)

For the sign sources in (4.3), their `L2` distance from every diagonal
function is at least `1`, while the centered response has norm `|rho|`.
Thus Theorem 2.2 gives the necessary inequality

```text
|rho| <=sum_(i=1)^s epsilon_i,                        (4.12)
```

and the construction pays a maximal return defect in every role.  No
hidden near-diagonal source is responsible for (4.6).

---

## 5. What diagonal anchoring does and does not force

The preceding calculations separate four notions that can otherwise be
conflated.

### 5.1 A diagonal response is weaker than a diagonal source

Equation (4.6) puts the conditional response literally in the fixed
diagonal root factor.  Nevertheless every remote source pulled back by its
own hyperpower is independent of that factor.  Conditional expectation
forgets the return map (4.7); it cannot recover which copy supplied the
input.

### 5.2 Abstractly identical role systems are insufficient

Every role in Theorem 4.1 is the same countable Bernoulli `Z`-system as the
root.  The embeddings differ.  A joining statement records isomorphism
types and joint laws, whereas genuine graph origin records the labelled
equations

```text
tau_(-H_i)j_i=Delta.                                  (5.1)
```

Theorem 2.1 shows that (5.1) is exactly the zero-return-defect condition.

### 5.3 Relative intersections do not see a soft response

For `0<|rho|<1`, Proposition 3.3 gives a trivial root/full-remote
intersection while (3.3) is nonzero.  At `|rho|=1`, the hard parity product
is itself a common factor.  Thus a proposed intersection dichotomy controls
only the deterministic endpoint and cannot eliminate the strict-soft
sector.

### 5.4 Compactness is not forced

The response channel has infinitely many orthogonal singleton inputs with
images of norm `|rho|`, so it is noncompact.  The Bernoulli root has no
nontrivial compact factor.  Neither all standard shifts nor conditional
replicas alter this fact.  Any compactness theorem must therefore use the
zero-return identities (5.1) at the finite graph stages, not merely the
limiting response operator.

### 5.5 Entropy remains a separate all-depth constraint

The soft parity response in this note generates a positive-entropy
Bernoulli factor.  R-272's genuine same-sequence hierarchy proves that an
actual nonzero response recoverable through every nondegenerate noise level
generates a zero-entropy factor.  Theorem 4.1 does not satisfy that
all-noise recovery package.  Consequently it does not refute a new theorem
which combines diagonal sources with the entire R-272 hierarchy to force
positive entropy.  It does prove that diagonal response, standard-shift
covariance, replicas, and relative-intersection data alone cannot be the
proof of such a theorem.

---

## 6. Relation to R-272, R-280, and R-287

### 6.1 R-272

R-272 supplies exact outside-face recovery, zero entropy of the response
factor, and conditional replicas.  The present soft joining satisfies the
response and replica identities but not the universal all-noise recovery.
Its purpose is to show that a conditional-expectation theorem which omits
the physical return equations (5.1), or replaces them by abstract
isomorphism of role copies, cannot produce compactness or a deterministic
intersection.

### 6.2 R-280

R-280 moves a diagonal zero-entropy anchor into a remote role and obtains a
matched pair of weakly null moving decoders.  The returned sources in
Theorem 4.1 are an exact Bernoulli version of the same geometry: after
pullback they are maximally far from every fixed diagonal template.  The
quantitative return defect (2.3) is a coordinate-free way to record that
movement.

### 6.3 R-287

R-287 embedded the rational parity action in one fixed all-orders host but
its root generator was moving.  Theorem 4.1 strengthens the stress in the
one direction left open there: the response `rho H` is now genuinely
diagonal, all standard shifts and conditional replicas are present, and
the roles are abstract copies of the same root system.  What remains moving
is precisely the pulled-back source algebra.  Its distance `1/2` from the
diagonal proves that weak cyclic liftability plus a diagonal response still
does not imply a diagonal-source lift.

---

## 7. Registry ledger and exact remaining gap

### Proposed mechanism tested

Use the fact that a genuine bad row has a nonzero conditional response in
the diagonal standard algebra, while the same separable source algebra is
translated to every remote role.  Try to force the response into a compact
factor, a deterministic relative intersection, or a positive-entropy
factor.

### Strongest proved positive statements

1. The diagonal projection formula (1.5) and its full standard-shift
   covariance are exact.
2. Fixed-source provenance is equivalent to the returned role embedding
   landing in the diagonal copy; a countable dense Boolean algebra detects
   it exactly, Theorem 2.1.
3. In an order-`s+1` mixing host, the norm of a centered diagonal response
   is bounded by the sum of the rolewise `L2` return defects, Theorem 2.2.
   Hence every nonzero parity response constructed inside a known
   all-orders host must be quantitatively non-diagonal at its sources.

### Exact stress theorem

For every `0<|rho|<1`, every arity `s+1>=3`, and every prescribed signed
pairwise-separated row, one fixed all-orders-mixing Bernoulli host contains

```text
a fixed diagonal Bernoulli root algebra;
countably many conditionally iid remote replica tuples;
proper-product complete role algebras;
the diagonal response rho H at every standard shift;
abstractly identical Bernoulli root and role systems;
a trivial root/full-remote relative intersection;
a noncompact response channel and no compact response factor;
returned source events at exact distance 1/2 from the diagonal. (7.1)
```

### Exact unresolved step and theorem strength

An actual bad row has zero return defect, whereas the stress (7.1) has
maximal return defect.  Conditional expectation, replica laws, standard
shift covariance, abstract role isomorphisms, and relative intersections
do not control that defect.  A continuation must combine the literal
finite-stage equations

```text
N_i=tau_(H_i)Delta M                                 (7.2)
```

with the all-depth zero-entropy recovery structure to obtain a lower-order
fixed correlation, compact template, or entropy contradiction.  Replacing
(7.2) by an isomorphic moving copy is exactly what Theorem 4.1 shows to be
invalid.  Proving that (7.2) annihilates every strict-soft response is the
least-order multiple-mixing induction step; no such annihilation is proved
here.

### Concrete tests and audits

* arbitrary signed and interlaced separated rows;
* hard parity `|rho|=1` versus strict-soft `0<|rho|<1`;
* all proper collections of complete process algebras;
* countably many conditional replicas;
* every common standard time shift;
* Walsh-basis response formulas and noncompactness;
* exact triviality of the soft root/remote intersection;
* root and roles of the same Bernoulli isomorphism type;
* event-metric and `L2` distance to the diagonal copy;
* the circularity of using Theorem 2.2 without already knowing order
  `s+1`.

**Status:** completed/registered.  Reopen only with a mechanism that uses
zero returned-source defect together with the R-272 all-depth hierarchy.
Another conditional-expectation identity, conditional replica, compactness
claim, or relative-intersection argument formulated after discarding the
return maps is defeated by Theorem 4.1.

