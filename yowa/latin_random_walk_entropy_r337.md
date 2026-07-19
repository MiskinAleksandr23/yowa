# R-337 — Independent-row displacement walks, sharp evaluation, and entropy

## 0. Outcome

This note continues the atomless hard-Latin normal form of R-327 at order
three.  It studies the probability law of an independent difference of two
row sections, all of its convolution powers, and the entropy carried by the
resulting random walk.

The random-walk calculation is exact and unexpectedly strong, but its
entropy is in the wrong direction for a Kolmogorov--Sinai contradiction.

Let `varrho` be a sharply transitive invariant law of measure-space
isomorphisms `phi:Y->Z`, and let `Phi,Psi` be independent with law `varrho`.
Put

```text
D=Phi^(-1)Psi in Aut(Y,mu),             nu=Law(D).       (0.1)
```

Then:

1. `nu` is symmetric and invariant under conjugation by the time map on
   `Y`.  The conjugation system carrying `nu`, and the system carrying every
   convolution power `nu^(*n)`, are mixing and have entropy zero.
2. The Koopman barycenter of `nu` is exactly the constants projection:

   ```text
   int U_g dnu(g)=Pi.                                  (0.2)
   ```

   Consequently the `nu`-random walk on `Y` refreshes its point completely
   at every step.  If `X_0` has law `mu`, the increments are iid with law
   `nu`, and `X_n=G_n...G_1X_0`, then

   ```text
   Law(X_0,...,X_N)=mu^(N+1).                          (0.3)
   ```
3. For every finite partition `P` of `Y` and all finite `N,L`,

   ```text
   H( join_(0<=n<=N,0<=t<L) P(S^t X_n) )
       =(N+1) H(P^[0,L-1]).                            (0.4)
   ```

   Thus the walk direction has entropy `H(P)` per step, but the ordinary
   time direction has rate `(N+1)h(S,P)`, which is zero when `S` has zero
   entropy.  The Furstenberg entropy is also exactly zero, since every
   increment preserves `mu`.
4. Sharp evaluation itself gives, for every finite or countable `N`, an
   exact dynamical product isomorphism

   ```text
   (I^N times Y,C^N times S)
       congruent (Y times Z^N,S times R^N).            (0.5)
   ```

   Hence arbitrarily many sharp replicas still do not create positive
   time entropy: a countable product of zero-entropy systems has entropy
   zero.
5. There is a precise one-equation compactness bridge.  After choosing a
   torsor origin, let `kappa` be the section law on a Polish group `G` and
   `nu=check(kappa)*kappa`.  If the section law is stationary under an
   **independent** right displacement,

   ```text
   kappa*nu=kappa,                                     (0.6)
   ```

   then there are a compact subgroup `K<G` and `a in G` such that

   ```text
   kappa=m_K*delta_a,
   nu=m_(a^(-1)Ka).                                    (0.7)
   ```

   This theorem is valid in an arbitrary Polish group; local compactness
   of the ambient automorphism group is not assumed.

Bare sharp evaluation gives only a shared-middle coupling whose product
has the right law.  It does not give (0.6).  In the order-six Latin table
of R-306 one has, exactly,

```text
||kappa*nu-kappa||_TV=4/9,
D(kappa || kappa*nu)=log(9/5),
D(kappa*nu || kappa)=infinity.                         (0.8)
```

Thus the missing bridge is not a null-set or topological issue.  Zero
entropy concerns time blocks; (0.6) is an independent same-time
recombination identity.  No implication between the two is obtained here.

There is also an exact representation-theoretic ledger.  For every
continuous unitary representation `pi` of the displacement group,

```text
hat(nu)(pi)=A_pi^* A_pi,
A_pi=int pi(g) dkappa(g),                              (0.9)
```

so `hat(nu)(pi)^n` converges strongly to the projection onto vectors fixed
by the closed displacement group.  Without tightness of the convolution
powers, this is representationwise escape, not convergence to a Haar
probability.

No zero-entropy sharply transitive noncompact example is constructed.  The
note proves exactly why random-walk Shannon entropy, Furstenberg entropy,
and first-order Koopman smoothing do not by themselves decide that
remaining endpoint.

---

## 1. Sharp section-law framework

Let `(Y,B_Y,mu,S)` and `(Z,B_Z,zeta,R)` be invertible standard probability
systems.  Let

```text
I=Iso((Y,mu),(Z,zeta))                                 (1.1)
```

be the weak Polish isomorphism torsor.  Suppose `varrho` is a Borel
probability on `I` for which a jointly measurable family of representatives
has been fixed.  Assume:

```text
C(phi)=R phi S^(-1),                 C_*varrho=varrho; (1.2)
```

for `varrho`-almost every `phi`, the map `phi:Y->Z` is a measure-preserving
mod-zero isomorphism; and

```text
Lambda(dphi,dy,dz)
 =varrho(dphi)mu(dy)delta_(phi(y))(dz)                 (1.3)
```

has all three pair marginals product.  At the sharp endpoint, every pair in
(1.3) determines the third.  Equivalently, after the null-set
strictification in R-327, there is a jointly measurable selector

```text
H:Y times Z->I,
H(y,z)(y)=z,                                           (1.4)
```

and for `mu`-almost every `y`,

```text
ev_y:(I,varrho)->(Z,zeta),       phi |->phi(y),         (1.5)
```

is a mod-zero measure-space isomorphism.  It obeys

```text
H(Sy,Rz)=C(H(y,z)).                                    (1.6)
```

The weaker product marginal in (1.3), rather than sharpness, already gives
the operator identity used below.  Define

```text
V_phi:L2(zeta)->L2(mu),       V_phi f=f o phi.          (1.7)
```

Then, in the weak-operator topology,

```text
int_I V_phi dvarrho(phi)=Pi_(Y<-Z),                    (1.8)
```

where `Pi_(Y<-Z)f=(int f dzeta)1_Y`.

In the R-327 hard triple, `(I,varrho,C)` is mod-zero isomorphic to one role
system.  Hence it is mixing and has entropy zero whenever that role system
does.  We retain these two dynamical assumptions below.

---

## 2. The independent-row displacement law

Let `Phi,Psi` be independent with law `varrho` and define

```text
D=Phi^(-1)Psi,
nu=Law(D) on G=Aut(Y,mu).                              (2.1)
```

Composition and inversion are continuous in the weak Polish topology, so
the difference map is Borel.

### Theorem 2.1 (displacement dynamics and exact barycenter)

The measure `nu` has the following properties.

```text
check(nu)=nu,                                          (2.2)
(Ad S)_*nu=nu,       Ad S(g)=SgS^(-1),                 (2.3)
int_G U_g dnu(g)=Pi_Y.                                 (2.4)
```

Here `U_g f=f o g`; the use of an antihomomorphic Koopman convention is
harmless in (2.4).  Moreover `(G,nu,Ad S)` is a factor of
`(I^2,varrho^2,C^2)`.  In particular it is mixing and has entropy zero.

For every fixed `n>=1`, the law `nu^(*n)` is invariant under `Ad S`, and

```text
(G,nu^(*n),Ad S)                                      (2.5)
```

is also mixing and has entropy zero.  Its Koopman barycenter is again
`Pi_Y`.

#### Proof

Swapping `Phi` and `Psi` replaces `D` by `D^(-1)`, proving (2.2).  From
(1.2),

```text
(C Phi)^(-1)(C Psi)
 =S Phi^(-1) Psi S^(-1),                              (2.6)
```

which proves (2.3) and the factor assertion.

The typed Koopman identity is

```text
U_D=V_Psi V_Phi^*.                                    (2.7)
```

Independence and (1.8) therefore give

```text
int U_D dP
 =(int V_Psi dvarrho)(int V_Phi^* dvarrho)
 =Pi_(Y<-Z)Pi_(Z<-Y)=Pi_Y.                            (2.8)
```

A finite product of mixing systems is mixing, and entropy is additive for
finite products, so it remains zero.  Multiplication

```text
m_n:G^n->G,       m_n(g_1,...,g_n)=g_n...g_1          (2.9)
```

is continuous and intertwines `(Ad S)^n` with `Ad S`.  Thus (2.5) is a
factor of the `n`-fold product of (2.5) for `n=1`.  Finally, averaging a
product of independent Koopman operators gives the corresponding power of
the barycenter.  Since `Pi_Y^n=Pi_Y`, every convolution power has the same
barycenter.  `QED`

### Corollary 2.2 (ergodicity of the displacement support)

Let

```text
H=closure(<supp nu>)<Aut(Y,mu).                       (2.10)
```

Then the only `H`-invariant functions in `L2(mu)` are the constants.

#### Proof

An `H`-invariant function is fixed by `U_g` for `nu`-almost every `g`, and
hence by their average `Pi_Y`.  `QED`

Notice that (2.4) is stronger than asymptotic smoothing in the natural
Koopman representation: smoothing is complete after one step.  It says
nothing about tightness of `nu^(*n)` in `Aut(Y,mu)`.

---

## 3. The random-walk path and its two entropy directions

Let `(G_j)_(j>=1)` be iid with law `nu`, independent of `X_0` with law
`mu`, and put

```text
X_n=G_n...G_1X_0.                                     (3.1)
```

Point evaluation on an abstract mod-zero automorphism is not canonical.
For (3.1), choose the jointly measurable representatives inherited from
independent copies of the section pairs `(Phi_j,Psi_j)`.  All conclusions
are measure-algebra statements and hence do not depend on that choice.

### Theorem 3.1 (complete refresh)

For every `N>=0`,

```text
Law(X_0,...,X_N)=mu^(N+1).                            (3.2)
```

The path map intertwines the time transformation on the source with the
coordinatewise transformation on the path:

```text
(Ad S)(g)(Sy)=S(gy).                                  (3.3)
```

Consequently `(Y^(N+1),mu^(N+1),S^(N+1))` is a factor of

```text
(Y times G^N,mu times nu^N,S times (Ad S)^N).         (3.4)
```

#### Proof

Equation (2.4) says that the transition kernel is constant:

```text
K(y,A)=int 1_A(gy)dnu(g)=mu(A)                        (3.5)
```

for `mu`-almost every `y`, simultaneously on a countable generating
algebra and hence on all measurable `A`.  Therefore every `X_n` is a fresh
`mu`-sample independent of its past.  This proves (3.2).  Equation (3.3)
is immediate, and induction in (3.1) proves the factor statement.  `QED`

### Proposition 3.2 (exact entropy ledger)

Let `P` be a finite measurable partition of `Y`.  Write

```text
P^[0,L-1]=join_(t=0)^(L-1) S^(-t)P.                  (3.6)
```

Then for all finite `N,L`,

```text
H( join_(n=0)^N join_(t=0)^(L-1) P(S^tX_n) )
  =(N+1)H(P^[0,L-1]).                                 (3.7)
```

In particular,

```text
H(P(X_0),...,P(X_N))=(N+1)H(P),                       (3.8)
lim_(L->infinity) (1/L) H(left side of (3.7))
  =(N+1)h(S,P).                                       (3.9)
```

If `h_KS(S)=0`, the value in (3.9) is zero for every fixed `N`, even though
the external walk rate in (3.8) is `H(P)`.

#### Proof

Under (3.2), the complete `S`-names of the coordinates `X_n` are
independent copies of the `S`-name of one `mu`-distributed point.  Entropy
therefore adds over `n`, giving (3.7).  Equations (3.8)--(3.9) follow.
`QED`

Allowing `N=N(L)` to grow can turn the sublinear quantity
`H(P^[0,L-1])=o(L)` into a nonzero diagonal expression.  Such a diagonal is
not the entropy rate of any one fixed finite partition of any one fixed
finite product system.  It cannot be substituted for the limit in the
definition of Kolmogorov--Sinai entropy.

The same distinction persists for countably many increments.  A countable
product of zero-entropy standard systems has zero entropy: cylinder
partitions have zero rate and approximate every finite partition in the
Rokhlin partition metric.  Thus the source of the infinite path version of
(3.4), and its path factor, both have zero entropy in the ordinary time
direction.

---

## 4. What sharp evaluation adds: exact replica conjugacies

The complete-refresh theorem used only the product barycenter (1.8).  The
sharp inverse selector (1.4) gives a stronger, but still entropy-neutral,
statement.

### Theorem 4.1 (all finite and countable sharp replicas)

For `1<=N<=infinity`, define

```text
E_N:I^N times Y->Y times Z^N,
E_N((phi_j)_j,y)=(y,(phi_j(y))_j).                    (4.1)
```

Then `E_N` is a mod-zero measure-space isomorphism

```text
(I^N times Y,varrho^N times mu)
  congruent (Y times Z^N,mu times zeta^N).            (4.2)
```

It is a dynamical isomorphism

```text
(I^N times Y,C^N times S)
  congruent (Y times Z^N,S times R^N).                (4.3)
```

#### Proof

For almost every fixed `y`, each `ev_y` is an isomorphism from `varrho` to
`zeta`.  Conditional on `y`, the images of independent `phi_j` are
therefore iid with law `zeta`.  This proves (4.2).  Its inverse is

```text
(y,(z_j)_j)|->((H(y,z_j))_j,y).                       (4.4)
```

For countably many coordinates, take the intersection of the countably
many conull sets on which the coordinate inverses hold.  Finally,

```text
(C phi_j)(Sy)=R phi_j(y),                             (4.5)
```

which proves (4.3).  `QED`

If `C,S,R` all have entropy zero, both sides of (4.3) have entropy zero for
every finite or countable `N`.  Sharp evaluation supplies lossless
one-sample secret recovery, but independent replication duplicates a
zero-rate process; it does not turn that process into positive time-rate
information.

---

## 5. Furstenberg entropy and Shannon entropy audit

### 5.1 Furstenberg entropy is zero

The measure `mu` is `nu`-stationary, indeed every individual
`g in Aut(Y,mu)` preserves it.  Under either standard sign convention, the
Furstenberg entropy is an average of the logarithm of the Radon--Nikodym
cocycle.  Here

```text
d(g_*mu)/dmu=1                                        (5.1)
```

for `nu`-almost every `g`.  Hence

```text
h_nu(Y,mu)=0.                                         (5.2)
```

This is compatible with (3.8).  Furstenberg entropy measures the change of
the stationary measure under a random group element, not the conditional
Shannon entropy of the freshly sampled point.

The evaluation factor of the path has trivial tail because `(X_n)` is iid.
This does not assert that the Poisson boundary of the group-valued random
walk `(G_n...G_1)` is trivial; group information can be invisible in every
one-point evaluation.

### 5.2 There is no canonical Avez entropy on the ambient group

When `Y` is atomless, (3.5) implies that `nu` is atomless.  To avoid any
point-representative shortcut, suppose that `nu` had an atom `g` of mass
`a>0`.  Conditional on that atom, all sampled representatives agree with
one representative of `g` for `mu`-almost every `y`; Fubini makes this true
for almost every fixed `y`.  The kernel `K(y,.)` in (3.5) would then have an
atom of mass at least `a`, contrary to `K(y,.)=mu`.  The same argument uses
the barycenter of `nu^(*n)` and proves that every convolution power is
atomless.  Consequently

```text
sup_Q H_Q(nu^(*n))=infinity,                          (5.3)
```

where the supremum is over finite Borel partitions `Q`.

The discrete Shannon expression `H(nu^(*n))` and the Avez limit
`H(nu^(*n))/n` are therefore not finite countable-group quantities in this
setting.  For a fixed finite partition `Q` of the group one only has

```text
0<=H_Q(nu^(*n))/n<=log|Q|/n ->0,                      (5.4)

```

while allowing `Q=Q_n` to vary supplies no invariant notion of entropy.
There is also no coordinate-free differential entropy.

### 5.3 The section law is not a stationary boundary law

The action of `nu` on `(Y,mu)` is stationary, but the section law
`varrho` on the torsor is not known to be stationary under independent
right composition by `nu`.  Bare Latin cancellation gives a coupling with
the correct marginals in which the section and displacement share a middle
row.  Furstenberg entropy of `varrho` for that independent walk is not
licensed unless stationarity (or an explicitly controlled nonsingular
substitute) is first proved.

---

## 6. The exact independent-stationarity-to-Haar theorem

Choose one torsor origin `q:Y->Z` and write every section as

```text
phi=q a,       a in G=Aut(Y,mu).                      (6.1)
```

Let `kappa` be the law of `a`.  For independent `a,b` with law `kappa`,

```text
phi_a^(-1)phi_b=a^(-1)b,
nu=check(kappa)*kappa.                                (6.2)

```

The following proposition identifies one sufficient bridge exactly.

### Theorem 6.1 (independent stationarity forces a compact Haar torsor)

Let `G` be any Polish group and `kappa` a Borel probability on `G`.  Put

```text
nu=check(kappa)*kappa.                                (6.3)

```

If

```text
kappa*nu=kappa,                                       (6.4)

```

then there exist a compact subgroup `K<G` and `a in G` such that

```text
kappa=m_K*delta_a,
nu=m_(a^(-1)Ka).                                      (6.5)

```

Conversely every law in (6.5) satisfies (6.3)--(6.4).

#### Proof

Equation (6.4) is

```text
kappa*check(kappa)*kappa=kappa.                       (6.6)

```

Set

```text
p=kappa*check(kappa).                                 (6.7)

```

Then

```text
p*p
 =kappa*check(kappa)*kappa*check(kappa)
 =kappa*check(kappa)=p.                               (6.8)

```

The idempotent-probability theorem for complete separable metric groups
states, with no ambient local-compactness hypothesis, that an idempotent
Borel probability on a Polish group is normalized Haar measure on a compact
subgroup.  Hence `p=m_K` for some compact `K<G`.

Equation (6.6) also says

```text
m_K*kappa=kappa,                                      (6.9)

```

so `kappa` is left `K`-invariant.  Let `A=supp kappa` and choose `a in A`.
Since

```text
K=supp p=closure(A A^(-1)),                           (6.10)

```

one has `A subset Ka`.  Left invariance and `a in A` give the reverse
inclusion `Ka subset A`.  The unique left `K`-invariant probability on the
compact coset `Ka` is `m_K*delta_a`.  Substitution into (6.3) gives the
second formula in (6.5).  The converse follows by direct convolution.
`QED`

The theorem is reference-independent: changing `q` translates `kappa` and
conjugates the compact displacement subgroup.

### 6.1 What bare sharp Latin cancellation actually gives

Let `A,B` be iid with law `kappa`.  The identity

```text
B(B^(-1)A)=A                                           (6.11)

```

couples a section with a displacement so that the product again has law
`kappa`.  Its two factors have marginals `kappa` and `nu`, but they are not
independent because both contain `B`.  Equation (6.4) asks for the same
conclusion after replacing this shared-middle coupling by the product
coupling.  Neither pairwise independence of evaluations nor zero time
entropy performs that replacement.

### 6.2 Exact finite stress

For the order-six Latin table from R-306,

```text
0 4 5 3 1 2
1 2 3 4 5 0
2 0 1 5 3 4
3 1 2 0 4 5
4 5 0 1 2 3
5 3 4 2 0 1,                                         (6.12)
```

let `kappa` be uniform on its six row permutations and let
`nu=check(kappa)*kappa`.  Direct enumeration gives:

```text
|supp nu|=14,
|supp(kappa*nu)|=24.                                  (6.13)
```

The measure `kappa*nu` assigns mass `20/216=5/54` to each of the six
original rows, hence total mass `5/9` to their union, and mass `4/9`
outside that union.  Since `kappa` assigns mass `1/6=9/54` to each row,

```text
||kappa*nu-kappa||_TV
 =(1/2)[6(4/54)+4/9]=4/9.                             (6.14)
```

It follows also that

```text
D(kappa || kappa*nu)=log(9/5),
D(kappa*nu || kappa)=infinity.                        (6.15)
```

R-306 separately computes

```text
nu(e)=1/6,
(nu*nu)(e)=5/54,
||nu-nu*nu||_TV=2/9.                                  (6.16)
```

This finite law has every sharp Latin division.  It shows that neither
(6.4) nor convolution idempotence is a formal consequence of sharp
evaluation.  Its coordinatewise stationary realization has positive
entropy; it does not decide whether zero entropy supplies a new identity.

---

## 7. Representationwise convolution smoothing

The difference form (6.3) does impose a useful positivity statement in
every unitary representation.

### Theorem 7.1 (positive Fourier transform and strong limit)

Let `pi:G->U(H_pi)` be a continuous unitary representation and define

```text
A_pi=int_G pi(a) dkappa(a),
B_pi=int_G pi(g) dnu(g).                              (7.1)

```

Then

```text
B_pi=A_pi^*A_pi,       0<=B_pi<=I.                    (7.2)

```

If `H=closure(<supp nu>)`, then

```text
B_pi^n -> P_(H,pi) strongly,                          (7.3)

```

where `P_(H,pi)` is the orthogonal projection onto the `H`-fixed vectors.

#### Proof

Independence in (6.3) and the homomorphism property of `pi` give

```text
B_pi
 =int pi(a^(-1)b) dkappa(a)dkappa(b)
 =A_pi^*A_pi.                                         (7.4)

```

Thus `B_pi` is a positive contraction, so the spectral theorem makes
`B_pi^n` converge strongly to the projection onto `ker(I-B_pi)`.

If `B_pi v=v`, then

```text
||A_pi v||=||v||.                                     (7.5)

```

Equality in the averaging inequality for the unit vectors `pi(a)v`
implies that `pi(a)v` is constant for `kappa`-almost every `a`.  Therefore
`pi(a^(-1)b)v=v` for `kappa^2`-almost every `(a,b)`.  Continuity extends
this invariance from a conull subset to `supp nu` and then to `H`.  The
converse is immediate.  This identifies the eigenspace at one and proves
(7.3).  `QED`

For the natural Koopman representation on `L2(mu)`, Theorem 2.1 says
already that

```text
B_pi=Pi_Y.                                             (7.6)

```

Hence (7.3) is stationary from the first power in that representation.
Strong convergence in every chosen representation does not imply weak
convergence of `nu^(*n)` as probability measures unless one proves
tightness and has enough topology-detecting coefficients.  On a
noncompact displacement group the measures may escape while all fixed
coefficients converge.

---

## 8. Non-locally-compact `Aut` and null-set audit

### 8.1 Ambient local compactness is unavailable

If `(Y,mu)` is atomless, `Aut(Y,mu)` in the weak topology is not locally
compact.  Indeed, a basic identity neighborhood tests only finitely many
measurable sets.  Choose an atomless set `E` of sufficiently small positive
measure.  Every automorphism supported on `E` lies in that neighborhood.
Inside `E`, choose a half-measure set `B` and infinitely many half-measure
sets `B_j` whose pairwise symmetric differences are bounded below.  There
are automorphisms `g_j` supported on `E` with `g_jB=B_j`.  Since
`g |->gB` is continuous into the measure algebra, `(g_j)` has no Cauchy
subsequence.  Thus no identity neighborhood has compact closure.

Accordingly there is no ambient locally finite Haar reference with which
to define differential or convolution-density entropy.  The uses of Haar
measure in Theorem 6.1 are legitimate because idempotence first produces a
**compact** subgroup.

### 8.2 Evaluation representatives

An element of `Aut(Y,mu)` is an equivalence class modulo null sets, so
`g(y)` at one prescribed point is not intrinsically defined.  The proof
uses point evaluation only through jointly measurable section families and
their sampled differences.  Operator statements such as (2.4) are
intrinsic.  Kernel statements are first proved on a countable generating
algebra and then completed.  Countably many walk steps and time iterates
cost only countably many conull restrictions.

No compactness assertion is inferred from tightness of one probability
measure: every Borel probability on a Polish space is tight, whereas
precompactness of its support and uniform tightness of all convolution
powers are much stronger statements.

---

## 9. Exact endpoint left by the random-walk route

The following implications are now fully separated.

```text
sharp product evaluation
  => int U_g dnu=Pi
  => iid evaluation path and maximal walk-axis entropy;

zero entropy in physical time
  => every fixed convolution-law conjugation system has zero entropy;

independent section stationarity kappa*nu=kappa
  => compact Haar torsor.                              (9.1)
```

The first two lines do not yield the hypothesis of the third.  The finite
Latin calculation (6.14) proves that sharpness alone cannot do so.  The
time entropy identities (3.7) and the exact replica conjugacy (4.3) show
why an arbitrary number of fixed replicas does not repair the gap at zero
entropy.  The representation formula (7.2) gives strong coefficient
smoothing, but without convolution tightness it supplies no limiting
probability and no compact group.

Thus the strongest new sufficient statement is Theorem 6.1, and the exact
unresolved atomless clause for this route is an origin-specific reason why
mixing plus zero time entropy and sharp evaluation should force either
independent stationarity (6.4) or uniform tightness strong enough to recover
it.  No such reason is assumed or silently replaced by the coupled
identity (6.11).

Status: completed/registered.
