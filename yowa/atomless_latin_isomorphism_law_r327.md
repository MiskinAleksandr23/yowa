# R-327 — Atomless hard-Latin factors and invariant laws of measurable isomorphisms

## 0. Outcome

This note isolates the exact `r=3` atomless hard endpoint left open by
R-298, without assuming the shared rectangle studied in R-306.

Let one mixing zero-entropy system carry three invariant factor algebras

```text
B_0,B_1,B_2                                              (0.1)
```

such that every two are independent and every two generate the whole
algebra.  After identifying the system by `B_0 join B_1`, one has

```text
X=X_0 times X_1,        mu=mu_0 times mu_1,
T=S_0 times S_1,                                        (0.2)
pi_2(x,y)=F(x,y).                                      (0.3)
```

There is a jointly measurable family

```text
phi_x:X_1->X_2,          phi_x(y)=F(x,y),              (0.4)
```

of measure-preserving mod-zero isomorphisms satisfying

```text
phi_(S_0x)=S_2 phi_x S_1^(-1).                        (0.5)
```

Write `Phi(x)=phi_x`, let `rho=Phi_*mu_0`, and put

```text
C(phi)=S_2 phi S_1^(-1).                              (0.6)
```

The main exact strengthening specific to three roles is:

> `Phi:(X_0,mu_0,S_0)->(Iso(X_1,X_2),rho,C)` is a
> mod-zero isomorphism, not merely a factor map.  For almost every
> `y in X_1`, evaluation `phi |->phi(y)` is a mod-zero isomorphism from
> `(Iso,rho)` to `(X_2,mu_2)`; inverse evaluation at almost every `z` has
> the analogous property.  The law
>
> ```text
> rho(dphi)mu_1(dy)delta_(phi(y))(dz)                  (0.7)
> ```
>
> has pairwise product marginals, and each pair of its three coordinates
> determines the third.

Thus `(Iso,rho,C)` is itself mixing and zero entropy.  Its Koopman-valued
barycenter is the constants projection, and its evaluation maps form a
measurable sharply transitive family.  These are all consequences of the
hard triple; no compactness or group law is used.

They do not force precompactness.

1. A completely explicit atomless hard-Latin law with nonprecompact row
   family is constructed below.  It is equivariant and mixing, but its
   factor systems are Bernoulli and have positive entropy.
2. Independently, an explicit invariant law on `Iso` is constructed whose
   left-right conjugation action is mixing, zero entropy, and has
   nonprecompact support.  It fails the sharp evaluation/barycenter
   identities.  Hence mixing plus zero entropy of the `rho`-action alone
   cannot imply precompactness.

The simultaneous implication

```text
zero entropy + mixing + sharp Latin evaluation
       => precompact/compact section geometry             (0.8)
```

is not proved by the audited hypotheses, and neither stress violates all
three clauses at once.  Even precompactness of the section set would not by
itself give convolution idempotence or a compact group: R-306's additional
shared-rectangle identity is what supplies closure and Haar invariance.

For `r>3`, every one-input section law still has zero entropy, mixing, the
same Koopman barycenter, and all conditional Latin identities.  The new
`r=3` isomorphism `Phi` generally fails: several parameter roles may produce
the same section (ordinary group sum is already an example).  This loss is
recorded exactly in Section 9.

No law in this note is asserted to be an off-diagonal cluster unless graph
origin is explicitly stated.

---

## 1. Hard factor-algebra hypotheses and product normalization

Let `(Omega,A,P,R)` be an invertible probability system.  Assume that
`B_i subset A`, `i=0,1,2`, are invariant countably generated completed
subalgebras and that

```text
B_i independent B_j                    (i!=j),         (1.1)
B_i join B_j=A mod 0                    (i!=j).         (1.2)
```

Let `(X_i,mu_i,S_i)` be standard factor realizations.  Since `B_0` and
`B_1` are independent and generate, their joint factor map is an
isomorphism

```text
(Omega,P,R) congruent
(X_0 times X_1,mu_0 times mu_1,S_0 times S_1).        (1.3)
```

The third factor is therefore represented by a measurable map

```text
F:X_0 times X_1->X_2                                  (1.4)
```

with covariance

```text
F(S_0x,S_1y)=S_2F(x,y)                                (1.5)
```

outside one product-null set.  All identities below are identities of
completed probability algebras, so representatives on exceptional
sections are irrelevant.

### Lemma 1.1 (row and column isomorphisms)

For `mu_0`-almost every `x`,

```text
phi_x:y |->F(x,y)                                     (1.6)
```

is a measure-preserving mod-zero isomorphism
`(X_1,mu_1)->(X_2,mu_2)`.  For `mu_1`-almost every `y`,

```text
psi_y:x |->F(x,y)                                     (1.7)
```

is a measure-preserving mod-zero isomorphism
`(X_0,mu_0)->(X_2,mu_2)`.

#### Proof

Independence of `B_0` and `B_2` says that the map

```text
(x,y)|->(x,F(x,y))                                    (1.8)
```

pushes `mu_0 times mu_1` to `mu_0 times mu_2`.
Generation `B_0 join B_2=A` says that (1.8) is a mod-zero isomorphism.
Disintegrating this product-preserving isomorphism over `x` proves the row
assertion.  The same argument with the map

```text
(x,y)|->(y,F(x,y))                                    (1.9)
```

uses `B_1 independent B_2` and `B_1 join B_2=A` and proves the column
assertion.  QED.

Consequently there are jointly measurable divisions

```text
D_1(x,z)=phi_x^(-1)(z),
D_0(y,z)=psi_y^(-1)(z),                               (1.10)
```

with the four Latin identities

```text
D_1(x,F(x,y))=y,       F(x,D_1(x,z))=z,
D_0(y,F(x,y))=x,       F(D_0(y,z),y)=z               (1.11)
```

almost everywhere in the corresponding product measures.  Every section
in (1.10) is measure preserving.

---

## 2. The Polish isomorphism torsor and time covariance

Let

```text
I=Iso((X_1,mu_1),(X_2,mu_2)).                         (2.1)
```

After choosing one fixed reference isomorphism, `I` is identified with the
Polish group `Aut(X_1,mu_1)` in its weak topology.  If `(A_n)` and `(B_n)`
are probability-algebra generators, that topology is generated by the
quantities

```text
mu_2(phi A_m triangle B_n),
mu_1(phi^(-1)B_n triangle A_m).                       (2.2)
```

Joint measurability of `F,D_1` and Fubini show that

```text
Phi:X_0->I,       Phi(x)=phi_x                       (2.3)
```

is Borel.  Evaluation on an equivalence class of maps is not canonical at
a fixed point.  Whenever evaluation is written below, it refers to the
joint representative `(x,y)|->F(x,y)` and then descends by disintegration;
no global Borel choice of point representatives is assumed.

Equation (1.5) gives

```text
Phi(S_0x)=C(Phi(x)),
C(phi)=S_2 phi S_1^(-1).                              (2.4)
```

Hence

```text
rho=Phi_*mu_0                                        (2.5)
```

is `C`-invariant.  Left and right composition are continuous in the weak
topology, so `C` is a Borel homeomorphism of the torsor.

---

## 3. The section field is generating when `r=3`

### Lemma 3.0 (measurable currying through section classes)

Let `F:X times Y->Z` be measurable between standard probability spaces,
and let

```text
Q(x)=[F(x,.)] in L0(Y,Z).                            (3.0)
```

Then `F` has a representative measurable with respect to
`sigma(Q) join A_Y`.  In particular, if `Q` factors measurably through a
map `Phi:X->I`, then `F` is measurable with respect to
`sigma(Phi) join A_Y` modulo product null sets.

#### Proof

Choose a countable probability-algebra generator `(D_n)` of `Z`.  For each
`n`, the map

```text
q_n(x)=[1_(D_n)(F(x,.))] in L1(Y)                    (3.0a)
```

is Borel and is determined by `Q(x)`.  A measurable `L1(Y)`-valued map
has a jointly measurable representative: approximate it by
`sigma(Q)`-measurable simple `L1`-valued maps with summable successive
`L1` errors, choose representatives of their finitely many values, and
apply Fubini and Borel--Cantelli to the pointwise limit.  Consequently
`1_(D_n)(F(x,y))` has a `sigma(Q) join A_Y`-measurable representative for
every `n`.  Since `(D_n)` generates the completed algebra of `Z`, the same
is true of `F`.  The final assertion follows from
`sigma(Q) subset sigma(Phi)`.  QED.

The following product-algebra fact is useful.

### Lemma 3.1 (independent-complement cancellation)

Let `G subset A_X` be a completed subalgebra.  On
`(X times Y,mu times nu)`,

```text
A_X intersect (G join A_Y)=G.                        (3.1)
```

#### Proof

For every `C in G` and `D in A_Y`, independence gives

```text
int_(C times D) f(x)d(mu times nu)
 =nu(D)int_C f dmu
 =int_(C times D) E_mu(f|G)(x)d(mu times nu).         (3.2)
```

A monotone-class argument therefore identifies the conditional
expectation onto `G join A_Y`:

```text
E_(mu times nu)(f|G join A_Y)=E_mu(f|G).              (3.2a)
```

If `f=f(x)` is also measurable with respect to `G join A_Y`, the left side
equals `f`; hence `f` is `G`-measurable.  Apply this to indicators and use
completion.  QED.

### Theorem 3.2 (the invariant section law is the whole first role)

The map

```text
Phi:(X_0,mu_0,S_0)->(I,rho,C)                        (3.3)
```

is a mod-zero isomorphism.

#### Proof

By (1.9), the pair `(y,z)=(y,F(x,y))` determines `x`.  But

```text
z=Phi(x)(y),                                          (3.4)
```

and Lemma 3.0 makes the right side an honest measurable function of
`(Phi(x),y)` modulo product null sets.  Hence `x` is measurable with
respect to

```text
sigma(Phi(x)) join sigma(y).                          (3.5)
```

The left side `sigma(x)` is independent of `sigma(y)`, and
`sigma(Phi(x)) subset sigma(x)`.  Lemma 3.1 applied to (3.5) gives

```text
sigma(x)=sigma(Phi(x)) mod 0.                         (3.6)
```

A generating factor map between standard probability spaces is a mod-zero
isomorphism.  Covariance (2.4) makes it a dynamical isomorphism.  QED.

This theorem is special to a triple: the parameter of one row section is
one other role.  With three or more input roles, the whole parameter tuple
need not be recoverable from the resulting section.

---

## 4. Complete evaluation and bistochastic identities

Use Theorem 3.2 to replace `x` by `phi=Phi(x)`.  The full triple law becomes

```text
Lambda(dphi,dy,dz)
 =rho(dphi)mu_1(dy)delta_(phi(y))(dz).                (4.1)
```

### Theorem 4.1 (measurable sharp transitivity)

The three two-coordinate marginals of `Lambda` are

```text
rho times mu_1,
rho times mu_2,
mu_1 times mu_2.                                      (4.2)
```

Each pair of coordinates in (4.1) determines the third.  More precisely,

```text
L:(phi,y)|->(phi,phi(y))                              (4.3)
```

is a mod-zero isomorphism from `rho times mu_1` to
`rho times mu_2`, and

```text
E:(phi,y)|->(y,phi(y))                                (4.4)
```

is a mod-zero isomorphism from `rho times mu_1` to
`mu_1 times mu_2`.

For `mu_1`-almost every `y`, the evaluated section map

```text
ev_y:phi |->phi(y)                                    (4.5)
```

is a mod-zero measure-space isomorphism `(I,rho)->(X_2,mu_2)`.  For
`mu_2`-almost every `z`,

```text
iev_z:phi |->phi^(-1)(z)                              (4.6)
```

is a mod-zero isomorphism `(I,rho)->(X_1,mu_1)`.

#### Proof

Choose a measurable mod-zero inverse `Psi:I->X_0` to `Phi` and use the
joint representative

```text
mathcal E(phi,y)=F(Psi(phi),y).                       (4.6a)
```

All evaluations in this proof mean `mathcal E`; no point evaluation of an
arbitrary equivalence class in `I` is being chosen.  Likewise the inverse
selector is the jointly measurable map

```text
H(y,z)=Phi(D_0(y,z)).                                 (4.6b)
```

The first marginal in (4.2) is the product parametrization.  The second
follows because every row `phi` preserves measure.  The third is the
independence of `B_1,B_2`.  Map (4.3) is the transport (1.8) after replacing
`x` by its isomorphic coordinate `Phi(x)`; its inverse uses `phi^(-1)`.
Map (4.4) is (1.9), whose inverse uses the unique division `D_0(y,z)` and
then `Phi`, equivalently (4.6b).  These are global mod-zero isomorphisms.
Disintegrating (4.4) and its inverse over `y` proves (4.5) by Fubini.
Applying the same argument to the inverse parastrophe and disintegrating
over `z` proves (4.6).  QED.

Let

```text
H(y,z)=Phi(D_0(y,z)),                                (4.7)
```

the jointly measurable inverse selector supplied by (4.4).  Then

```text
H(S_1y,S_2z)=C(H(y,z))                                (4.8)
```

almost everywhere.  Also

```text
(y,z)|->(H(y,z),y)                                   (4.9)
```

is a dynamical isomorphism

```text
(X_1 times X_2,S_1 times S_2)
 congruent (I times X_1,C times S_1).                 (4.10)
```

Thus the section action participates in an exact product conjugacy, not
merely an equality of entropies.

### 4.1 Koopman barycenter

For `phi in I`, define the unitary

```text
V_phi:L2(mu_2)->L2(mu_1),       V_phi f=f o phi.      (4.11)
```

The product `(y,z)` marginal in (4.2) gives

```text
int_I V_phi d rho(phi)=Pi_(1<-2),                     (4.12)
```

in the weak-operator sense, where `Pi_(1<-2)f=(int f dmu_2)1`.
Time covariance is the typed identity

```text
V_(Cphi)=U_1^(-1)V_phi U_2,                           (4.13)
```

for the convention `U_if=f o S_i`.

For almost every pair `y,y'`, define

```text
R_(y',y)=ev_(y') o ev_y^(-1) in Aut(X_2,mu_2).        (4.14)
```

These transition maps obey the exact groupoid identities

```text
R_(y,y)=Id,
R_(y,y')=R_(y',y)^(-1),
R_(y'',y')R_(y',y)=R_(y'',y).                        (4.15)
```

Equations (4.12)--(4.15) are bistochastic and cocycle identities.  They do
not assert that `R_(y',y)` depends on a group difference, that the section
law is convolution idempotent, or that the transition family is
precompact.

---

## 5. Entropy and mixing of the section action

### Corollary 5.1

If the original system `R` is mixing and has zero Kolmogorov--Sinai
entropy, then

```text
(I,rho,C) is mixing and has entropy zero.             (5.1)
```

#### Proof

Factors of a mixing zero-entropy system have the same two properties.  More
strongly, Theorem 3.2 identifies `(I,rho,C)` with `(X_0,mu_0,S_0)`.  QED.

This is a measured statement.  Zero entropy controls the asymptotic name
complexity of each fixed finite partition of `I`; it gives no covering
bound for the weak metric on `Iso`.  Mixing controls correlations of fixed
measurable subsets of `I`; it gives no tightness uniform over all iterated
evaluation maps.  Tightness of the single probability `rho` is automatic
in a Polish space, whereas precompactness of its support is a much stronger
uniform assertion.

If `supp rho` happened to be precompact, its closure would be compact as a
space of sections.  Bare Latin identities still do not make that closure a
group or make `rho` Haar: a composition of two maps `X_1->X_2` is not even
typed until a reference identification is chosen, and the required
independent shared rectangle is absent.  This is exactly why no
compact-group conclusion is recorded here.

---

## 6. A nonprecompact atomless hard-Latin system

This construction satisfies every identity in Sections 1--4 and is fully
equivariant.  Its positive entropy marks the exact unclosed hypothesis.

Let

```text
H=K=(F_2)^Z                                            (6.1)
```

with Haar product measure and bilateral shift `sigma`.  For almost every
`b in H`, let

```text
...<m_(-1)<m_0<m_1<...                                (6.2)
```

be the sites at which `b_m=1`.  Partition `Z` into

```text
J_j={m_j+1,...,m_(j+1)}                               (6.3)
```

and let `pi_b` reverse each finite block `J_j`.  On the null exceptional
set whose marker set is not bi-infinite, put `pi_b=Id`.  The map
`b |->pi_b` is Borel and shift covariant:

```text
pi_(sigma b)=tau_(-1) pi_b tau_1.                    (6.4)
```

Let `P_b` be the Haar-preserving coordinate permutation of `K` induced by
`pi_b`.  With consistent shift conventions, (6.4) is

```text
P_(sigma b)=sigma P_b sigma^(-1).                    (6.5)
```

Put `X_i=H times K` for all three roles and define

```text
F((b,a),(c,u))=(b+c, a+P_bu),                        (6.6)
```

where addition is coordinatewise modulo two.

### Proposition 6.1 (exact hard-Latin stress)

Every row and every column of (6.6) is a measure-preserving mod-zero
isomorphism.  If `X,Y` are independent Haar inputs and `Z=F(X,Y)`, the
three pairs `(X,Y),(X,Z),(Y,Z)` are product and every pair determines the
third.  Moreover, for

```text
S=sigma times sigma                                  (6.7)
```

one has

```text
F(SX,SY)=SF(X,Y).                                    (6.8)
```

The essential row family is not precompact in the weak topology of
`Iso(H times K,H times K)`.

#### Proof

For fixed `(b,a)`, the inverse row map is

```text
(d,v)|->(d-b,P_b^(-1)(v-a)).                         (6.9)
```

For fixed `(c,u)`, the inverse column map is

```text
(d,v)|->(d-c,v-P_(d-c)u).                            (6.10)
```

Both maps are triangular Haar-preserving isomorphisms.  This proves the
Latin and product-marginal assertions exactly as in Lemma 1.1.  Equation
(6.8) follows from (6.5) and the fact that `sigma` is a group automorphism.

Write `theta_(b,a)` for the row map in (6.6).  With the coordinate-action
convention fixed by (6.5), let `q(b)` be the input coordinate read by the
zeroth output coordinate of `P_b`; since every `pi_b` is an involution,
this is `pi_b(0)` under either inverse convention.  For every `k>=0`, the
Bernoulli event

```text
b_(-1)=b_k=1,       b_0=...=b_(k-1)=0               (6.11)
```

has positive probability and makes the block `{0,...,k}` reverse, hence
`q(b)=k`.  Thus `q` has infinite essential range.

On `H times K` put

```text
A=H times {u in K:u_0=1},
A_k=H times {u in K:u_k=1}.                          (6.12)
```

On the positive event `{q(b)=k,a_0=0}` one has
`theta_(b,a)^(-1)A=A_k` modulo null sets.  In the weak topology the sets

```text
D_k={theta:mu(theta^(-1)A triangle A_k)=0}           (6.13)
```

are closed.  The row law gives positive mass to every `D_k`, so its support
meets every one.  If `theta in D_k` and `theta' in D_l`, `k!=l`, then

```text
mu(theta^(-1)A triangle theta'^(-1)A)
 =mu(A_k triangle A_l)=1/2.                          (6.14)
```

Thus the support contains an infinite uniformly separated family for one
of the defining weak-topology tests and is not precompact.  This argument
already includes the affine translations in (6.6).  QED.

The transformation `S` is Bernoulli with entropy `2 log 2`; its row action
has the same entropy by Theorem 3.2.  Thus (6.6) proves that atomlessness,
hard divisions, pairwise independence, exact covariance, mixing, and all
evaluation identities do not imply precompactness when zero entropy is
removed.

---

## 7. A zero-entropy mixing noncompact conjugation law

We now retain zero entropy and mixing of the law on `Iso`, but deliberately
drop the sharp evaluation identity.

Let `(W,eta,R)` be any nontrivial mixing zero-entropy transformation.  There
is a measurable set `A subset W` of positive measure whose return gaps are
unbounded.  One construction is to choose Rokhlin tower bases `E_j` of
heights `h_j->infinity` with

```text
sum_j h_j eta(E_j)<1/2,                               (7.1)
```

and put

```text
A=W minus union_(j,0<=k<h_j)R^kE_j.                  (7.2)
```

The estimate (7.1) makes `eta(A)>1/2`.  Ergodicity makes visits to `A`
bi-infinite almost surely, while each tower gives marker-free runs of
arbitrarily large length on a positive set.

For `w in W`, mark the integers

```text
M(w)={n:R^nw in A}.                                  (7.3)
```

Use the same block reversal as in (6.3) to obtain a permutation `pi_w` of
`Z`.  Let `K=(F_2)^Z` with Haar measure, let `sigma` be its Bernoulli shift,
and define

```text
Phi(w)=P_(pi_w) in Aut(K,Haar).                       (7.4)
```

Then

```text
Phi(Rw)=sigma Phi(w)sigma^(-1).                       (7.5)
```

### Proposition 7.1 (dynamical properties do not force precompactness)

Let `rho=Phi_*eta` and `C(g)=sigma g sigma^(-1)`.  Then `(Aut(K),rho,C)` is
a mixing zero-entropy factor of `(W,eta,R)`, and `supp rho` is not
precompact in the weak topology.

#### Proof

Invariance and the factor statement follow from (7.5).  Factors of a
mixing system are mixing, and entropy cannot increase under a factor.

It remains to prove nonprecompactness quantitatively.  On `E_j`, the
interval `[0,h_j-1]` contains no markers and hence lies in one reflection
block.  With

```text
d_w(n)=pi_w(n)-n,
```

reflection in that block gives

```text
d_w(0)-d_w(h_j-1)=2(h_j-1).                          (7.6)
```

Therefore at least one of `|d_w(0)|,|d_w(h_j-1)|` is at least `h_j-1`.
Splitting `E_j` according to the two alternatives leaves a positive-measure
piece for one of them.  Shift that endpoint to the origin.  Covariance
gives exactly

```text
pi_(R^n w)(0)=pi_w(n)-n=d_w(n),                      (7.7)
```

so the integer random variable `pi_w(0)` has unbounded essential range.

For every integer `k` in this essential range, put

```text
A={u in K:u_0=1},       A_k={u in K:u_k=1},          (7.8)
```

and use the closed weak-topology set

```text
D_k={g:Haar(g^(-1)A triangle A_k)=0}.                (7.9)
```

Then `rho(D_k)>0`, so `supp rho` meets `D_k`; points chosen from distinct
`D_k` are separated by
`Haar(A_k triangle A_l)=1/2` in the pullback test for `A`.  Infinitely many
such `k` exist, proving that `supp rho` is not precompact.  QED.

This law is not sharply bistochastic.  Let

```text
chi_j(u)=(-1)^(u_j),
p_k=rho{g:V_g chi_0=chi_k}.                          (7.10)
```

The countable vector `(p_k)` is a probability distribution, and

```text
int V_g chi_0 d rho(g)=sum_k p_k chi_k,
||sum_k p_k chi_k||_2^2=sum_k p_k^2>0.               (7.11)
```

The constants projection would send the centered `chi_0` to zero.
Therefore (4.12) fails, and the associated evaluation pair is not product.

There is also an entropy check of the same failure.  If a `C`-invariant
zero-entropy law on these binary coordinate permutations had barycenter
equal to the constants projection, then

```text
(g,u)|->(u,gu)                                       (7.12)
```

would be an equivariant factor from `(C times sigma,rho times Haar)`, of
entropy `log 2`, onto the independent Bernoulli pair
`(sigma times sigma,Haar times Haar)`, of entropy `2 log 2`.  Factor
monotonicity of entropy forbids this.

Proposition 7.1 is nevertheless decisive against any argument using only
the sentence “the invariant section action is mixing and zero entropy.”
The sharp evaluation identities must enter essentially.

---

## 8. What remains at zero entropy

Sections 6 and 7 give the exact four-way ledger:

| hard sharp evaluation | mixing | zero entropy | nonprecompact support |
|---|---|---|---|
| yes | yes | no | yes (Proposition 6.1) |
| no | yes | yes | yes (Proposition 7.1) |

The desired forbidden endpoint occupies the unfilled row with all four
entries `yes`.  Neither bare Latin algebra nor abstract entropy dynamics
rules it out.

There is also no valid shortcut from support precompactness to a compact
group.  The section maps form a torsor, not a group.  Their shared-middle
differences obey cancellation identities, but convolution uses independent
middles.  Closing this gap is exactly an additional compatibility theorem,
not a consequence of (4.12) or entropy zero.

If a future theorem established that the sharply transitive law in
Theorem 4.1 has a compact displacement group normalized by time, the hard
triple would reduce to a compact homogeneous extension.  That theorem would
settle this atomless deterministic endpoint, but it is not supplied here
and is not silently identified with the full multiple-mixing conjecture.

---

## 9. General order `r=s+1`

Let input roles be `X_0,...,X_(s-1)` with product measure, and let

```text
Z=F(X_0,...,X_(s-1)) in X_s.                         (9.1)
```

Assume every proper role family is product and every role is recoverable
from the other `s` roles.  Then:

1. For every input `i`, and almost every parameter tuple

   ```text
   a=(x_j)_(j!=i,j<s),                                (9.2)
   ```

   the section

   ```text
   phi_a^i:x_i |->F(x_0,...,x_(s-1))                  (9.3)
   ```

   is a measure-preserving isomorphism `X_i->X_s`.
2. Its law `rho_i` on `Iso(X_i,X_s)` is invariant under

   ```text
   C_i(phi)=S_s phi S_i^(-1),                         (9.4)
   ```

   and `(Iso,rho_i,C_i)` is a mixing zero-entropy factor of the product of
   the remaining input role systems.
3. With `V_phi f=f o phi`,

   ```text
   int V_phi d rho_i(phi)=Pi_(i<-s).                  (9.5)
   ```

   More strongly, if any proper subset of input roles is held fixed and at
   least one input remains averaged, the conditional law of `Z` is
   `mu_s`.  This is the complete resilient/bistochastic identity forced by
   proper independence.
4. Holding all inputs except one fixed gives every parastrophic division
   and every one-coordinate Latin inverse.

The `r=3` generating theorem does not extend.  The parameter in (9.2) has
`s-1` roles.  Distinct parameter tuples may define the same section.  For
example, on an abelian group,

```text
F(x_0,...,x_(s-1))=sum_j x_j                         (9.6)
```

and the section in `x_i` depends on the other coordinates only through
their sum.  Thus `rho_i` can be a proper factor of the parameter product,
and evaluation at one `x_i` is not an isomorphism from the whole parameter
space to `X_s`.

What remains true is an iterated sharp-transitivity statement: after fixing
all parameter roles except one, varying that last role makes the evaluation
map a measure-preserving bijection.  It gives a family of sharp fibers, not
one globally sharp law on `Iso`.

---

## 10. Off-diagonal origin audit

The hypotheses of Sections 1--5 describe an invariant hard joining or an
internal hard factor triple.  They do not say that its law is an ordinary
limit of

```text
(x |->(T^(n_0(m))x,T^(n_1(m))x,T^(n_2(m))x))_*mu     (10.1)
```

along pairwise-separated powers of one fixed `T`.

If such graph origin is available, it supplies a tag at the finite rows,
but none of the operations used above turns that tag into a new identity on
independent samples from `rho`.  In particular:

```text
graph convergence does not commute with conditional division;
two independent rho-sections do not share a graph-stage anchor;
the conditional square is not automatically another graph cluster.      (10.2)
```

The noncompact examples in Sections 6 and 7 are therefore stresses, not
counterexamples to multiple mixing.  A successful graph-specific argument
would have to derive from (10.1) an additional same-stage rectangle or
transition identity absent from arbitrary sharply transitive laws.  No such
identity is assumed in this note.

---

## 11. Quantifier and null-set audit

1. All factor algebras are completed and countably generated; every map is
   interpreted modulo null sets.
2. The section field and its inverse are jointly measurable before passing
   to the weak Polish isomorphism torsor.
3. Fixed-point evaluation on an abstract measure-algebra isomorphism is
   never used without the original jointly measurable representative.
4. Sharp evaluation is asserted only for almost every `y` or `z`, after
   disintegration.
5. Covariance is two-sided and uses invertibility of every `S_i`.
6. Mixing and zero entropy pass only in their valid factor directions.
7. Proposition 6.1 is explicitly positive entropy; Proposition 7.1
   explicitly fails the barycenter identity.
8. For `r>3`, the section law is called a factor, not an isomorphic copy, of
   the remaining-role product.
9. No precompactness, idempotent section law, Haar measure, mediality, or
   compact-group structure is inferred from bare divisions.
10. No invariant hard joining is called an off-diagonal graph cluster
    without a separate ordinary graph-limit proof.

Status: completed/registered.
