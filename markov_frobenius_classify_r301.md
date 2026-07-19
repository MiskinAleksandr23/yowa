# R-301 — The Markov/Frobenius type audit for the all-depth graph hierarchy

## 0. Exact verdict

Fix a least possibly failed order

```text
r=s+1>=3.
```

The genuine same-sequence hierarchy supplies substantially more than one
pairwise-independent joining.  It supplies, in every target orientation and
at every depth,

```text
Bayesian-adjoint Markov channels;
forward and adjoint zero-face naturality;
reducing outer-face squares;
commuting graph-overlap operators;
conditional-replica fiber products;
literal finite-stage inverse graph maps;
and the R-292 internal deterministic factor circuit.              (0.1)
```

These data do **not** form a special dagger Frobenius algebra, a separable
Frobenius object with the Bayesian adjoint as its separability splitting, or
an idempotent target/complement comonoid.  There are three distinct reasons,
which must not be conflated.

1. In the probability-preserving Markov category the Bayesian dagger exists,
   but diagonal copying into the independent product is not a morphism.  In
   the unrestricted stochastic category copying exists, but there is no
   state-independent dagger.  On `L2`, pointwise multiplication is unbounded
   on every nonatomic standard space.  Thus there is no ambient category in
   which all of the desired copy, independent tensor, dagger, and probability
   structures are simultaneously the maps occurring in the hierarchy.
2. Even after making homogeneous Hilbert-space identifications, proper
   two-face productness prevents the constant probability vector from being
   a Frobenius unit.  If one discards the unit and studies only the response
   sector, the first rigidity law which is absent is

   ```text
   A_i C_i=I,          or even          (A_i C_i)^2=A_i C_i.       (0.2)
   ```

   Here `C_i` is the target-to-complement channel and `A_i=C_i^*`.
   Specialness in (0.2) is exactly deterministic recovery from one
   complementary coalition.  Idempotence is already enough to isolate a
   deterministic common factor.
3. Every finite graph channel is invertible and satisfies specialness before
   the graph limit.  But graph convergence is weak.  Multiplication and
   multiplicative domains are not weak-operator continuous.  The exact
   return identity uses a **same-index diagonal product**, whereas Bayesian
   composition and conditional replicas use an **iterated independent-index
   product**.  Constancy of the one `Z`-generator preserves both products but
   does not identify them.

The strongest classification proved below is the following.  For any
Markov channel `C`, if `P=C^*C` is idempotent, then `P` is conditional
expectation onto a factor `F`, and every element of `F` lies in the
multiplicative domain of `C`.  Thus either `F` is trivial and the joining is
product in that orientation, or `F` is a deterministic coalition factor.
If `P=I`, the whole target is determined by one coalition.  If the resulting
factor is finite-dimensional, it is a finite deterministic factor.  No
finiteness conclusion follows merely from standardness or separability.

There is also a sharp model for every missing implication.  For
`0<|rho|<1`, the fair soft-parity law has

```text
C e=rho e tensor e,          A C e=rho^2e.             (0.3)
```

Its multiplication `A` is associative and commutative, `C=A^*` is
coassociative, and the Frobenius equations hold exactly.  It even has an
algebraic Hilbert-space unit.  Nevertheless its Bayesian Frobenius algebra
is not special, its probability vector is not a unit, and its external
channel has scalar multiplicative domain.  The four-atom typed realization
simultaneously has the R-292 internal hard circuit and every finite
conditional-replica identity.  The internal hard map is `D e=e tensor e`,
while the external channel is `C e=rho D e`.  There is no exact cross law
identifying `D` and `C`.

The common-generator structure does yield one useful additional coherence
formula, recorded in (3.18) below, and an operator-valued positive-definite
kernel of all same-index graph words.  Neither yields (0.2).  The first
missing graph axiom is precisely the diagonal-to-iterated product identity,
equivalently strong convergence or norm retention on a nonconstant response
factor.

---

## 1. Fully typed channel ledger

### 1.1 One proper-product joining

Let `lambda` be a joining of probability spaces `(X_i,beta_i)`,
`0<=i<=s`, such that every proper role marginal is product.  Write

```text
Hbar_i=L2(X_i,beta_i),       H_i=L2_0(X_i,beta_i),
Hbar_hat(i)=tensor_(j!=i) Hbar_j,
H_hat(i)=tensor_(j!=i) H_j.                              (1.1)
```

The full target-to-complement channel and its Bayesian adjoint are

```text
mathcal C_i:Hbar_i -> Hbar_hat(i),
mathcal C_i f=E_lambda(f(X_i)|X_hat(i)),

mathcal A_i=mathcal C_i^*:Hbar_hat(i)->Hbar_i,
mathcal A_i g=E_lambda(g(X_hat(i))|X_i).                 (1.2)
```

Both maps are positive, unital, integral preserving contractions.  If
`f in H_i`, then `mathcal C_i f` is orthogonal to every Hoeffding tensor
having a constant leg: pairing with such a tensor tests a proper role
marginal.  Hence the centered response corner is

```text
C_i:H_i->H_hat(i),          A_i=C_i^*:H_hat(i)->H_i.   (1.3)
```

Define the full posterior and replica squares, together with their centered
response corners, by

```text
mathcal P_i=mathcal A_i mathcal C_i:Hbar_i->Hbar_i,
mathcal K_i=mathcal C_i mathcal A_i:Hbar_hat(i)->Hbar_hat(i),

P_i=A_iC_i:H_i->H_i,
K_i=C_iA_i:H_hat(i)->H_hat(i).                         (1.4)
```

These are positive self-adjoint contractions.  `mathcal P_i` fixes the
constants and restricts to `P_i`; similarly for the pure-top corner of
`mathcal K_i`.  Neither centered corner is an identity or a projection in
general.

### 1.2 Every depth and every outer face

At depth `d`, let

```text
H_d=L2_0(Omega_d,eta_d),
C_(d,i):H_d->H_d^(tensor s),
A_(d,i)=C_(d,i)^*.                                    (1.5)
```

For an outer face label `a`, pullback gives the isometry

```text
J_(d,a):H_(d-1)->H_d.                                 (1.6)
```

The genuine same-row construction, not static face consistency alone,
gives in every orientation `i`

```text
C_(d,i)J_(d,a)=J_(d,a)^(tensor s)C_(d-1,i),
A_(d,i)J_(d,a)^(tensor s)=J_(d,a)A_(d-1,i).           (1.7)
```

Every composition in (1.7) is typed as follows:

```text
C_(d,i)J_(d,a), J_(d,a)^(tensor s)C_(d-1,i):
                 H_(d-1)->H_d^(tensor s),

A_(d,i)J_(d,a)^(tensor s), J_(d,a)A_(d-1,i):
                 H_(d-1)^(tensor s)->H_d.             (1.8)
```

Put

```text
Q_(d,a)=J_(d,a)J_(d,a)^*:H_d->H_d,
P_(d,i)=A_(d,i)C_(d,i):H_d->H_d.                      (1.9)
```

Then (1.7) implies

```text
P_(d,i)Q_(d,a)=Q_(d,a)P_(d,i),
P_(d,i)J_(d,a)=J_(d,a)P_(d-1,i).                     (1.10)
```

This is the R-151/R-273 reducing square.  Notice that it says that the
posterior square commutes with an **outer-face** projection.  It does not
say that target and complement conditional expectations commute.

For two outer faces define

```text
R_ab^[d-1]=J_(d,a)^*J_(d,b):H_(d-1)->H_(d-1).        (1.11)
```

Then

```text
R_aa^[d-1]=I,
R_ba^[d-1]=(R_ab^[d-1])^*,
(R_ab^[d-1])_(a,b) is a positive operator Gram matrix. (1.12)
```

The graph origin and all target orientations yield

```text
C_(d-1,i)R_ab^[d-1]
   =(R_ab^[d-1])^(tensor s)C_(d-1,i),

A_(d-1,i)(R_ab^[d-1])^(tensor s)
   =R_ab^[d-1]A_(d-1,i).                              (1.13)
```

The source and target of both sides of the first line are
`H_(d-1)->H_(d-1)^(tensor s)`; those of the second line are reversed.

### 1.3 Conditional replicas

Fix an orientation `i`.  Given a target `Z_i`, let
`Y^1,...,Y^N` be conditionally iid complements with the external kernel.
For bounded `g_1,...,g_N` on the complement,

```text
E product_(t=1)^N g_t(Y^t)
 =int product_(t=1)^N (mathcal A_i g_t)(z_i)d beta_i(z_i). (1.14)
```

For two replicas the Markov transition from one complement to the other is
`mathcal C_i mathcal A_i`; the target posterior square is
`mathcal A_i mathcal C_i`.  These are ordinary categorical compositions.
Adding replicas repeats (1.14); it does not change `mathcal P_i` into a
projection.

At a finite graph stage a remote coordinate is instead an invertible image
of the same source.  If `U_d` is the Koopman unitary and `p_a(m)` is the
marked row, put

```text
V_(ab,m)^[d]=U_d^(p_b(m)-p_a(m)):H_d->H_d.            (1.15)
```

Then, before taking any limit,

```text
(V_(ab,m)^[d])^*=V_(ba,m)^[d],
V_(ab,m)^[d]V_(bc,m)^[d]=V_(ac,m)^[d],
(V_(ab,m)^[d])^*V_(ab,m)^[d]=I.                      (1.16)
```

Equations (1.14) and (1.16) use different products: independent replica
indices in (1.14), and the same graph index `m` in (1.16).

---

## 2. What categorical object is actually present

### 2.1 Dagger versus copying

Let `ProbMark` denote standard probability spaces with marginal-preserving
Markov kernels and independent product as tensor.  Bayesian reversal gives
a dagger: the operator in (1.2) is sent to its Hilbert adjoint, which is
again a marginal-preserving Markov operator.

The deterministic diagonal kernel

```text
Delta:X->X times X,       x |->(x,x)                  (2.1)
```

is not a morphism from `(X,mu)` to `(X times X,mu tensor mu)` unless `mu`
is a point mass.  Indeed, its output law gives the diagonal mass one,
whereas

```text
(mu tensor mu)(diagonal)=sum_x mu({x})^2<1            (2.2)
```

for every nontrivial standard probability law; the sum is zero in the
nonatomic case.  Therefore `ProbMark` has the dagger used by the joining,
but not the cartesian copying comonoid with the required tensor state.

In the category of all stochastic kernels, (2.1) and deletion are
available, but Bayesian reversal depends on a chosen input state and is not
a canonical dagger.  Moving to Hilbert spaces restores the dagger, but the
candidate pointwise multiplication

```text
m(f tensor g)=fg                                      (2.3)
```

is unbounded on a nonatomic probability space.  If `mu(A_n)=epsilon_n->0`
and `f_n=1_(A_n)/sqrt(epsilon_n)`, then

```text
||f_n||_2=1,          ||f_n^2||_2=epsilon_n^(-1/2)->infinity. (2.4)
```

The same obstruction occurs on a countably atomic space whose atom masses
tend to zero.  A bounded special copy/multiply structure which agrees with
the probability algebra's **pointwise** multiplication therefore introduces
a finite-atomic lower-mass hypothesis which is absent from the problem.
(An unrelated orthonormal-basis Frobenius structure on an abstract Hilbert
space would not encode the given measurable algebra.)

### 2.2 The Markov unit already has the wrong type

Take `r=3`, make homogeneous identifications, and tentatively call

```text
m=A:Hbar tensor Hbar->Hbar,       delta=C=m^*.        (2.5)
```

After forgetting the contravariant kernel convention and viewing these as
Hilbert maps, the only probability-compatible candidate unit
`u:C->Hbar` sends `1` to the normalized constant vector `1` (with the
opposite arrow convention, its adjoint is the prescribed probability
state).  For every centered `f`, proper pair productness gives

```text
m(1 tensor f)=0,             m(f tensor 1)=0.         (2.6)
```

Thus `1` cannot satisfy either unit law unless `H=L2_0(mu)={0}`.  A literal
returned-source map has type `H->H`; an outer zero-face map has type
`H_(d-1)->H_d`.  Neither has type `C->H`, so neither can repair (2.6).

Consequently the hierarchy is not a unital Frobenius object in the Markov
category.  The term “Frobenius identity” in R-218 and R-273 refers to exact
intertwining or sector equations, not to the existence of a positive
categorical unit.

### 2.3 The exact commuting squares, and the absent one

In the ambient `L2(lambda)`, let `e_i` and `e_hat(i)` be conditional-
expectation projections onto the target and complement algebras.  Under the
identifications in (1.2),

```text
mathcal C_i=e_hat(i)e_i,
mathcal P_i=e_i e_hat(i)e_i.                          (2.7)
```

The outer-face identities say that the centered restriction `P_i` commutes
with each outer-face
projection `Q_(d,a)`.  The rigidity needed for a deterministic endpoint is
instead

```text
mathcal P_i^2=mathcal P_i.                           (2.8)
```

For two orthogonal projections `E,F`, the corner `EFE` is a projection if
and only if `E` and `F` commute.  To see the nontrivial direction, decompose
`Ran E` into the range and kernel of the projection `EFE`.  On the first
part equality in `||Fx||<=||x||` gives `Fx=x`; on the second,
`<Fx,x>=||Fx||^2=0` gives `Fx=0`.  Self-adjointness then shows that
`Ran E` and its orthogonal complement both reduce `F`.

Hence (2.8) is exactly the missing target/complement commuting square.  It
does not follow from the outer-face commuting squares (1.10).

---

## 3. The constant generator gives a positive-definite graph kernel, not a representation

### 3.1 Same-index graph words

After one common extraction, include every finitely supported integer word
`c=(c_0,...,c_s)` needed in the argument and define

```text
q_c(m)=sum_a c_a p_a(m),
L_d(c)=WOT-lim_(m->omega) U_d^(q_c(m)).               (3.1)
```

The family `L_d` obeys

```text
L_d(0)=I,               L_d(-c)=L_d(c)^*,            (3.2)
```

and is operator-valued positive definite:

```text
sum_(u,v)<f_u,L_d(c_v-c_u)f_v> >=0                   (3.3)
```

for every finite family `(c_u,f_u)`.  Formula (3.3) is the weak limit of

```text
||sum_u U_d^(q_(c_u)(m))f_u||_2^2>=0.                (3.4)
```

For `c=e_b-e_a`, `L_d(c)=R_ab^[d]`.  Thus the face-overlap matrix is the
Kolmogorov Gram kernel of the same-index graph words.  This is a genuine
piece of one-generator structure beyond an arbitrary list of contractions.

One may retain the representing labels and introduce the **diagonal graph
product**

```text
L_d(c) star L_d(c'):=L_d(c+c').                      (3.5)
```

It records the finite-stage product before the weak limit.  It depends on
the chosen common lifts; it is not determined by the limiting operators.
In particular,

```text
L_d(-c) star L_d(c)=I,                               (3.6)
```

whereas ordinary composition gives `L_d(c)^*L_d(c)`, generally a strict
contraction.

### 3.2 Ordinary composition is an iterated-index limit

For bounded vectors `f,g`, ordinary composition is represented by

```text
<L_d(c)L_d(c')f,g>
 =lim_m lim_n <U_d^(q_c(m)+q_(c')(n))f,g>,           (3.7)
```

with the declared inner limit taken first.  The diagonal graph product is

```text
<L_d(c+c')f,g>
 =lim_m <U_d^(q_c(m)+q_(c')(m))f,g>.                 (3.8)
```

No general theorem identifies (3.7) and (3.8).  Conditional replicas use
the iterated-index law (3.7); literal graph returns use (3.8).

This is already sharp for one fixed mixing transformation.  If
`|n_m|->infinity`, then on the full `L2` space

```text
U^(n_m) -> P_1 weakly,
U^(-n_m) ->P_1 weakly,                               (3.9)
```

where `P_1` is projection onto constants.  Nevertheless

```text
U^(-n_m)U^(n_m)=I,
P_1P_1=P_1!=I                                        (3.10)
```

on every nontrivial space.  On `L2_0`, both weak limits are zero while the
same-index return remains the identity.

More generally, if unitaries `V_m` converge weakly to `V`, then

```text
||V_m f-Vf||_2^2 -> ||f||_2^2-||Vf||_2^2.            (3.11)
```

Indeed, expand the square and use weak convergence against the fixed vector
`Vf`.  Consequently the finite specialness law passes to the limit on `f`
if and only if `V_mf->Vf` strongly, equivalently `||Vf||=||f||`.
This is precisely the multiplicative-domain/norm-retention condition, not
a formal consequence of returned-source identities.

### 3.3 Cross-depth coherence from the same generator

The diagonal Koopman generators and face maps satisfy

```text
U_d^n J_(d,a)=J_(d,a)U_(d-1)^n        (n in Z).       (3.12)
```

Passing one weak limit at a time gives, for every retained word `c`,

```text
L_d(c)J_(d,a)=J_(d,a)L_(d-1)(c).                     (3.13)
```

In particular this is R-273's interlevel graph coherence

```text
R_ab^[d]J_(d,c)=J_(d,c)R_ab^[d-1].                  (3.14)
```

Combining (3.14) with the exact face Gram identity, for arbitrary outer
labels `c,e`, yields the fully typed cross-compression equation

```text
J_(d,c)^* R_ab^[d] J_(d,e)
   =R_ce^[d-1] R_ab^[d-1]:H_(d-1)->H_(d-1).          (3.15)
```

Proof: apply (3.14) to `J_(d,e)`, then use
`J_(d,c)^*J_(d,e)=R_ce^[d-1]`.  All the factors on the right commute because
they lie in `W^*(U_(d-1))`.

Equation (3.15) is a licensed ordinary-composition consequence of constancy
which does not multiply two moving weak limits.  It is a
compression identity; it does not say

```text
R_ab^[d-1]R_bc^[d-1]=R_ac^[d-1].                    (3.16)
```

The exact defect in (3.16) is

```text
R_ac-R_abR_bc=J_a^*(I-J_bJ_b^*)J_c.                 (3.17)
```

The block matrix of these defects is positive.  Positivity permits every
principal angle in `[0,1]`; it does not force it to be zero.

Finally, (1.13) and (3.13) give the coherent all-depth equation

```text
C_(d,i)L_d(c)=L_d(c)^(tensor s)C_(d,i),
L_d(c)J_(d,a)=J_(d,a)L_(d-1)(c).                    (3.18)
```

The R-273 zero/unitary spectral theorem is the sharp consequence of the
first line in all orientations.  The persistent base response lies in the
joint zero sector, so (3.18) still supplies no norm retention.

---

## 4. Classification if idempotence or specialness were available

### Theorem 4.1 (idempotent posterior squares)

Let

```text
C:L2(X,mu)->L2(Y,nu)                                  (4.1)
```

be a unital positive integral-preserving contraction whose adjoint is also
Markov.  Put `P=C^*C`.  If

```text
P^2=P,                                                (4.2)
```

then there is a completed sub-sigma-algebra `F subset B_X` such that

```text
P=E_mu(.|F),                                          (4.3)
```

and every bounded `F`-measurable function belongs to `MD(C)`.  Equivalently,
the factor `F` of `X` is deterministically measurable from `Y` under the
coupling defining `C`.

#### Proof

`P` is positive, unital, self-adjoint, integral preserving, and by (4.2)
an orthogonal projection.  If `f in Ran P cap L-infinity`, then `Pf=f`.
Kadison's inequality gives

```text
P(|f|^2)>=|Pf|^2=|f|^2.                              (4.4)
```

The two sides have the same integral, so equality holds almost everywhere.
Polarization of equality in Kadison's inequality gives

```text
P(fg)=fP(g),        P(conj(f)g)=conj(f)P(g)           (4.5)
```

for every bounded `g`.  Hence the bounded fixed space of `P` is a unital
self-adjoint algebra.  Let `F` be the sigma-algebra it generates.

Bounded elements are dense in `Ran P`: if `h=Pg`, approximate `g` in `L2`
by bounded `g_n`; then `Pg_n` are bounded fixed functions and converge to
`h`.  It follows that `Ran P=L2(F)` and proves (4.3).

For bounded `f in L-infinity(F)`,

```text
||Cf||_2^2=<f,Pf>=||f||_2^2.                         (4.6)
```

The nonnegative Kadison defect

```text
C(|f|^2)-|Cf|^2                                      (4.7)
```

has integral `||f||_2^2-||Cf||_2^2=0`, and therefore vanishes.  Apply the
same argument to `f^*` and polarize: `f in MD(C)`.  In the coupling model,

```text
E|f(X)-E(f(X)|Y)|^2=||f||_2^2-||Cf||_2^2=0,          (4.8)
```

so `f(X)` is a measurable function of `Y`.  QED.

### Corollary 4.2 (the endpoint alternatives)

In the proper-product joining setup:

1. If `mathcal P_i` is projection onto constants, then `C_i` vanishes on `H_i`.
   The target is independent of its complement, whose marginal is already
   product; hence the full joining is product.
2. If `mathcal P_i` is a nontrivial projection, its range gives a nontrivial
   deterministic common factor of target `i` and the complementary
   coalition.
3. If `mathcal P_i=I`, then the whole target algebra is recovered from one
   coalition.  On constants plus the centered response corner this is the
   special dagger law `mathcal A_i mathcal C_i=I`.
4. If both `mathcal C_i^*mathcal C_i=I` and
   `mathcal C_i mathcal C_i^*=I` on the full `L2` spaces, the channel is a
   probability-algebra isomorphism.
5. If the range factor in item 2 is finite-dimensional, it is a finite
   deterministic factor.  Countable generation or standardness alone does
   not make it finite.

Thus the classification is complete **conditional on** idempotence.  The
idempotence premise is exactly the unproved one-line multiplicative-domain
descent, not a weaker reformulation.

### Proposition 4.3 (a typed internal/external bridge which would suffice)

Suppose an internal deterministic circuit map and an external channel have
the same typed codomain:

```text
D:H->K,       C:H->K,       D^*D=I,       ||C||<=1.  (4.9)
```

If

```text
D^*C=I,                                                (4.10)
```

then `C=D` and `C^*C=I`.

#### Proof

For every `f`,

```text
||f||^2=<Df,Cf><=||f|| ||Cf||<=||f||^2.              (4.11)
```

Equality throughout gives `||Cf||=||f||` and equality in Cauchy--Schwarz,
so `Cf=Df`.  QED.

Equation (4.10), or an equivalent norm equality, is exactly the missing
cross-Frobenius law.  Replica identities give `C^*C`; the internal circuit
gives `D^*D`; neither gives `D^*C`.

---

## 5. The R-292 deterministic circuit is a differently typed comonoid

Let `B_i` be the minimal response factors of the genuine least-order
cluster, realized by

```text
pi_i:X->Z_i,                 beta_i=(pi_i)_*mu.       (5.1)
```

R-292 proves, using ordered shared-anchor replicas,

```text
B_i subset join_(j!=i)B_j           for every i.     (5.2)
```

For the internal and external laws

```text
kappa=(pi_0,...,pi_s)_*mu,
eta=(pi_0,...,pi_s)_*lambda,                           (5.3)
```

there are measurable internal division maps

```text
F_i:Z_hat(i)->Z_i,       z_i=F_i(z_hat(i))  kappa-a.s. (5.4)
```

The corresponding pullback is an isometry

```text
D_i:L2(beta_i)->L2(kappa_hat(i)),
D_i f=f o F_i,                D_i^*D_i=I.             (5.5)
```

The external channel has the different type

```text
mathcal C_i:L2(beta_i)->L2(product_(j!=i)beta_j).     (5.6)
```

Write `mathsf K_i(z_i,dy)` for its external complement kernel.

Although the coordinate sets in (5.5) and (5.6) look alike, their measures
are `kappa_hat(i)` and the independent product.  There need not be a bounded
identity map between the two `L2` spaces; the measures can be mutually
singular.  Therefore the composition `D_i^*mathcal C_i` is generally
ill-typed.

The exact mixed hierarchy is

```text
kappa(dz_0...dz_s)
 product_i product_(a=1)^(N_i) mathsf K_i(z_i,dy^(i,a)), (5.7)
```

for every fixed finite replica list.  Equation (5.7) says that the external
arms are conditionally independent over the internal root.  It does not
identify one external arm with the internal division map.

Even in the favorable case

```text
kappa_hat(i)=product_(j!=i)beta_j,                    (5.8)
```

so that (5.5) and (5.6) become type-compatible, the equality `D_i=C_i`
does not follow.  Section 6 gives an exact example.  Thus (5.2) is a hard
internal comonoid, while the desired specialness concerns a soft external
Bayesian comonoid.

---

## 6. Explicit soft models satisfying all preceding categorical identities

### 6.1 The binary soft-parity channel

Let `X_0,X_1,X_2` be fair signs with law

```text
P_rho(x_0,x_1,x_2)=2^(-3)(1+rho x_0x_1x_2),
                                      0<|rho|<1.      (6.1)
```

Every proper role marginal is product and the law has full support.  On
`Hbar=span{1,e}`, `e(x)=x`, the target-to-complement channel and its adjoint
are

```text
C1=1 tensor 1,             Ce=rho e tensor e,
A(1 tensor 1)=1,           A(e tensor e)=rho e,
A(1 tensor e)=A(e tensor 1)=0.                        (6.2)
```

Consequently

```text
AC(1)=1,             AC(e)=rho^2e,
(AC)^2(e)=rho^4e.                                  (6.3)
```

Thus `AC` is neither the identity nor an idempotent for
`0<|rho|<1`.  Full support implies `MD(C)=C1`: a target-measurable function
which is also complement-measurable must be constant.

### 6.2 It is an exact non-special dagger Frobenius algebra in finite Hilbert space

Set `m=A`, `delta=C=m^*`, and write `e_0=1`, `e_1=e`,

```text
c_0=1,       c_1=rho.
```

Then

```text
m(e_alpha tensor e_beta)
   =1_(alpha=beta)c_alpha e_alpha,
delta(e_alpha)=c_alpha e_alpha tensor e_alpha.       (6.4)
```

Both associativity and coassociativity follow because a three-fold product
is nonzero only when all three indices agree; its coefficient is
`c_alpha^2`.  On a basis tensor `e_alpha tensor e_beta`, each of the three
Frobenius expressions

```text
delta m,
(m tensor I)(I tensor delta),
(I tensor m)(delta tensor I)                          (6.5)
```

equals

```text
1_(alpha=beta)c_alpha^2 e_alpha tensor e_alpha.      (6.6)
```

For `rho!=0`, the algebraic unit is

```text
u=1+rho^(-1)e.                                       (6.7)
```

Indeed `m(u tensor e_alpha)=e_alpha=m(e_alpha tensor u)`.
But `u` takes one negative value whenever `0<|rho|<1`, so it is not a
probability/Markov state.  The probability vector `1` fails the unit law by
(2.6).

Finally,

```text
m delta(e_alpha)=c_alpha^2e_alpha,                    (6.8)
```

so the dagger Frobenius algebra is not special.  Abstractly one can
renormalize its separability splitting because `rho!=0`, but that splitting
is no longer the Bayesian adjoint `C` and is not the joining channel.  This
distinguishes algebraic separability from the requested probabilistic
specialness.

### 6.3 Internal hard circuit plus external soft channel

Let a four-atom source be `X=F_2^2` with uniform law.  Define signs

```text
a(u,v)=(-1)^u,       b(u,v)=(-1)^v,
c(u,v)=a(u,v)b(u,v).                                 (6.9)
```

The internal law of `(a,b,c)` is uniform on `abc=1`; every two signs are
independent and each sign is a deterministic function of the other two.
Thus in every orientation

```text
D e=e tensor e,             D^*D=I.                  (6.10)
```

Use externally the law (6.1), with the three roles typed by `a,b,c`.  Then

```text
C e=rho D e,
D^*C e=rho e,
C^*C e=rho^2e.                                      (6.11)
```

The internal complement law is product, so every operator in (6.11) is
well typed.  Nevertheless neither cross-specialness nor external
specialness holds.

Conditional on the target sign, let `(Y_1^t,Y_2^t)` be iid external
complement replicas.  Their parity signs satisfy

```text
E(Y_1^tY_2^t | X_0)=rho X_0.                         (6.12)
```

Therefore the strong law recovers `X_0` from infinitely many replicas, but
one replica has error `(1-|rho|)/2`.  This model has, simultaneously,

```text
all target orientations;
proper product role marginals;
the internal deterministic factor circuit;
every finite conditional-replica identity (5.7);
response minimality;
and scalar one-line multiplicative domains.          (6.13)
```

Adding independent nondegenerate BSC observations along a zero-entropy
constant source gives exact all-noise path recovery without changing
(6.11).  This is a categorical and probability-channel stress, not a
mixing off-diagonal counterexample: it lacks the fixed one-generator graph
recursion.

### 6.4 A strict positive first commuting square

For completeness, the soft obstruction persists after imposing the full
first row/column commuting-square package.  For `|rho|<1/3`, put

```text
nu_rho(x)=(1+rho x)/2,

Q_rho(x_0,x_1,x_2)
 =1/8[1+rho sum_i x_i
        +rho^2 sum_(i<j)x_ix_j+rho x_0x_1x_2].       (6.14)
```

Sample row and column syndrome triples `R,C` with

```text
P(R=r,C=c)
 =1_(product r=product c)
   Q_rho(r)Q_rho(c)/nu_rho(product r),               (6.15)
```

then choose a `3 by 3` sign matrix uniformly subject to

```text
product_j X_ij=R_i,          product_i X_ij=C_j.     (6.16)
```

Every fiber in (6.16) has `2^4` elements.  Direct fiber counting gives:

```text
every row and column has law P_rho;
every two rows, and every two columns, are independent;
crossing complete row and column are conditionally independent
over their common cell;

E[X_ij | columns l,m]=rho X_ilX_im,
E[X_ilX_im | column j]=rho X_ij,                     (6.17)
```

and the transposed equations.  Thus both forward and adjoint channel
identities and the complete first commuting Markov square hold while the
response eigenvalue remains `rho^2`.  The first commuting square therefore
does not imply (0.2).

This finite model is explicit and strictly positive.  It is not claimed to
satisfy the infinite same-sequence graph recursion.  In fact no fixed-soft
all-depth completion with every R-151 identity is being inserted here.

### 6.5 Finite noisy quasigroups in every arity

The same obstruction is not binary-specific.  Let `G` be a finite abelian
group, let `nu` be a full-support noise law, and put on `G^r`

```text
lambda_nu(x_0,...,x_s)
 =|G|^(-(r-1)) nu(sum_i x_i).                         (6.18)
```

Every proper role marginal is uniform product: an omitted uniform
coordinate makes the sum uniform.  For a character `chi`,

```text
C_i chi
 =hat(nu)(chi) product_(j!=i) conjugate(chi(x_j))    (6.19)
```

up to the harmless orientation convention.  Hence

```text
C_i^*C_i chi=|hat(nu)(chi)|^2 chi.                   (6.20)
```

The internal Haar law on `sum_i x_i=0` gives the deterministic quasigroup
division `D_i` with `D_i^*D_i=I`.  Whenever
`0<|hat(nu)(chi)|<1`, the external character sector is soft and violates
specialness exactly as in (6.11).  Full support again makes every external
one-line deterministic common factor trivial.

---

## 7. The first missing axiom, formulation by formulation

The phrase “the first missing Frobenius axiom” has three answers because
three categories are in play.

1. **Strict Markov Frobenius object.**  The first missing datum is a
   well-typed Markov unit/copy.  Proper productness forces (2.6), and the
   diagonal copy does not preserve the independent product state.
2. **Homogeneous Hilbert-space Frobenius semialgebra.**  Associativity and
   the Frobenius equations can hold exactly, as (6.4)--(6.6) show.  The
   first rigidity axiom then missing is specialness `AC=I`; even
   idempotence `(AC)^2=AC` is absent.
3. **Lifted graph category with labelled representatives.**  Finite graph
   return gives `V_m^*V_m=I`, or equivalently star-specialness (3.6).  The
   missing axiom is that the diagonal graph product `star` agree with
   ordinary Bayesian composition.  By (3.11), this is precisely strong
   convergence/norm retention.

A categorical separability idempotent different from `C=A^*` is irrelevant:
it changes the Bayesian channel.  A “commuting square” involving outer-face
projections is also insufficient: the required commuting square is the
target/complement square (2.8).

The constancy of the one `Z`-generator across all depths yields the
positive-definite word kernel (3.1)--(3.4), interlevel naturality (3.13),
cross-compression (3.15), and simultaneous channel coherence (3.18).  It
does not yield a unit, specialness, or diagonal-to-iterated limit exchange.
Any additional equation with that consequence must distinguish a common
fixed automorphism at unbounded master stages from the varying-conjugate
microstates of R-295 and must supply one of the norm-retention conditions
of Theorem 4.1.

---

## 8. Line-by-line type and convergence audit

1. `C_(d,i)J_(d,a)` and `J_(d,a)^(tensor s)C_(d-1,i)` both map
   `H_(d-1)` to `H_d^(tensor s)`.
2. `A_(d,i)J_(d,a)^(tensor s)` and `J_(d,a)A_(d-1,i)` both map
   `H_(d-1)^(tensor s)` to `H_d`.
3. `C_(d,i)R` and `R^(tensor s)C_(d,i)` both map `H_d` to
   `H_d^(tensor s)`; their adjoints have the reverse type.
4. `R_ab^[d]J_(d,c)` and `J_(d,c)R_ab^[d-1]` both map `H_(d-1)` to
   `H_d`.  Equation (3.15) is therefore an endomorphism of `H_(d-1)`.
5. `D_i^*mathcal C_i` is not written unless `kappa_hat(i)` and the independent
   product have first been identified as the same measure object.  Equality
   of coordinate sets is not enough.
6. The role factors `B_i` are typed.  They are not silently identified with
   one another merely because all live inside the same physical source.
7. Full graph target-to-complement codomains at finite stages carry singular
   graph marginals, not the limiting product marginal.  Therefore there is
   in general no fixed-space WOT sequence of full coalition channels.  The
   one-coordinate Koopman channels in (1.15) are used only for the licensed
   weak-limit audit.
8. `WOT-lim(V_m^*V_m)=I` is true as a limit of the already multiplied
   sequence.  It is not equal in general to
   `(WOT-lim V_m)^*(WOT-lim V_m)`.
9. Adjoints do pass through WOT limits, so `L(-c)=L(c)^*` is licensed.
   Products do not, so no cocycle or specialness identity is inferred.
10. Replica limits are finite and ordered before the replica number is
    increased.  Infinite empirical recovery is not called one-sample
    recovery.
11. The soft models prove failure of categorical implications.  None is
    asserted to be a mixing `Z`-off-diagonal counterexample.
12. Theorem 4.1 is a conditional classification, not a proof that the
    genuine hierarchy has an idempotent posterior square.

---

## 9. Registry conclusion

The exact categorical object carried by the genuine hierarchy is

```text
a family of Bayesian dagger Markov contractions,
natural for reducing outer-face embeddings,
equivariant for an operator-valued positive-definite graph-word kernel,
with ordinary-composition replica fiber products,
and with a separately typed internal deterministic circuit.             (9.1)
```

It is not a special dagger Frobenius object.  If specialness or even
idempotence of one external posterior square were proved, Theorem 4.1 would
produce the required deterministic coalition factor (finite when the
carrier is finite-dimensional), and the existing medial/Latin endpoint
theorems could be applied.  The exact unproved bridge is

```text
same fixed generator + all-depth graph/replica coherence
   => diagonal graph product = ordinary Bayesian composition
      on a nonconstant response factor
   => norm retention / external one-sample MD.                         (9.2)
```

The binary soft Frobenius algebra, the four-atom internal/external circuit,
the strict positive row/column square, and the finite noisy-quasigroup
family satisfy every respective exact categorical axiom preceding the
missing specialness law and violate that law explicitly.  They fail the
fixed one-generator all-depth graph origin, exactly where (9.2) would have
to enter.

**Status:** completed/registered.  Reopen this route only with a new
identity comparing the same-index graph product with the ordered
independent-index product, or with a direct strong-convergence/norm-retention
theorem on a nonconstant response factor.
