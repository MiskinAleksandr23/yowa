# R-345 — Deterministic Latin skews: finite reversors, singular graph tangents, and the exact medial closure

## 0. Scope and conclusion

Let `(X,B,mu)` be a standard probability space, let `T` be an invertible
measure-preserving transformation, and let

```text
F:X times X -> X                                             (0.1)
```

be a jointly measurable **measured full Latin operation**.  Thus, modulo
the appropriate product-null sets, almost every row and almost every
column of `F` is a measure-preserving mod-zero isomorphism and there are
jointly measurable divisions `D_1,D_0` satisfying

```text
D_1(x,F(x,y))=y,        F(x,D_1(x,z))=z,
D_0(y,F(x,y))=x,        F(D_0(y,z),y)=z.                   (0.2)
```

Assume also the equivariance identity

```text
F(Tx,Ty)=T F(x,y).                                         (0.3)
```

On `X^2` put

```text
R(x,y)=(Tx,Ty),
E(x,y)=(y,F(x,y)),
Q(x,y)=(Tx,F(x,y)).                                       (0.4)
```

The point of this note is to distinguish three different levels which
must not be conflated.

1. Bare Latin equivariance makes `E,Q` invertible elements of `C(R)` and
   gives a reversible second-order recurrence, an exact orbit of
   conjugates, and a three-consecutive-factor complement law.  It does
   **not** make `F` medial.
2. At an off-diagonal scale `(0,p_m,q_m)` there are concrete product-space
   transitions `epsilon_m,kappa_m` which satisfy much stronger reversor
   identities.  They represent `E,Q` only in a moving singular graph
   state.  They do not converge to `E,Q` as Koopman operators, and their
   products cannot be passed to the limit.
3. Homogeneous off-diagonal graph origin does permit one nonlinear
   operation to pass to the limit: coordinatewise application of the
   fixed `F` to two independent rows.  All role-pair marginals are exactly
   `mu^2`, so a uniform rectangle approximation is available.  The result
   is the medial identity.  It makes `E,Q` and every conjugate an
   automorphism of the coordinatewise product quasigroup.  The measured
   Toyoda--Bruck rectification then excludes a nontrivial mixing
   zero-entropy system.

An explicit order-six Bernoulli operation satisfies every identity in
level 1 and the standalone finite transition algebra of level 2, but is
nonmedial.  It also gives positive-measure failures of the tempting
serial limit identities.  What it does not have is off-diagonal graph
origin.  Thus the homogeneous graph endpoint is closed, while no
conclusion about the bare atomless zero-entropy Latin endpoint is smuggled
in.

All maps and identities below are interpreted in completed probability
algebras.  No diagonal evaluation of a product-a.e. identity is used.

---

## 1. Bare deterministic skew algebra

Let `W_A h=h o A` denote the Koopman operator of an automorphism `A`.
Write

```text
iota_0 f=f tensor 1,             iota_1 f=1 tensor f,
Delta f(x,y)=f(F(x,y)).                                   (1.1)
```

### Proposition 1.1 (invertibility, centralization, and generators)

The maps `E,Q` preserve `mu^2`, are invertible modulo null sets, and

```text
E^(-1)(u,v)=(D_0(u,v),u),
Q^(-1)(u,v)=(T^(-1)u,D_1(T^(-1)u,v)).                    (1.2)
```

They commute with `R`.  On the two coordinate algebras their Koopman
operators obey

```text
W_E iota_0 f=iota_1 f,          W_E iota_1 f=Delta f,
W_Q iota_0 f=iota_0(W_T f),     W_Q iota_1 f=Delta f.      (1.3)
```

Consequently, on the weak-star dense algebra of finite sums of products
of coordinate functions,

```text
W_E((iota_0 f)(iota_1 g))=(iota_1 f)(Delta g),
W_Q((iota_0 f)(iota_1 g))=(iota_0(W_T f))(Delta g).        (1.4)
```

#### Proof

The map `(x,y)->(x,F(x,y))` is a product-preserving isomorphism by the row
Latin property.  Composing it with `T times Id` gives `Q`.  The map
`(x,y)->(y,F(x,y))` is a product-preserving isomorphism by the column
Latin property.  The division equations give (1.2).  Equation (0.3)
gives

```text
ER=RE,                    QR=RQ.                          (1.5)
```

The four equations in (1.3) follow by composing coordinate functions
with (0.4), and multiplicativity of Koopman operators gives (1.4).
`square`

The conclusion is stronger than mere membership in a centralizer: the
images of the two coordinate generators are prescribed.  It is weaker
than any relation between `E` and `Q` themselves.

### Proposition 1.2 (the reversible recurrence factor chain)

For `z=(x,y)` define a bi-infinite sequence `X_j(z)` by

```text
X_j=pi_0 o E^j.                                           (1.6)
```

Then

```text
X_0=x,                  X_1=y,
X_(j+2)=F(X_j,X_(j+1)),
X_j=D_0(X_(j+1),X_(j+2))                 for every j.     (1.7)
```

For every `j`, the triple

```text
(X_j,X_(j+1),X_(j+2))                                   (1.8)
```

has law

```text
Lambda_F=Law(a,b,F(a,b)),        a,b independent mu.      (1.9)
```

Every two of the three factors

```text
D_j=sigma(X_j), D_(j+1), D_(j+2)                         (1.10)
```

are independent and generate the whole probability algebra of `X^2`.
Moreover `R` leaves every `D_j` invariant and induces `T` on it:

```text
X_j o R=T X_j.                                            (1.11)
```

#### Proof

The first coordinate of `E^jz` and the first coordinate of `E^(j+1)z`
are the two coordinates of `E^jz`.  Applying `E` proves the forward
recursion, and (1.2) proves the backward recursion.  Since `E` preserves
`mu^2`, every adjacent pair `(X_j,X_(j+1))` is product and generating, so
(1.8) has (1.9).  The pairs `(X_j,X_(j+2))` and
`(X_(j+1),X_(j+2))` are respectively the row and column Latin shears of
the adjacent product pair.  They too are product and generating.  Finally
`ER=RE` proves (1.11).  `square`

Thus this `E`-chain is not the shear-power chain of R-336: here every two
coordinates at distance at most two are complements.  Nothing follows
for larger distances.

### Proposition 1.3 (all conjugates are local edge surgeries)

For `j in Z` put

```text
P_j=E^(-j) Q E^j.                                         (1.12)
```

Then

```text
P_(j+1)=E^(-1)P_jE,              P_jR=RP_j,               (1.13)
X_j o P_j=T X_j,                 X_(j+1) o P_j=X_(j+2).   (1.14)
```

If `Y_k=X_k o P_j`, then the complete action of `P_j` is determined by

```text
Y_j=T X_j,                       Y_(j+1)=X_(j+2),
Y_(k+2)=F(Y_k,Y_(k+1)),
Y_k=D_0(Y_(k+1),Y_(k+2)).                                (1.15)
```

In particular, in factor notation,

```text
P_j^(-1)D_j=D_j,                 P_j^(-1)D_(j+1)=D_(j+2), (1.16)
```

where the first equality is equality of sigma-algebras; on its chosen
coordinate `P_j` acts by `T`, not pointwise.

#### Proof

The first equation of (1.13) is conjugacy algebra and the second follows
from `ER=RE=QR`.  Since `E^jz=(X_j,X_(j+1))`, applying `Q` changes this
pair to `(T X_j,X_(j+2))`; shifting back gives (1.14).  Every state in the
`E`-chain obeys (1.7), which gives (1.15).  Formula (1.16) is its
probability-algebra version.  `square`

Equations (1.12)--(1.16) are the complete universal conjugacy information
available from the definitions.  In particular, they do not assert that
different `P_j` commute, that the conjugacy orbit is periodic, or that a
product of adjacent surgeries is a diagonal power.

---

## 2. The exact finite-scale reversor algebra

Suppose now that a three-time row has been normalized to

```text
(0,p_m,q_m),
|p_m|, |q_m|, |q_m-p_m| -> infinity.                     (2.1)
```

Normalization is legitimate for arbitrary signed original times: replace
the base point by `T^(n_0(m))x` and put
`p_m=n_1(m)-n_0(m)`, `q_m=n_2(m)-n_0(m)`.

Let

```text
g_m(x)=(x,T^(p_m)x)                                      (2.2)
```

and define product-space automorphisms

```text
epsilon_m(u,v)=(v,T^(q_m)u),
kappa_m(u,v)=(Tu,T^(q_m-p_m)v).                          (2.3)
```

They are chosen so that, exactly at the finite stage,

```text
epsilon_m g_m(x)=(T^(p_m)x,T^(q_m)x),
kappa_m g_m(x)=(Tx,T^(q_m)x).                            (2.4)
```

Write `d_m=q_m-p_m`, `r_m=d_m+1`, and

```text
C_m=epsilon_m kappa_m epsilon_m^(-1).                    (2.5)
```

### Theorem 2.1 (finite reversibility and word reduction)

For every `m`, with no limiting argument,

```text
epsilon_m^2=R^(q_m),                                     (2.6)
C_m=T^(d_m) times T
   =epsilon_m^(-1) kappa_m epsilon_m,                    (2.7)
[kappa_m,C_m]=Id,                                        (2.8)
kappa_m C_m=C_m kappa_m=R^(r_m),                         (2.9)
epsilon_m kappa_m=C_m epsilon_m,
epsilon_m C_m=kappa_m epsilon_m.                         (2.10)
```

Consequently

```text
epsilon_m^(2a)=R^(a q_m),
epsilon_m^(2a+1)=R^(a q_m)epsilon_m                     (2.11)
```

for every `a in Z`, and

```text
epsilon_m^j kappa_m epsilon_m^(-j)
 =kappa_m  if j is even,
 =C_m      if j is odd.                                  (2.12)
```

Every word in `epsilon_m^(+-1),kappa_m^(+-1),R^(+-1)` can
therefore be reduced to

```text
R^a kappa_m^b C_m^c epsilon_m^e,
a,b,c in Z, e in {0,1}.                                  (2.13)
```

#### Proof

The inverses are

```text
epsilon_m^(-1)(u,v)=(T^(-q_m)v,u),
kappa_m^(-1)(u,v)=(T^(-1)u,T^(-d_m)v).                   (2.14)
```

Direct substitution gives (2.6) and

```text
epsilon_m kappa_m epsilon_m^(-1)(u,v)
 =(T^(d_m)u,Tv).                                         (2.15)
```

Because `epsilon_m^2` is a diagonal power and every map in (2.3)
centralizes `R`, conjugation by `epsilon_m` and by its inverse agree on
`kappa_m`, proving the second equality in (2.7).  The two coordinate-power
maps in (2.3) and (2.15) commute and their product is
`T^(d_m+1) times T^(d_m+1)`, which proves (2.8)--(2.9).
Equations (2.10)--(2.13) follow algebraically.  `square`

The especially tempting form of (2.7)--(2.9) is

```text
epsilon_m kappa_m epsilon_m^(-1)
       =R^(r_m) kappa_m^(-1).                            (2.16)
```

Thus `epsilon_m` reverses `kappa_m` up to a divergent diagonal drift.
No analogue of (2.6), (2.9), or the parity collapse (2.12) has yet been
proved for `E,Q`.

---

## 3. Graph-state convergence is not operator convergence

Let

```text
omega_m(H)=integral H(x,T^(p_m)x) dmu(x)                 (3.1)
```

be the graph state of `g_m`, and let `tau(H)=integral H dmu^2`.  Assume
the homogeneous graph convergence

```text
lambda_m=(x |->(x,T^(p_m)x,T^(q_m)x))_*mu
          ->Lambda_F.                                    (3.2)
```

Convergence is in the joining topology, hence initially for products of
one-coordinate bounded observables.  Put

```text
A=L_infinity(mu) algebraic_tensor L_infinity(mu),         (3.3)
```

the finite rectangle algebra on `X^2`.

### Proposition 3.1 (the exact one-step tangent identities)

For every fixed `Phi,Psi in A`,

```text
omega_m(Phi (Psi o epsilon_m))
       ->tau(Phi (Psi o E)),                              (3.4)
omega_m(Phi (Psi o kappa_m))
       ->tau(Phi (Psi o Q)).                              (3.5)
```

The same holds with complex conjugation on either fixed test, so these are
matrix-coefficient identities on the fixed rectangle algebra.

#### Proof

It suffices by bilinearity to take

```text
Phi=a tensor b,                 Psi=c tensor d.           (3.6)
```

Then the left side of (3.4) is

```text
integral a(x)[b c](T^(p_m)x)d(T^(q_m)x) dmu(x),           (3.7)
```

which converges by (3.2) to

```text
integral a(u)b(v)c(v)d(F(u,v)) dmu(u)dmu(v).              (3.8)
```

This is its right side.  The left side of (3.5) is

```text
integral [a(c o T)](x)b(T^(p_m)x)d(T^(q_m)x) dmu(x),      (3.9)
```

and (3.2) gives exactly

```text
integral a(u)b(v)c(Tu)d(F(u,v)) dmu(u)dmu(v).             (3.10)
```

`square`

These identities explain why `E,Q` are natural tangent maps.  They do not
say that `epsilon_m,kappa_m` converge to them on the product space.

### Proposition 3.2 (ordinary weak operator limits)

Assume `T` is mixing and let `P` be projection onto the constants in
`L2(mu)`.  With `U=W_T`, on elementary tensors one has

```text
W_(epsilon_m)(f tensor g)=U^(q_m)g tensor f,
W_(kappa_m)(f tensor g)=Uf tensor U^(d_m)g,
W_(C_m)(f tensor g)=U^(d_m)f tensor Ug.                  (3.11)
```

Therefore, in the weak operator topology,

```text
W_(epsilon_m) -> [f tensor g |-> Pg tensor f],
W_(kappa_m)   -> U tensor P,
W_(C_m)       -> P tensor U,                              (3.12)
W_(R^(r_m))   -> P tensor P.                              (3.13)
```

None of the first three limits is the unitary Koopman operator of `E,Q`,
or `EQE^(-1)` on a nontrivial space.

#### Proof

Equations (3.11) follow from (2.3) and (2.15).  Mixing gives
`U^n->P` weakly as `|n|->infinity`; (2.1) gives this for `q_m,d_m,r_m`.
The algebraic tensor product is dense and all operators have norm one, so
the elementary-tensor limits give (3.12)--(3.13).  The displayed limits
have nontrivial kernels or non-dense ranges, whereas Koopman operators of
automorphisms are unitary.  `square`

### Proposition 3.3 (why serial composition cannot be passed)

If the nontrivial mixing system is standard, it is atomless.  For every
`m` the graph

```text
Gamma_m={(x,T^(p_m)x):x in X}                            (3.14)
```

has `mu^2`-measure zero but `omega_m(Gamma_m)=1`.  Hence the graph states
are not uniformly absolutely continuous with respect to `tau`; rectangle
approximation in `L1(mu^2)` gives no uniform approximation in `omega_m`.

In particular, applying (3.4)--(3.5) twice would require tests such as
`Psi o epsilon_m^(-1)`, which vary with `m`.  They are outside the fixed
test quantifiers of (3.2).  The exact output time patterns make the same
failure visible:

```text
C_m g_m(x)=(T^(q_m-p_m)x,T^(p_m+1)x),                    (3.15)
kappa_m C_m g_m(x)
 =R^(q_m-p_m+1)g_m(x)
 =(T^(q_m-p_m+1)x,T^(q_m+1)x).                           (3.16)
```

Thus a matrix coefficient of the first conjugate uses the derived row
`(0,p_m,q_m-p_m)` (with the bounded mate `p_m+1`), while the product uses
the parallelogram

```text
(0,p_m,q_m-p_m+1,q_m+1).                                 (3.17)
```

Neither configuration is controlled by the single row convergence
(3.2).  Forcing (2.6) or (2.9) through the limit is therefore a new
cross-scale multiple-mixing assertion, not a centralizer calculation.

#### Proof

A nontrivial invertible mixing probability system has no atom: an atom
has an orbit of equal positive-mass atoms and hence a finite periodic
factor, which mixing excludes.  Fubini then gives

```text
mu^2(Gamma_m)=integral mu({T^(p_m)x})dmu(x)=0.            (3.18)
```

The remaining statements follow from the quantifiers in Proposition 3.1
and direct application of (2.15), (2.9) to (2.2).  `square`

This is the exact serial-composition barrier.  It is not merely the
observation that weak operator multiplication is discontinuous: even the
topology in which the one-step tangent is visible is a moving singular
state topology.

---

## 4. The parallel operation which graph origin really does preserve

Define the coordinatewise product operation on `X^2` by

```text
M((a,b),(c,d))=(F(a,c),F(b,d)).                           (4.1)
```

It sends `mu^2 times mu^2` to `mu^2`.  Let

```text
Gamma h(z,z')=h(M(z,z'))                                 (4.2)
```

be the corresponding unital state-preserving star-homomorphism from
`L_infinity(X^2)` to `L_infinity((X^2)^2)`.

### Theorem 4.1 (homogeneous graph origin forces mediality)

Under (3.2),

```text
(F times F times F)_*(Lambda_F times Lambda_F)=Lambda_F. (4.3)
```

Consequently

```text
F(F(a,b),F(c,d))=F(F(a,c),F(b,d))                        (4.4)
```

for `mu^4`-almost every `(a,b,c,d)`.

#### Proof

Take independent `x,x'` with law `mu`.  Since a row of `F` preserves
`mu`, the variable `w=F(x,x')` has law `mu`.  Writing
`s_0(m)=0,s_1(m)=p_m,s_2(m)=q_m`, equivariance gives, at every finite
stage and simultaneously in all three roles,

```text
F(T^(s_i(m))x,T^(s_i(m))x')=T^(s_i(m))w.                 (4.5)
```

Thus

```text
(F^3)_*(lambda_m times lambda_m)=lambda_m                 (4.6)
```

exactly for every `m`.

It remains to justify the nonlinear limit.  For fixed bounded `h_i`, put

```text
g_i(u,v)=h_i(F(u,v)).                                    (4.7)
```

Approximate each `g_i` in `L1(mu^2)` by a bounded finite sum of rectangle
functions, truncating without increasing the error.  Under
`lambda_m times lambda_m`, the marginal of every role pair `(u_i,v_i)` is
**exactly** `mu^2`, independently of `m`.  A telescoping product estimate
therefore bounds the approximation error uniformly in `m` by a constant
times the sum of the three fixed `L1(mu^2)` errors.  For rectangle
approximants, convergence factors into two applications of
`lambda_m->Lambda_F`.  Letting the errors tend to zero passes (4.6) to
(4.3).

Two independent samples from `Lambda_F` are

```text
(a,b,F(a,b)),                 (c,d,F(c,d)).               (4.8)
```

Their coordinatewise `F`-image is

```text
(F(a,c),F(b,d),F(F(a,b),F(c,d))).                         (4.9)
```

By (4.3) this has law `Lambda_F`, which is supported on the graph of `F`.
The third coordinate of (4.9) must equal `F` of its first two coordinates,
which is (4.4).  `square`

The proof works because the composition is **parallel across two
independent copies**, so every approximation is controlled by a fixed
`mu^2` role marginal.  This is precisely the control absent from the
serial conjugations in Section 3.

### Theorem 4.2 (all exact skew/conjugacy consequences of origin)

The medial identity (4.4) is equivalent to each of

```text
E M=M(E times E),                                         (4.10)
Q M=M(Q times Q),                                         (4.11)
```

where (4.11) also uses equivariance (0.3) in its first coordinate.  Under
graph origin, `E,Q,R`, their inverses, and every word

```text
A in <E,Q,R>                                              (4.12)
```

are therefore automorphisms of the measured product quasigroup
`(X^2,M)`.  In particular, for every `j in Z`,

```text
P_j M=M(P_j times P_j),                                   (4.13)
Gamma W_(P_j)=(W_(P_j) tensor W_(P_j))Gamma,              (4.14)
P_(j+1)=E^(-1)P_jE,              [P_j,R]=Id.              (4.15)
```

More generally, for every word `A` in (4.12),

```text
Gamma W_A=(W_A tensor W_A)Gamma.                          (4.16)
```

Equations (1.14)--(1.15) and (4.13)--(4.16) hold
simultaneously for every integer `j`; there is no exceptional set
depending on `j`, after taking the countable intersection in the completed
probability algebra.

#### Proof

For `z=(a,b),z'=(c,d)`, the first coordinates of the two sides of (4.10)
are both `F(b,d)`.  Equality of their second coordinates is exactly

```text
F(F(a,c),F(b,d))=F(F(a,b),F(c,d)),                        (4.17)
```

which is (4.4).  For (4.11), the first-coordinate equality is
`T F(a,c)=F(Ta,Tc)` and the second-coordinate equality is again (4.17).
Thus (4.10)--(4.11) follow from Theorem 4.1.  Invertible homomorphisms have
homomorphic inverses, and compositions of homomorphisms are
homomorphisms.  This proves (4.12)--(4.13).  Pulling back the spatial
identity gives (4.14) and (4.16).  The remaining equations were proved in
Proposition 1.3.  Countability of `Z` and of the word group permits one
common conull representative if desired.  `square`

This is the genuine closure of the conjugacy route.  Origin makes every
conjugate a product-quasigroup automorphism, but it does **not** import the
finite-scale relations

```text
E^2=diagonal power,
Ad_E^2(Q)=Q,
Q(Ad_E Q)=diagonal power.                                (4.18)
```

Those are serial identities and remain unsupported.  They are also
unnecessary: (4.10) already is mediality.

---

## 5. Mixing zero entropy closes the homogeneous endpoint

We record the imported result with its exact input.

### Measured medial rectification theorem (R-128)

Let a standard probability algebra carry a jointly measurable binary
operation whose almost-everywhere rows and columns are
measure-preserving mod-zero isomorphisms.  If the medial identity holds
on the fourfold product probability algebra, then there are

```text
a compact metrizable abelian group G with Haar probability m_G,
commuting continuous automorphisms alpha,beta of G,
a constant c in G,
a probability-algebra isomorphism theta:X->G              (5.1)
```

such that

```text
theta(F(x,y))=alpha(theta x)+beta(theta y)+c               (5.2)
```

almost everywhere.  Every probability automorphism of this measured
quasigroup is, in these coordinates, an affine continuous group
automorphism with the corresponding compatibility relations.

No finite entropy, topology on the original `X`, pointwise Latin table,
or continuity of the original `F` is assumed in this theorem.

### Corollary 5.1 (origin forces triviality in the zero-entropy case)

Suppose in addition that `T` is mixing, `h_mu(T)=0`, and (3.2) holds.  Then
the probability algebra is trivial.

#### Proof

Theorem 4.1 supplies the hypothesis of the measured rectification theorem.
Equivariance makes `T`, in the coordinates (5.1), an affine automorphism

```text
x |-> gamma x+t                                           (5.3)
```

of `G`.  Mixing of (5.3) forces its continuous linear part `gamma` to be
ergodic: a nonzero finite orbit of a character would give a nonmixing
finite-dimensional invariant space.  Rokhlin's entropy theorem for
compact abelian group automorphisms says that a nontrivial ergodic
continuous automorphism has positive entropy.  Translation does not
change the entropy of the affine map.  Hence a nontrivial `G` would give
`h_mu(T)>0`, contrary to the hypothesis.  Therefore `G`, and hence the
probability algebra, is trivial.  `square`

The corollary concerns the **homogeneous off-diagonal graph endpoint**.  It
does not assert that bare mixing and zero entropy rule out an equivariant
atomless Latin operation without (3.2).

---

## 6. A fully explicit nonmedial audit of the bare identities

Let `K={0,1,2,3,4,5}` with uniform probability and define `f:K^2->K` by

```text
0  4  5  3  1  2
1  2  3  4  5  0
2  0  1  5  3  4
3  1  2  0  4  5
4  5  0  1  2  3
5  3  4  2  0  1.                                       (6.1)
```

Every row and column is a permutation.  On

```text
X=K^Z,                mu=uniform^Z,              T=shift (6.2)
```

put

```text
F(x,y)_k=f(x_k,y_k).                                     (6.3)
```

Then `T` is Bernoulli and mixing of all orders, and (0.1)--(0.3) hold
everywhere for the canonical representatives.  Propositions 1.1--1.3
therefore hold exactly.  In particular:

```text
E,Q in C(T times T);
all P_j are invertible local edge surgeries;
every three consecutive recurrence factors have pairwise product laws;
all inverse and Koopman generator formulas (1.2)--(1.16) hold. (6.4)
```

For every chosen integer pair `(p,q)`, the separately defined
`epsilon,kappa` also satisfy all finite identities (2.6)--(2.16), since
those use only powers of `T`.  Nevertheless `F` is nonmedial.  At

```text
(a,b,c,d)=(0,0,1,1)                                      (6.5)
```

the two sides of (4.4) are respectively

```text
f(f(0,0),f(1,1))=5,
f(f(0,1),f(0,1))=2.                                      (6.6)
```

The corresponding one-site cylinder has positive `mu^4` measure, so
(4.10)--(4.16) fail as probability-algebra identities.

The same model explicitly rejects the serial promotion (4.18).  Since

```text
E^2(x,y)=(F(x,y),F(y,F(x,y))),                            (6.7)
```

its first output at site zero depends on `(x_0,y_0)`.  It cannot equal
`R^k` almost everywhere for any `k`: for `k=0` the equality
`f(x_0,y_0)=x_0` has probability `1/6`, and for every `k!=0` the variable
`x_k` is independent of `(x_0,y_0)`, so the equality again has probability
`1/6`.

There is also a concrete failure of conjugacy parity.  On the positive
measure cylinder

```text
x_0=x_1=0,                 y_0=y_1=1,                    (6.8)
```

direct use of (6.1) and its column division gives, at site zero,

```text
(E^2 Q E^(-2))(x,y)=(2,5),
Q(x,y)=(0,4).                                             (6.9)
```

Thus `Ad_E^2(Q)!=Q` on a set of positive measure.  The finite parity
collapse (2.12) is genuinely lost.

This stress has entropy `log 6`; it is not a zero-entropy example and is
not an off-diagonal realization of `Lambda_F`.  Indeed Theorem 4.1 proves
that such a realization is impossible precisely because of (6.6).  Its
role is to show sharply that the bare centralizer, recurrence,
reversibility, and conjugacy formulas do not themselves contain the
origin identity.

---

## 7. Exact boundary and registry ledger

### Proposed mechanism

Represent the limiting graph operation by the deterministic centralizer
maps `E,Q`; compare them with the concrete finite-time transitions
`epsilon_m,kappa_m`; use conjugation and reversibility to seek a fixed
cross-scale identity.

### Strongest proved statements

1. Propositions 1.1--1.3 give the complete bare skew and local-conjugate
   calculus, including exact recurrence coordinates and factor actions.
2. Theorem 2.1 gives the finite reversor presentation, in particular
   `epsilon_m^2=R^(q_m)` and
   `kappa_m Ad_(epsilon_m)(kappa_m)=R^(q_m-p_m+1)`.
3. Propositions 3.1--3.3 identify exactly the topology in which one-step
   tangents converge and prove why serial words do not pass to the limit.
4. Theorem 4.1 proves the one legitimate parallel origin closure and hence
   mediality.  Theorem 4.2 gives all word/conjugate comultiplication
   equations generated by it.
5. Corollary 5.1 closes every nontrivial mixing zero-entropy homogeneous
   graph endpoint.

### Exact unresolved step outside the homogeneous endpoint

Without the graph convergence (3.2), no equation in Sections 1--3 forces
mediality, compactness, a finite quotient, or positive entropy.  To use
the finite reversor identities in a typed or non-graph endpoint one would
need a fixed-test theorem controlling one of the derived configurations
(3.15)--(3.17), or uniform absolute continuity of the moving graph states.
Neither follows from qualitative mixing.

### Strength classification

The homogeneous full-Latin off-diagonal graph case is completely closed
and is strictly weaker than the full multiple-mixing conjecture.  Passing
a serial finite word such as (2.9) to the limit would control a new
separated three- or four-time row and is of theorem strength in the
absence of a new uniformity mechanism.

### Concrete tests

Arbitrary signed separated triples; arithmetic-progression shapes
`q_m=2p_m`; nonresonant shapes for which `q_m-2p_m` diverges; the order-six
Bernoulli quasigroup (6.1); centered elementary tensors in the ordinary
weak operator limits; and graph-null indicators exposing the singular
state topology.

### Adversarial objections answered

- Negative times are retained through the difference normalization.
- A weak operator limit is never multiplied.
- Fixed rectangle tests are not replaced by `m`-dependent pullbacks.
- Product-a.e. mediality is obtained using four independent variables,
  not a diagonal substitution.
- The finite parity/reversor presentation is not assigned to `E,Q`.
- Pairwise independence of recurrence factors is not promoted beyond the
  explicitly proved distance-two window.
- The nonmedial Bernoulli stress is not advertised as zero entropy or as
  an off-diagonal cluster.
- The measured affine theorem is invoked only after every one of its full
  Latin and medial hypotheses has been verified.

**Status:** completed homogeneous-origin closure and serial-conjugacy
audit.  The finite reversor route is blocked outside that sector exactly
at moving-singular-state composition, while the legitimate parallel
composition already yields mediality.
