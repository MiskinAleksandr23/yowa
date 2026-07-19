# R-659: replica-hardened stochastic coproducts and synchronized antipodes

## 0. Verdict

Fix a least failed mixing order

```text
r=s+1>=3
```

for an invertible mixing probability-preserving transformation `T`.  After
one common translation, take an arbitrary signed separated row

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,               (0.1)
```

and one ordinary graph-joining subsequence

```text
lambda_m=(Id,T^(p_1(m)),...,T^(p_s(m)))_*mu
          ->lambda!=mu^(s+1).                        (0.2)
```

Every proper marginal of `lambda` is product.  Disintegrating the marked
coordinate gives the Markov coproduct

```text
C:L2(mu)->L2(mu^s),
Cf(y)=E_lambda[f(X_0)|Y=y],
A=C^*C.                                              (0.3)
```

This note combines only the audited ordered scalar-sum identities of R-654
and the conditional-iid/spectral hardening identities of R-656.  The exact
outcome is negative for the proposed antipode step.

1. There is a canonical standard-Borel response statistic

   ```text
   tau(x)=kappa_x=Law_lambda(Y|X_0=x) in Prob(X^s).   (0.4)
   ```

   It is a nontrivial factor of `T`.  Compressing every role to its minimal
   sufficient statistic preserves the nonproduct joining exactly, including
   all proper-product marginals and every pushed finite graph catalogue.
   Infinitely many conditional-iid full-block replicas recover `tau(X_0)`
   almost surely by their empirical law.

2. For every fixed finite number `k` of licensed replicas, spectral-band
   hardening gives maximal correlation arbitrarily close to one as
   `k->infinity`.  It does not give a norm-attaining vector, a finite exact
   decoder, or a deterministic one-block coproduct.  A product of countably
   many increasingly clean parity channels has centered norm one without an
   attained norm-one vector or nonconstant deterministic common data.

3. The genuinely retained synchronized inverse invariant on the response
   factor is a **Gram identity**, not a counit.  If `V_i` is the induced
   Koopman operator on the `i`th typed response factor and

   ```text
   W_m=tensor_i V_i^(-p_i(m)),       R_m=W_m C,
   ```

   then

   ```text
   R_m^*R_m=C^*C=A                              for every m, (0.5)
   R_m ->0 WOT on centered spaces,
   lim_m lim_l R_m^*R_l=lim_l lim_m R_m^*R_l=0.      (0.6)
   ```

   Equivalently, a same-index forward/returned joining has identical first
   and returned response coordinates.  Neither form upgrades `A` to `I`.

4. A compact-group noise model realizes the distinction exactly for every
   finite `r`.  On a compact metrizable abelian group `G` with Haar measure,
   take independent Haar `Y_1,...,Y_s`, an independent environment
   `E~nu`, and

   ```text
   X=E+Y_1+...+Y_s.                                  (0.7)
   ```

   Every proper marginal is product and

   ```text
   C_nu chi=nu_hat(chi) chi^(tensor s),
   A chi=|nu_hat(chi)|^2 chi.                        (0.8)
   ```

   For fixed `E=e`, the affine operation and every division are
   deterministic.  Reusing the same `E` in a synchronized forward/inverse
   catalogue returns the input exactly.  Marginal Markov composition samples
   two independent environments and has multiplier `|nu_hat(chi)|^2`.
   Thus exact synchronized return and (0.5) coexist with a strict soft
   nonproduct channel.

5. Soft convolution is cocommutative, stochastic coassociative, stochastic
   medial, and compatible with every independently generated Markov tree.
   It also satisfies an exact antipode-shaped identity

   ```text
   m(S tensor id)C_nu f=(int f dnu)1                (s=2),    (0.9)
   ```

   but the noise state in (0.9) is not a counit.  On a responding character,
   any positive counit would have to invert `nu_hat(chi)`, which is impossible
   when `0<|nu_hat(chi)|<1`.

6. Even at a hard endpoint, deterministic recovery of the marked role does
   not imply all Latin divisions; all divisions do not imply an identity,
   associativity, a counit, or an antipode.  The finite medial quasigroup

   ```text
   x*y=x+2y on F_3                                   (0.10)
   ```

   is Latin and medial but has no left identity.  The exact balanced
   four-symbol perfect secret from R-133 has a deterministic full-coalition
   decoder and full response factors but no Latin refinement on its shares.

7. A compact-Haar affine conclusion is available only after one has obtained
   one homogeneous product-a.e. operation, jointly measurable
   measure-preserving divisions in every role, and the iid medial matrix
   identity.  Under precisely those hypotheses the measured parastrophic
   theorem of R-128 supplies a compact metrizable abelian Haar model.  None
   of those hypotheses is produced by finite spectral hardening or by (0.5).
   A bare typed or strict Borel quasigroup is not silently a compact group.

The first missing statement is therefore an environment-free Markov
cancellation on the fixed limiting product-marginal spaces.  It is equivalent
to a Dirac posterior/Kadison equality on the responding sector.  The actual
graph catalogues give cancellation only in a larger same-index coupling.
Replacing that coupling by an independent Markov composition is exactly the
unproved step, and soft parity falsifies it for arbitrary stochastic kernels.

No order descent and no proof of multiple mixing is obtained.  The exact
finite calculations are checked by
`verify_r659_hardened_coproduct_antipode.py`.

---

## 1. Least-order operator and ordered-tree input

Put `U^n f=f o T^n` and `H_0=L2_0(mu)`.  Pairwise separation in (0.1)
means

```text
|p_i(m)|->infinity,
|p_i(m)-p_j(m)|->infinity.                           (1.1)
```

Minimality of `r` gives

```text
(pi_I)_*lambda=mu^I
for every proper I subset {0,1,...,s}.               (1.2)
```

Write the two disintegrations

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)=mu^s(dy)K_y(dx),

QH(x)=int H(y)kappa_x(dy),
Cf(y)=int f(x)K_y(dx)=Q^*f(y).                       (1.3)
```

Then `Q` and `C` are positive, unital, integral-preserving Hilbert
contractions, and

```text
C U^n=(U^n)^(tensor s)C,
Q(U^n)^(tensor s)=U^nQ.                              (1.4)
```

If `E_J` is conditional expectation onto a proper set of remote roles,

```text
E_J Cf=(int f dmu)1,
C(H_0) subset H_0^(tensor s).                        (1.5)
```

Moreover,

```text
C|H_0!=0                                             (1.6)
```

because otherwise every rectangle moment of `lambda` would be the product
moment.  Define

```text
A=QC=C^*C.                                           (1.7)
```

It is a positive self-adjoint Markov contraction commuting with `U`.  It is
not known to be a projection or the identity.

The only two-level scalar-sum coproducts used below are the licensed ordered
ones.  For the actual finite leaf array at times

```text
p_i(m)+p_j(l),             1<=i,j<=s,                (1.8)
```

R-654 proves

```text
lim_l lim_m Theta_(m,l) has coproduct
    D=(C^(tensor s))C,

lim_m lim_l Theta_(m,l) has coproduct
    tau D,                                               (1.9)
```

where `tau(i,j)=(j,i)`.  Integer addition gives only

```text
Theta_(m,l)=tau_*Theta_(l,m).                         (1.10)
```

It does not give `D=tau D`.  Nor does it give the one-leg substitutions
needed for coassociativity.  The ancestor-first law in (1.9) is a genuine
relative Markov tree; the full opposite boundary, a common diagonal, and a
same-index collision are not that relative product.

These facts survive without an ordering or positivity assumption on the
`p_i(m)`.  Only (1.1), integer addition, invertibility, and two-sided lower
mixing orders are used.

## 2. The canonical response/sufficient-statistic factor

### 2.1 Standard-Borel construction

Give `X^s` a standard Borel realization.  The space `Prob(X^s)` of Borel
probability measures is standard Borel.  Define

```text
tau_0:X->Prob(X^s),       tau_0(x)=kappa_x,           (2.1)
R_0=sigma(tau_0).
```

A countable measure-determining family `(h_n)` gives the equivalent
description

```text
R_0=sigma(Qh_n:n>=1).                                (2.2)
```

Diagonal invariance of `lambda` permits versions satisfying

```text
kappa_(Tx)=(T^(times s))_*kappa_x                 a.e. (2.3)
```

Hence `R_0` is a `T`-factor.  It is nontrivial by (1.6): a constant
`kappa_x` would equal its barycenter `mu^s` and make `lambda` product.

For every role `i`, define analogously

```text
R_i=sigma(x_i |->Law_lambda(X_(-i)|X_i=x_i)).        (2.4)
```

These factors are typed.  The graph origin does not prove that the `R_i`
are the same subfactor of `X`, or supply canonical measure-preserving
identifications among them.

### Proposition 2.1 (exact minimal sufficient compression)

Compressing every coordinate to (2.4), one role at a time, gives a joining

```text
bar lambda on product_(i=0)^s (Z_i,beta_i)           (2.5)
```

with the following properties.

```text
every proper marginal of bar lambda is product;
bar lambda is nonproduct;
each z_i |->Law(Z_(-i)|Z_i=z_i) is injective mod beta_i;
every finite graph or scalar-sum diagram pushes forward to bar lambda.
                                                               (2.6)
```

The preservation is stronger than preservation of one correlation.  If
`pi_i:X_i->Z_i` is the response map and

```text
mu_i(dx_i)=int beta_i(dz_i) r_i(z_i,dx_i),           (2.7)
```

then the same reconstruction kernel `r_i`, independent of the other roles,
reconstructs both `lambda` and the independent product from their compressed
laws.  Projection and reconstruction are inverse Blackwell garblings.
Consequently equality, total variation, Hellinger affinity, singularity,
and nonproductness are reflected as well as preserved.  Repeating a role
does not shrink it further, so one finite pass is enough.

This is conditional-law sufficiency.  It says that the **law-valued** map
determines the compressed coordinate.  It does not say that one draw from
that law determines the coordinate.

### 2.2 Infinite conditional replicas recover exactly

For one typed role write simply `(Z,beta)`, observation space `(W,gamma)`,
and kernel

```text
bar lambda(dz,dw)=beta(dz)kappa_z(dw),
z |->kappa_z injective mod beta.                     (2.8)
```

The countable conditional-iid star is

```text
Lambda^[infty](dz,dw^1,dw^2,...)
 =beta(dz) product_(j>=1)kappa_z(dw^j).              (2.9)
```

Choose a Polish model of `W` and a countable bounded measure-determining
family `(h_n)`.  On the simultaneous convergence set put

```text
Emp(w^1,w^2,...)
 =the unique q satisfying
   int h_n dq=lim_(k->infinity)k^(-1)sum_(j<=k)h_n(w^j)
   for every n.                                     (2.10)
```

The convergence set and `Emp` are Borel; define an arbitrary value off it.
The conditional strong law and the Borel inverse theorem give

```text
Emp(W^1,W^2,...)=kappa_Z,
Z=D(Emp(W^1,W^2,...))                         a.s.   (2.11)
```

on the response-minimal realization.  Thus the infinite-star Bayes operator
is isometric on the response factor.

Every fixed finite marginal of (2.9) is licensed by an ordinary iterated
graph limit.  Equation (2.11), however, is a tail operation after passing to
the limiting amalgam.  It is not a finite graph rectangle, and there is no
uniform theorem allowing its replica number and decoder to move with the
graph stage.

There is also a measure-class wall.  Let

```text
P_infty=int kappa_z^(tensor mathbb N)dbeta(z),
Q_infty=gamma^(tensor mathbb N)                         (2.12)
```

be the two laws on the **countable** observation product `W^mathbb N`.
On infinite sequences, `Emp=kappa_Z` under `P_infty` and `Emp=gamma` under
`Q_infty`.  Since `T` is ergodic and the kernel is nonconstant, the
invariant set `{z:kappa_z=gamma}` has beta-measure zero.  Hence

```text
P_infty perpendicular Q_infty.                      (2.13)
```

This is not a finite-product claim.  For every fixed `k`, put

```text
P_k=int kappa_z^(tensor k)dbeta(z),
Q_k=gamma^(tensor k).                                (2.14)
```

In a finite-alphabet strict-soft channel whose one-row probabilities are all
positive, including noisy parity with `|rho|<1`, `P_k` and `Q_k` are
equivalent for every finite `k`.  Singularity appears only after passing to
the countable replica tail and using the empirical law.  The exact infinite
decoder is therefore supported on a `Q_infty`-null carrier; no such assertion
is made for a fixed finite star.

## 3. Spectral-band hardening and the nonattainment wall

Let `C:L2(beta)->L2(gamma)` be the Bayes operator in (2.8), `Q=C^*`, and
`A=QC`.  In the fixed-`k` star let `C_[k]` be the Bayes operator from `Z` to
`(W^1,...,W^k)` and

```text
alpha_k=||C_[k]|L2_0(beta)||.                        (3.1)
```

### Theorem 3.1 (exact finite-replica energy)

For real `f in L2_0(beta)` with `||f||_2=1`, put

```text
a=<Af,f>>0,       b=||Af||_2,
g=Cf,             S_k=sum_(j=1)^k g(W^j).            (3.2)
```

Then

```text
||S_k||_2^2=k a+k(k-1)b^2,
E[f(Z)S_k]=k a,

alpha_k>=sqrt(k)a/sqrt(a+(k-1)b^2).                 (3.3)
```

Indeed `E[g(W^j)|Z]=Af(Z)` and distinct arms are conditionally independent.
Choosing `f` in a nonzero spectral band `[t,(1+epsilon)t]` of `A` gives
`a/b>=1/(1+epsilon)`.  Therefore

```text
lim_(k->infinity)alpha_k=1                           (3.4)
```

for every nonzero channel.  Norm attainment of `C`, compactness of `C`, a
finite alphabet, and finite entropy are not used.

Equation (3.4) is a supremum statement over both a spectral vector and a
replica number.  It does not say `alpha_k=1` for one finite `k`, and it does
not put a fixed vector in a multiplicative domain.

### 3.2 An exact unattained norm-one top channel

Let

```text
G=product_(n>=1)F_2
```

with Haar measure.  Choose independent noise coordinates `E_n` with

```text
E[(-1)^E_n]=rho_n,       0<rho_n<1,       rho_n->1.  (3.5)
```

For any finite `s`, let `Y_1,...,Y_s` be independent Haar and set

```text
X=E+sum_i Y_i.                                       (3.6)
```

For the finite Walsh character `chi_A`,

```text
C chi_A=(product_(n in A)rho_n)
         product_(i=1)^s chi_A(Y_i).                 (3.7)
```

Thus

```text
||C|H_0||=1,                                         (3.8)
```

but every nonconstant Walsh coefficient is contracted strictly.  Since the
Walsh characters are an orthonormal basis, equality of norms is impossible
for every nonzero centered `L2` vector.  Hence the norm is one and is not
attained; the deterministic common-data algebra is scalar.  Every finite
replica channel again has norm one as a supremum over `n`, still unattained.

This compact standard-Borel model rules out all arguments of the form

```text
spectral norm one -> norm-one vector -> deterministic factor. (3.9)
```

Infinite replicas recover every coordinate by countably many strong laws,
but no finite arm and no finite number of arms has a Dirac posterior.

## 4. Determinism, a.e. quasigroups, and what response minimality omits

For an arbitrary standard-Borel coupling (2.8), the following are
equivalent:

```text
(a) Cf is an isometry for every f in L2(beta);
(b) A=C^*C=I;
(c) Law(Z|W=w) is Dirac for gamma-a.e. w;
(d) there is a Borel D:W->Z with D(W)=Z a.s.;
(e) C(|f|^2)=|Cf|^2 for every bounded f.              (4.1)
```

The equivalence is the equality case for orthogonal projection/conditional
variance.  Response minimality instead says only that
`z |->kappa_z` is injective.  Spectral hardening says only that a sequence of
larger experiments approaches (a) in operator norm.

Suppose the compressed proper-product joining on
`Z_0 times ... times Z_s` satisfies (4.1) in every orientation.  Then there
are product-a.e. maps

```text
F_i:product_(j!=i)Z_j->Z_i,
Z_i=F_i(Z_(-i))                     bar lambda-a.s.  (4.2)
```

and the `F_i` are a.e. parastrophes of one typed relation.  Only after
measure-preserving identifications `J_i:Z_i->Z` make the relation
homogeneous does this become one a.e. full-Latin operation

```text
F:Z^s->Z.                                             (4.3)
```

A decoder in the marked orientation alone is not enough.  An exact finite
countermodel makes this sharp.  Let `U,V,W` be independent uniform elements
of `{0,1,2,3}` and define a fair bit `D=f(U,V,W)` by declaring `f(x,y,z)=1`
when `z` lies in

```text
             y=0    y=1    y=2    y=3
x=0          {0,2}  {1,3}  {2,3}  {0,1}
x=1          {2,3}  {0,2}  {0,1}  {1,3}
x=2          {0,1}  {1,3}  {0,2}  {2,3}
x=3          {1,3}  {0,2}  {1,3}  {0,2}.            (4.4)
```

Every axis line contains two zeros and two ones, so `D` is independent of
every proper coalition of the shares.  All four conditional slices in each
share direction are distinct, so minimal sufficient compression does not
identify share values.  Nevertheless the support `f=1` contains no Latin
square: the only supported permutation rows for `x=0,1,2` are respectively

```text
0321 or 2130,
2013 or 3201,
0123 or 1302,                                         (4.5)
```

and no choice of the first three is columnwise disjoint.  Hence there is no
same-share Latin refinement.  Deterministic perfect privacy and full response
factors therefore do not imply (4.2) in every orientation.

## 5. What synchronized forward/inverse catalogues actually retain

There are two equivalent useful forms of the retained identity.  Both keep
the shared graph index or shared source in the limiting object.

### 5.1 The response-factor retract joining

Let `R=tau_0(X)` be the response statistic from (2.1), and fix one remote
leg `i`.  At finite graph stage put

```text
Y_m=(T^(p_1(m))X,...,T^(p_s(m))X),
R'_m=tau_0(T^(-p_i(m)) T^(p_i(m))X).                 (5.1)
```

The inverse powers are synchronized with the same `m`, so

```text
R'_m=R                                                (5.2)
```

pointwise.  Push the finite joint catalogue forward to the fixed response
factor and pass along the graph subsequence.  Every cluster `Gamma_i` of
`(R,Y_m,R'_m)` satisfies

```text
Gamma_i(dr,dy,dr')=bar lambda_0(dr,dy) delta_r(dr'). (5.3)
```

In particular, for bounded `phi`,

```text
E_Gamma[phi(R')|R,Y]=phi(R),
int phi(R) conjugate(phi(R'))dGamma=||phi||_2^2.     (5.4)
```

Equation (5.3) is a genuine weak-limit identity: equality of two named
coordinates is retained after testing a countable determining algebra.  It
is not a Markov inverse of the one-row kernel.  The returned coordinate in
(5.1) was constructed with the source and the same moving address present.

For comparison, forget `R` after the forward step and resample two posterior
roots independently over `Y`:

```text
bar lambda^square(dr,dy,dr')
 =gamma(dy)K_y(dr)K_y(dr').                          (5.5)
```

Then

```text
int phi(R)conjugate(phi(R'))dbar lambda^square
 =||C phi||_2^2,                                    (5.6)

||phi||_2^2-||Cphi||_2^2
 =int Var(phi(R)|Y=y)dgamma(y).                      (5.7)
```

Thus (5.3) factors as a return kernel depending only on `Y` if and only if
the posterior is Dirac.  Such a factorization makes `R` and `R'`
conditionally independent over `Y`; conditional independence together with
`R=R'` forces `K_y` to be a point mass.  The exact quantity lost by
forgetting the synchronized environment is the variance (5.7).

### 5.2 The synchronized dagger/Gram law

Work on the all-role compressed joining (2.5).  Let `V_i` be the Koopman
unitary induced by `T` on `L2(Z_i,beta_i)`.  Proper faces remain product, so
the centered coproduct has type

```text
C:H_0(Z_0)->tensor_(i=1)^s H_0(Z_i).                 (5.8)
```

Define

```text
W_m=tensor_(i=1)^s V_i^(-p_i(m)),
R_m=W_m C.                                           (5.9)
```

Since `W_m` is unitary,

```text
R_m^*R_m=C^*W_m^*W_mC=C^*C=A                       (5.10)
```

for every `m`.  This is the exact synchronized forward/inverse identity on
the fixed response Hilbert spaces.

Every `Z_i` is a factor of a mixing system and is therefore mixing.  For an
elementary centered tensor `h_1 tensor ... tensor h_s`, (1.1) and weak
tensor convergence give

```text
tensor_i V_i^(p_i(m))h_i ->0 weakly.                 (5.11)
```

Density and boundedness then give

```text
R_m->0 WOT.                                          (5.12)
```

For two independent indices,

```text
R_m^*R_l
 =C^*(tensor_i V_i^(p_i(m)-p_i(l)))C.               (5.13)
```

Holding either index fixed and sending the other down the row makes every
coordinate difference escape.  Hence

```text
lim_m lim_l R_m^*R_l=0,
lim_l lim_m R_m^*R_l=0                              (5.14)
```

in WOT on the centered source space.  Equations (5.10)--(5.14) are valid for
arbitrary signs and every finite `s`.  They show exactly what is retained:

```text
synchronized inverse/forward dagger square:           A=C^*C;
independently indexed/iterated-scale cross-composition:
                                                       0 on H_0. (5.15)
```

There is no derivation of `A=I`.  That equality is precisely the deterministic
posterior endpoint (4.1).

The zero in (5.15) is not the posterior-independent composition (5.5),
whose quadratic form is `||Cphi||_2^2` and whose operator is `A`.  Nor is it
the independently sampled environment composition in (6.12), which also has
multiplier `|nu_hat(chi)|^2`.  The zero belongs specifically to the two
different escaping physical row indices in (5.13)--(5.14), after taking an
iterated scale limit.

### 5.3 Why weak limits do not promote the retract

Already on one leg,

```text
U^(-p_i(m))U^(p_i(m))=I,                             (5.16)
U^(+-p_i(m))->Pi in WOT,
lim_m lim_l U^(-p_i(m))U^(p_i(l))=Pi.               (5.17)
```

Here `Pi f=(int f dmu)1`.  Multiplication is not jointly WOT continuous.
At finite stage the inverse reader lives on the graph of `T^(p_i(m))`; in a
nonatomic system that graph is null for `mu^2`.  After the graph marginal
has converged to product, restriction to the moving graph is not a bounded
map on the fixed `L2(mu^2)` space.  The synchronized catalogue may retain
the diagonal joining (5.3), or the Gram (5.10), but it supplies no normal
kernel on `Y` alone.

## 6. The compact-group environment countermodel

The following one model simultaneously tests standard-Borel kernels, all
finite arities, soft and hard parity, compact Haar systems, stochastic tree
identities, synchronized inverses, and counits.

Let `G` be a compact metrizable abelian group with Haar probability `m`, let
`nu` be any Borel probability on `G`, and fix `s>=2`.  Sample

```text
Y_1,...,Y_s iid m,       E~nu independently,
X=E+sum_(i=1)^s Y_i.                                  (6.1)
```

Denote the law of `(X,Y_1,...,Y_s)` by `lambda_nu`.

### Proposition 6.1 (exact stochastic coproduct)

Every proper marginal of `lambda_nu` is the corresponding Haar product.
The remote marginal is product by construction.  If a proper marginal
contains `X`, it omits at least one Haar `Y_i`; that omitted variable is a
Haar mask, making `X` Haar and independent of all retained coordinates.

The Bayes coproduct is

```text
(C_nu f)(y_1,...,y_s)
 =int_G f(e+sum_i y_i)dnu(e).                        (6.2)
```

For every continuous character `chi`,

```text
C_nu chi=nu_hat(chi) product_i chi(y_i),
C_nu^*C_nu chi=|nu_hat(chi)|^2 chi.                 (6.3)
```

Thus `lambda_nu` is nonproduct whenever some nontrivial Fourier coefficient
is nonzero.  It is hard on the full group exactly when `nu` is a point mass.
Characters on which `|nu_hat(chi)|=1` describe deterministic quotients;
coefficients strictly between zero and one are genuine soft modes.

For `G=F_2`, write signs multiplicatively and choose

```text
nu{E=e}=2^(-1)(1+rho e),       -1<rho<1.             (6.4)
```

Then

```text
lambda_rho(x_0,...,x_s)
 =2^(-(s+1))(1+rho product_(i=0)^s x_i),             (6.5)
```

and (6.3) is `C chi=rho chi^(tensor s)`.  Every conditional probability is
strictly positive when `|rho|<1`, so no finite one-arm posterior is Dirac.

### 6.2 Coassociativity and mediality with fresh environments

Substitute (6.2) into any one output leg.  After the canonical leaf
permutation the result is

```text
int int f(e+e'+sum_(j=1)^(2s-1)z_j)dnu(e)dnu(e').   (6.6)
```

It is independent of the chosen leg.  Hence all one-leg stochastic
coassociative identities hold.  Substituting `C_nu` into all `s` outputs
gives

```text
int f(e_0+...+e_s+sum_(j=1)^(s^2)z_j)
    product_(a=0)^s dnu(e_a),                        (6.7)
```

which is invariant under row/column transpose.  Thus `C_nu` is stochastic
medial and cocommutative.  At depth `d`, a character coefficient is

```text
nu_hat(chi)^N_d,
N_d=1+s+...+s^(d-1).                                (6.8)
```

Every strict soft mode attenuates.  Consequently even equality of the two
ordered laws in (1.9), all-depth stochastic coassociativity, and all-depth
mediality would not remove the soft channel.

### 6.3 Same environment returns; independent environments do not

For fixed `e`, define

```text
F_e(y_1,...,y_s)=e+sum_i y_i,
D_(i,e)(x,y_(-i))=x-e-sum_(j!=i)y_j.                 (6.9)
```

Then, pointwise,

```text
D_(i,e)(F_e(y),y_(-i))=y_i.                         (6.10)
```

Thus the environment-augmented operation is deterministic and has every
division.  The synchronized kernel identity is

```text
int_G delta_(D_(i,e)(F_e(y),y_(-i))) dnu(e)
 =delta_(y_i).                                      (6.11)
```

This is the compact-group realization of (5.3).

The marginal forward kernel is the mixture over `e`.  Composing it with the
marginal inverse independently samples `e,e'` and returns

```text
y_i+(e-e').                                         (6.12)
```

The error law is `nu*check(nu)`, and its character multiplier is

```text
|nu_hat(chi)|^2.                                    (6.13)
```

It is the identity on the full group if and only if `nu` is a point mass.
For the sign model, synchronized return has correlation one, independent
return has correlation `rho^2`, and their endpoint-pair laws have total
variation

```text
(1-rho^2)/2.                                        (6.14)
```

The diagonal coupling of two environment copies and their product coupling
have common mass

```text
sum_(e an atom)nu({e})^2.                            (6.15)
```

Their total variation is one minus (6.15); it is one for a nonatomic
environment.  This is exactly the information carried by the shared
environment/index.

The model is an abstract diagonally invariant joining stress when applied
coordinatewise to Haar Bernoulli processes.  It is not asserted to be a bad
off-diagonal cluster of that all-orders-mixing shift.  Its role is to falsify
purported consequences of the operator, replica, and synchronized-return
identities alone.

## 7. Counits, antipodes, and cancellation in the correct categories

### 7.1 A soft channel satisfies the antipode-shaped identity

For clarity take `s=2` and work first on `C(G)`.  Put

```text
Delta_nu f(y,z)=int f(e+y+z)dnu(e),
S f(x)=f(-x),
mH(x)=H(x,x).                                        (7.1)
```

Then for every `f in C(G)`,

```text
m(S tensor id)Delta_nu f
 =m(id tensor S)Delta_nu f
 =(int f dnu)1.                                     (7.2)
```

Thus an antipode-shaped cancellation identity is compatible with every
noise law, including every strict soft law.  The functional

```text
epsilon_nu(f)=int f dnu                              (7.3)
```

in (7.2) is positive and unital, but for nonpoint `nu` it is not a counit
for `Delta_nu`.

The exact point-mass exceptions are as follows.  If `nu=delta_0`, then
`Delta_nu` is the ordinary group coproduct and `epsilon_nu=ev_0` is its
usual counit.  More generally, if `nu=delta_c`, the counit for the translated
coproduct is

```text
epsilon=ev_(-c).                                     (7.3a)
```

The functional in (7.3) is `epsilon_nu=ev_c`; it agrees with the counit
exactly when `c=-c`, equivalently `2c=0`.  The non-counit conclusion below
concerns nonpoint noise, and in particular every strict-soft responding
mode.

Indeed a positive state `epsilon_sigma(f)=int f dsigma` satisfying

```text
(epsilon_sigma tensor id)Delta_nu=id                 (7.4)
```

would give

```text
sigma*nu=delta_0.                                    (7.5)
```

A convolution of probabilities is a point mass only when both variables
are point masses on the relevant quotient.  Characterwise, (7.4) says

```text
sigma_hat(chi)nu_hat(chi)=1.                         (7.6)
```

Positivity gives `|sigma_hat(chi)|<=1`, so (7.6) is impossible on every
mode with `0<|nu_hat(chi)|<1`.

For an `s`-ary coproduct, a counit in all but the `i`th leg would require
positive states `epsilon_j` such that

```text
(tensor_(j!=i)epsilon_j tensor id_i)C=id.            (7.7)
```

On a diagonal character this becomes

```text
nu_hat(chi) product_(j!=i)epsilon_j(chi)=1,          (7.8)
```

with the same obstruction.  No combination of cocommutativity,
coassociativity, mediality, and (7.2) implies (7.7).

### 7.2 The probability-algebra counit problem

For a hard compact group coproduct on `C(G)`, evaluation at the identity is
the usual positive counit.  If Haar measure is nonatomic, evaluation at one
point is not well defined on `L-infinity(G,m)` equivalence classes and is not
a normal state.  The graph-joining limits control normal Markov maps between
probability algebras; they do not select continuous representatives or a
Haar-null identity point.

The antipode `f(x)->f(-x)` is Haar preserving and therefore does act normally
on `L-infinity`.  Its Hopf identity still contains the singular diagonal
multiplication/evaluation in (7.2).  Thus even after a compact group has been
classified, a topological `C(G)` counit must not be back-propagated through
the earlier measurable weak limits as a normal Markov counit.  In the finite
Haar case points have positive mass and this category distinction disappears.

### Proposition 7.1 (environment-free Markov cancellation criterion)

Let `K:z |->K_z` be a standard-Borel probability kernel and let `L` be a
Markov kernel from its output back to the source.  If

```text
K L(z,.)=delta_z             for beta-a.e. z,        (7.9)
```

then there is a Borel decoder `D` such that

```text
D(Y)=Z                  beta(dz)K_z(dy)-a.s.         (7.10)
```

Indeed `delta_z` is an extreme probability measure, so (7.9) forces
`L_y=delta_z` for `K_z`-almost every `y`; standard-Borel disintegration then
gives a jointly measurable version.  Conversely a decoder gives such `L`.

Therefore a parameter-free Markov left inverse is exactly a Dirac-posterior
statement.  The synchronized identity

```text
int K_e L_e dnu(e)=I                                (7.11)
```

with the same `e` in both factors does not imply

```text
(int K_e dnu(e))(int L_e dnu(e))=I.                 (7.12)
```

Equation (6.12) is an exact counterexample.  The passage from (7.11) to
(7.12) is the missing environment-erasure theorem, not a formal kernel
calculation.

### 7.3 What a genuine positive left inverse would force

Let `B:L2(gamma)->L2(beta)` be a state-preserving positive contraction on
the fixed limiting spaces and suppose it is a left inverse of the Bayes
operator: `BC=I`.  Contractivity gives

```text
||f||_2=||BCf||_2<=||Cf||_2<=||f||_2.               (7.13)
```

Hence `C` is isometric, `A=I`, and (4.1) applies.  Thus a normal positive
cancellation which actually excludes the soft channel is not weaker than
hardness; it is an exact formulation of hardness on the chosen factor.

## 8. Exact hard classification hypotheses

Hardness has three distinct levels.

1. `A=I` in one orientation gives one deterministic full-coalition decoder.
2. `A_i=I` in every orientation gives an a.e. typed quasigroup relation.
3. Homogeneous factor identifications, all jointly measurable
   measure-preserving divisions, and the iid medial matrix identity give a
   measured medial full-Latin operation.

Only level 3 has the compact-Haar conclusion used in the known hard route.
Precisely, assume there are one standard probability space `(Z,beta)`, one
map `F:Z^s->Z`, and jointly measurable divisions such that:

```text
(H1) every coordinate section of F and its division is an invertible
     beta-preserving map modulo null sets;
(H2) the graph joining (F(Y),Y_1,...,Y_s), Y_i iid beta,
     has every proper marginal product;
(H3) for an iid beta s-by-s matrix z_(ij),
     F(F(each row))=F(F(each column)) a.s.;
(H4) the actual factor action S obeys
     F(Sz_1,...,Sz_s)=S F(z_1,...,z_s) a.e.          (8.1)
```

Under (H1)--(H3), the measured parastrophic displacement theorem identifies
`(Z,beta)` modulo null sets with Haar measure on a compact metrizable abelian
group and gives

```text
F(z_1,...,z_s)=alpha_1 z_1+...+alpha_s z_s+c,        (8.2)
```

where the continuous automorphisms `alpha_i` commute.  Under (H4), the factor
action is affine.  A mixing affine automorphism of a compact metrizable
abelian group is mixing of every finite order, so its nonzero graph character
identity contradicts a least-order defect.  In the finite nontrivial case,
mixing already fails.

None of (H1)--(H3) follows from the infinite empirical decoder (2.11), the
norm limit (3.4), the retract (5.3), or the Gram identity (5.10).  The
ordered scalar-sum theorem gives two transposed Markov trees, not (H3).  Even
if (H3) were separately proved for a stochastic kernel, Section 6 shows that
soft noise survives it.

A bare finite or Borel quasigroup also has no automatic Hopf structure.  On
`F_3`,

```text
x*y=x+2y                                                (8.3)
```

is Latin and medial, but

```text
(x*y)*z=x+2y+2z,
x*(y*z)=x+2y+z.                                      (8.4)
```

It is nonassociative, has right identity zero, and has no left identity.
Thus all divisions and mediality do not supply a two-sided counit or an
antipode.  Conversely, a finite nonabelian group has a counit, antipode, and
associative coproduct but need not be medial or cocommutative.  The algebraic
structures must not be interchanged.

## 9. Diagonal/Fubini, signed-time, and all-order audit

### 9.1 Collision laws and independent tree laws are singular

The depth-two ordered Markov tree has leaf marginal `mu^(s^2)`.  On the
common scalar diagonal `m=l`, commutativity of integer addition gives

```text
X_(ij)=X_(ji)                    for i!=j.            (9.1)
```

If `mu` is nonatomic, (9.1) has product-leaf probability zero and
synchronized probability one.  Hence the two leaf laws are mutually
singular.  A nontrivial mixing probability space is nonatomic, so this is
the relevant case.

The index coupling already quantifies the discontinuity.  For `d` scale
slots sampled from `{1,...,N}`, the fully synchronized coupling and the
independent coupling have total variation

```text
1-N^(1-d).                                            (9.2)
```

It tends to one after any identification.  The same-index return in (5.3)
is therefore not obtained as a small perturbation of an ordered/Fubini star.
Spectral hardening occurs in the latter law; cancellation occurs in the
former.

### 9.2 Negative powers supply addresses, not a fixed antipode

For every `i` and `m`, invertibility gives the literal identities

```text
T^(-p_i(m))T^(p_i(m))=Id,
T^(p_i(m))T^(-p_i(m))=Id.                            (9.3)
```

They survive in a same-index catalogue as (5.2) and (5.10).  When the two
indices are independent, the relevant powers are

```text
p_i(l)-p_i(m),                                       (9.4)
```

which escape in either iterated order and mix.  Thus negative times create
no bounded map from the fixed product remote space back to the source.  They
only specify the moving inverse graph correspondence.

Common translation of a signed row, rerooting at any role, and coordinate
permutation preserve pairwise separation and nonproductness.  All formulas
in Sections 1, 2, 3, and 5 use absolute separation; no monotone, positive,
or one-sided time hypothesis has entered.

### 9.3 Fixed finite `r` and induction

Every assertion above is quantified for each fixed finite

```text
s>=2,       r=s+1.                                   (9.5)
```

At a least failed order, only mixing below `r` is used:

```text
order <r gives all proper faces and finite graph-product bounds;
twofold mixing gives WOT escape in (5.11)--(5.14).   (9.6)
```

The response factor, its spectral band, and the required replica count may
depend on `r` and on the selected cluster.  A counit or classification at
one arity does not prove the next arity.  To complete the usual induction,
an exclusion must hold for every finite `r`, every signed separated row,
every graph cluster, and every resulting typed response factor.  The compact
convolution stress (6.1) and noisy parity (6.5) exist at all those abstract
arities.

### 9.4 Static stresses versus scalar graph counterexamples

The following scope distinctions are essential.

```text
soft parity/convolution:  exact standard-Borel joining/kernel stress;
unattained product noise: exact compact-Haar channel stress;
F_3 quasigroup:           exact finite hard algebra stress;
balanced secret (4.4):    exact finite decoder/Latin stress;
common-index graph laws:  genuine identities for the actual T-row.  (9.7)
```

The first four are not asserted to be bad off-diagonal clusters of one
mixing scalar automorphism.  They show that the corresponding proposed
intermediate implication is false without an additional one-orbit
provenance theorem.  Conversely, the exact finite graph identities cannot be
replaced by the conditional independence present only after an ordered
limit.

## 10. Identity and classification ledger

| statement | genuinely obtained? | exact status |
|---|---:|---|
| stochastic Markov coproduct on each typed response factor | yes | minimal sufficient pushforward, (2.5)--(2.8) |
| exact recovery from a countable conditional-iid full-block tail | yes | empirical law, (2.10)--(2.11) |
| fixed-finite replica maximal correlation tending to one | yes | spectral-band bound (3.3)--(3.4) |
| finite norm attainment or finite exact decoder | no | soft parity and (3.5)--(3.8) |
| deterministic one-block coproduct | no | equivalent to `A=I`, (4.1) |
| synchronized response retract | yes | same-index graph identity (5.3) |
| synchronized dagger square | yes | exactly `R_m^*R_m=A`, (5.10) |
| synchronized dagger square equals identity | no | soft convolution has `Achi=|nu_hat|^2chi` |
| independently indexed/iterated-scale cross-composition | yes | WOT-zero on centered factor, (5.14) |
| posterior-independent or independent-environment composition | yes | retains `A`; convolution multiplier `|nu_hat|^2`, (5.6), (6.13) |
| two ordered scalar-sum Markov trees | yes | (1.9), with their order |
| equality of ordered trees, coassociativity, mediality | not derived | even granting all of them leaves soft convolution |
| antipode-shaped shared-environment cancellation | may hold | (7.2) holds for every `nu` |
| positive counit on a strict soft responding mode | impossible | character obstruction (7.6)--(7.8) |
| normal Markov left inverse | not derived | exactly Dirac posterior, Proposition 7.1 |
| all typed Latin divisions | not derived | needs hardness in every orientation; (4.4) tests decoder-to-Latin |
| homogeneous compact-Haar affine law | conditional | requires (H1)--(H3), not bare Borel structure |
| Hopf counit on nonatomic `L-infinity(G,m)` | no normal counit | identity evaluation belongs to `C(G)`, not the probability algebra |

## 11. Exact gap and its strength

The first missing response-factor identity can be stated without Hopf
terminology.  Starting from the genuinely derived retract (5.3), prove that
there is a Markov kernel `L` depending only on the limiting observation such
that

```text
Gamma_i(dr,dy,dr')
 =bar lambda_0(dr,dy)L(y,dr').                       (11.1)
```

Because `Gamma_i{r=r'}=1`, (11.1) is equivalent to a Dirac posterior and
therefore to

```text
C^*C=I                                               (11.2)
```

on that response factor.  The compact convolution model satisfies the
isolated standard-Borel kernel, proper-face, conditional-replica,
stochastic-tree, Gram, and shared-environment return identities, and it
violates the environment-free factorization (11.1)--(11.2) whenever
`0<|nu_hat(chi)|<1`.  Its same-environment return uses information which a
kernel in (11.1) has forgotten.

This scope is essential: the compact convolution joining has **not** been
proved to arise as an off-diagonal graph cluster of one mixing scalar
automorphism.  In particular, it does not instantiate the additional
one-orbit provenance assertion that the abstract shared-environment return
is the actual graph-derived `Gamma_i` of (5.3).  It is therefore an exact
countermodel to a formal implication from the listed isolated identities,
not a counterexample to a new theorem which genuinely exploits that missing
one-orbit provenance.

This locates the strength precisely.

* Deriving (11.1) for one orientation would eliminate the soft sector but
  would leave a deterministic perfect-secret/typed-hard endpoint.
* Deriving it in every orientation would give a typed a.e. quasigroup, but
  not homogeneous factor identifications or the iid medial identity.
* Adding exactly (H1)--(H4) would enter the already classified compact-Haar
  hard endpoint and contradict the least-order defect.
* Equating a synchronized collision law with an independent Fubini law
  directly is stronger still and is false already for ordinary mixing graph
  pairs; it must not be used as a lemma.

Thus the unresolved step is an origin-sensitive environment-erasure theorem
for one fixed scalar orbit.  It is not furnished by standard-Borel
sufficiency, finite or infinite replica recovery, spectral norm one,
coassociativity, cocommutativity, mediality, negative powers, or a formal
antipode.  A theorem proving it with the all-orientation and homogeneous
hypotheses would have essentially the remaining order-descent strength.

### Final conclusion

The response/sufficient-statistic factor exists canonically and carries the
same nonzero **stochastic** coproduct.  Conditional-iid replicas harden its
infinite observation experiment, while synchronized graph inverses preserve
its exact Gram `A`.  These are different constructions.  The former does not
descend to one finite product-space operation; the latter does not turn
`A` into `I`.  Soft compact-group convolution, including noisy parity,
satisfies the abstract counterparts of the retract and dagger identities,
as well as the coassociative, medial, and antipode-shaped identities, with a
nondegenerate hidden environment.  It is a kernel/joining stress, not a
one-orbit graph counterexample.

Accordingly no deterministic measurable quasigroup, compact-group
coproduct, positive counit, antipode, or environment-free cancellation is
forced by the presently licensed graph identities.  The route remains
incomplete at (11.1).
