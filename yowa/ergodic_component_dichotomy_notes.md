# Diagonal ergodic components: compact secrets versus weak mixing

## 0. Outcome

Let `T` be mixing and let `r>=3` be the least failed mixing order.  Suppose
that separated graph joinings

```text
lambda_m=(T^(n_0(m)) x ... x T^(n_(r-1)(m)))_*mu
```

converge to a nonproduct joining `lambda`.  Every proper marginal of
`lambda` is product and `lambda` is invariant under the diagonal action

```text
S=T^(x r)=T x ... x T.
```

The diagonal ergodic decomposition has one strong property which is often
used informally but needs its exact extremality justification:

```text
lambda=int lambda_omega dtheta(omega)
```

implies that almost every `lambda_omega` still has *every* proper marginal
equal to the corresponding product measure.  The reason is not merely
linearity of marginals.  Each product marginal `mu^I` is ergodic, hence an
extreme invariant measure for `T^(x I)`, so its barycentric decomposition
by the projected components is trivial.

After choosing a nonproduct ergodic component `eta`, its diagonal system
has the genuine global dichotomy:

1. it has a nontrivial Kronecker/eigenfunction factor; or
2. it is weakly mixing.

Neither branch lowers correlation order.

- In the compact branch every nonconstant eigenfunction is orthogonal to
  every proper-coordinate sigma-algebra.  In fact the whole Kronecker
  factor is independent of every proper coordinate block.  It is therefore
  a pure `r`-way compact secret.  It need not be finite: a Bernoulli
  secret-sharing joining can hide an arbitrary ergodic compact rotation in
  the full tuple while all proper process marginals remain product.  The
  eigenfunction gives a persistent correlation of two *complete* rows, not
  a two-coordinate coefficient, quasigroup decoder, or centralizer graph.
- In the weakly mixing branch the usual deterministic XOR joining and the
  full-support noisy-XOR joining are already mixing under the diagonal
  action.  Thus global weak mixing does not imply relative weak mixing over
  a remote coalition, absence of deterministic secrets, or productness.
  Compact group cocycles can even be globally weakly mixing while remaining
  relatively compact over the remote base.

The nonproduct relative square of the anchor channel remains only an
invariant twofold joining.  Diagonal Cesaro graph powers of a weakly mixing
component converge to the independent square, shifting one anchor of the
relative square converges to product by ordinary mixing of `T`, and common
diagonal shifts do nothing.  The synchronized remote coordinate which
creates the square is lost by every unweighted shift.

Finally, an ergodic component need not itself be an off-diagonal graph
cluster.  Selecting a component requires conditioning by a full-row moving
event or weight.  Static parity mixtures, compact secret joinings, and
weakly mixing noisy secret-sharing joinings show that invariance,
ergodicity, and either side of the compact/weak-mixing split do not restore
that provenance.  The missing assertion is an origin-specific unweighted
realization of a synchronized component-relative square (necessarily using
some new derived graph construction).  Realizing only the component would
not yet lower order; realizing its anchor square would give the forbidden
two-point coefficient and is theorem-strength.

## 1. Setup and exact component-marginal theorem

Normalize the separated times by a common translation, so `n_0(m)=0` and

```text
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                  (1.1)
```

For `I subset [r]={0,...,r-1}`, let `pi_I:X^r->X^I` be coordinate
projection.  Least-order minimality gives

```text
(pi_I)_*lambda=mu^I             for every proper I.     (1.2)
```

The weak limit is diagonally invariant because every graph joining is:

```text
S_*lambda=lambda.                                       (1.3)
```

Let

```text
lambda=int_Omega lambda_omega theta(domega)             (1.4)
```

be the ergodic decomposition for `S`.

### Theorem 1.1 (proper products survive every component)

For `theta`-almost every `omega`, simultaneously for every proper
`I subset [r]`,

```text
(pi_I)_*lambda_omega=mu^I.                              (1.5)
```

If `lambda!=mu^r`, the set of `omega` for which
`lambda_omega!=mu^r` has positive `theta`-measure.

#### Proof

Fix a proper `I` and put

```text
nu_omega=(pi_I)_*lambda_omega.
```

Every `nu_omega` is invariant under `T^(x I)`, and (1.2)--(1.4) give

```text
mu^I=int nu_omega theta(domega).                        (1.6)
```

Mixing of `T` implies mixing, hence ergodicity, of every finite Cartesian
power.  Thus `mu^I` is an extreme point of the convex set of
`T^(x I)`-invariant probabilities.  An extreme probability cannot be a
nontrivial barycenter.  Explicitly, take a countable determining family
`(phi_l)` of bounded functions on the standard space `X^I`.  If
`nu_omega!=mu^I` on a positive-measure set, then for some `l`, rational
`epsilon>0`, and one choice of sign, the set

```text
C={omega: integral phi_l dnu_omega
                 > integral phi_l dmu^I+epsilon}       (1.7)
```

(or the analogous lower set) has measure strictly between zero and one.
The conditional barycenter over `C` differs from `mu^I`, while (1.6)
expresses `mu^I` as the nontrivial convex combination of the conditional
barycenters over `C` and its complement.  Both remain invariant, contrary
to extremality.  Hence `nu_omega=mu^I` almost surely.  There are only
finitely many proper `I`; intersect their conull sets to get (1.5).

If almost every component were `mu^r`, its integral would be `mu^r`,
contrary to the choice of `lambda`.  QED.

The original defect can also be retained on a positive set of components.
If bounded centered `f_0,...,f_(r-1)` satisfy

```text
c=int product_i f_i(x_i)dlambda !=0,                    (1.8)
```

put `c_omega=int product_i f_i(x_i)dlambda_omega`.  Then
`int c_omega dtheta=c`.  After rotating one observable so that `c=|c|`,
the set `{omega:Re c_omega>|c|/2}` has positive measure.  These components
therefore retain the chosen top witness, but this barycentric fact still
does not give any one of them graph provenance.

The projection `nu_omega` need not itself be presented as an ergodic
component of `mu^I`; extremality of the barycenter is exactly what makes the
argument work.  Merely noting that the average marginal is product would
not suffice without ergodicity of `mu^I`.

### Provenance warning

Every finite graph joining `lambda_m` is ergodic for the diagonal action,
because it is a factor-isomorphic copy of `(X,mu,T)`.  Ergodic measures are
not weakly closed.  Consequently an ergodic component in (1.4) need not be
the weak limit of any subsequence of the `lambda_m`.  Equation (1.5) permits
structural analysis of a component but does not retain its graph-origin
tag.

## 2. The global compact/weak-mixing dichotomy

Fix a nonproduct component and write

```text
(W,eta,S)=(X^r,lambda_omega,T^(x r)).                   (2.1)
```

This system is ergodic.  Therefore either it has a nonconstant eigenfunction
or it is weakly mixing.  This is a dichotomy for the *whole joining system*.
It is different from the Furstenberg--Zimmer relative tower over any
proper coordinate coalition.

For `I proper_subset [r]`, let

```text
A_I=sigma(x_i:i in I).                                  (2.2)
```

By Theorem 1.1, `(A_I,S)` is the mixing product system
`(X^I,mu^I,T^(x I))`.

### Theorem 2.1 (every eigenfunction is purely top-arity)

Let `F in L^2(W,eta)` satisfy

```text
F o S=zeta F,        |zeta|=1,                          (2.3)
```

and suppose `F` is nonconstant.  Then, for every proper `I`,

```text
E_eta(F|A_I)=0.                                         (2.4)
```

More generally, the Kronecker factor `K_W` of `(W,S)` is independent of
every proper-coordinate sigma-algebra:

```text
K_W independent A_I             for every proper I.     (2.5)
```

#### Proof

Conditional expectation intertwines Koopman operators, so
`E(F|A_I)` is either zero or a `zeta`-eigenfunction of `T^(x I)`.  A mixing
system has no nonconstant eigenfunctions.  If `zeta!=1`, the conditional
expectation is zero.  If `zeta=1`, ergodicity of `(W,S)` already makes `F`
constant, contrary to the hypothesis.

The `L^2` space of a Kronecker factor is spanned by eigenfunctions.  Hence
every centered `K_W`-measurable function has zero conditional expectation
on `A_I`.  This is exactly independence of the two sigma-algebras.  QED.

Thus a joint eigenfactor is not a pairwise common factor hidden in
coordinate intersections.  It is a perfect `r`-way secret: visible from
the complete tuple and statistically invisible to every proper tuple.

### Finite versus infinite secrets

If an eigenvalue `zeta` has finite order `q`, then a normalized eigenfunction
satisfies `F^q=constant` and produces a finite cyclic factor.  If `zeta`
has infinite order, its distribution is Haar on a circle rotation and the
factor is infinite.  Nothing in the proper-product marginals forces the
first alternative.  A general Kronecker factor may be any separable
ergodic compact rotation admitted by its eigenvalue group.

## 3. What a joint eigenfunction does not imply

Normalize a nonconstant eigenfunction by `|F|=1`.  Its persistent
coefficient is

```text
int F(w) conjugate(F(S^n w))deta(w)=conjugate(zeta)^n.  (3.1)
```

This is a two-time coefficient on the joining system, but each occurrence
of `F` is a function of all `r` roles.  Expanding `F` in rectangular
functions yields correlations of two complete rows.  Theorem 2.1 kills
every term which loses a role; it does not leave a two-coordinate
coefficient.

Nor does `F` give a quasigroup decoder.  It is not measurable from any
proper coalition, so it cannot express one coordinate as a function of the
others or define a common coordinate factor.  The compact secret can be
continuous and can retain independent private randomness after its value is
fixed.

A centralizer graph would require a relation such as

```text
x_j=R x_i
```

for a measurable `R` commuting with `T`.  Every pair marginal here is
`mu tensor mu`, so it cannot be supported on a deterministic pair graph
unless the base probability space is trivial.  The eigenfunction supplies
no such `R`.

### Conditional graph-pullback audit

Even if an ergodic component carrying `F` were separately known to be an
ordinary graph cluster, pulling bounded rectangular approximants to `F`
back to the source would only produce normalized moving functions `g_m`
with

```text
||Ug_m-zeta g_m||_2 ->0.                                (3.2)
```

Mixing transformations can have Weyl sequences of approximate eigenvectors;
weak mixing excludes genuine eigenvectors, not moving approximate ones.
A contradiction would require precompactness of `(g_m)` or a nonzero fixed
limit.  For an arbitrary component of (1.4), even this pullback is
unavailable because no unweighted graph subsequence selecting the component
has been proved.

## 4. Compact-secret countermodels

### 4.1 An arbitrary compact rotation hidden in all roles

Let `G` be a nontrivial compact metrizable abelian group, let `a in G` make

```text
R_a k=k+a
```

an ergodic rotation, and let

```text
(X,mu,T)=(G^Z,Haar^Z,shift).
```

Take independent Haar Bernoulli processes
`A_1,...,A_(r-1)` and an independent Haar point `K_0 in G`.  Put

```text
K_n=K_0+n a,
A_r(n)=K_n-sum_(j<r)A_j(n).                             (4.1)
```

Every proper collection of the role processes has law `mu`-product.  If
`A_r` is present and one pad `A_j` is missing, that missing Haar process is
a one-time pad making `A_r` Haar Bernoulli and independent of all displayed
roles.  The complete joining system is isomorphic to

```text
(G^Z)^(r-1) x (G,R_a),                                  (4.2)
```

because the full tuple recovers `K_n=sum_jA_j(n)`.  It is ergodic, and its
Kronecker factor contains the arbitrary rotation `(G,R_a)`.  For a
character `chi`,

```text
F(A_1,...,A_r)=chi(sum_jA_j(0))=chi(K_0)               (4.3)
```

is an eigenfunction.  It uses all roles and has zero conditional
expectation on every proper role set.

Taking `G` to be the circle with an irrational rotation refutes any forced
finite-secret conclusion.  Every pair joining is product, so there is no
centralizer graph or two-point coefficient.  The model has a group formula,
but the joining does not determine one role from the other roles: the
independent compact secret remains missing.

This joining is not an off-diagonal cluster of the Bernoulli shift, which is
mixing of all orders.  It is an exact test of the structural inference after
the origin tag has been forgotten.

### 4.2 Static parity mixtures and component selection

For fair Bernoulli sign processes `A_1,...,A_(r-1)`, let `C` be one static
sign and set

```text
A_r(n)=C product_(j<r)A_j(n).                            (4.4)
```

All proper process marginals are product.  The joining is the static
mixture

```text
lambda=t lambda_+ +(1-t)lambda_-,                       (4.5)
```

where `lambda_+/-` are the two deterministic parity joinings.  Each
component is itself Bernoulli, hence mixing, while the component label `C`
is invariant only before ergodic decomposition.  This shows why a static
compact label of `lambda` cannot be treated as an eigenfactor of a typical
ergodic component, and why selecting a favorable parity sign is an actual
conditioning operation.

### 4.3 A globally Bernoulli compact cocycle

A generic cocycle depending on all pads cannot simply be inserted into
(4.1): its dependence on a missing pad may destroy the proper *process*
marginal.  The following binary cocycle gives an exact safe model.  Work in
`G=Z/2Z`.  Let `A_1,...,A_(r-1)` be independent fair Bernoulli processes,
choose `K_0` uniformly and independently, and set

```text
K_(n+1)=K_n+A_1(n),
A_r(n)=K_n+sum_(j<r)A_j(n).                             (4.6)
```

If `A_r` is omitted, the displayed pads are independent.  If `A_r` is
present and some `A_j`, `j>=2`, is omitted, that missing iid pad masks the
whole `A_r` process.  If `A_1` is omitted, then

```text
A_r(n)=K_(n+1)+sum_(2<=j<r)A_j(n),                     (4.7)
```

and `(K_n)_n` is itself a fair Bernoulli process independent of the other
pads: the invertible relation is `A_1(n)=K_n+K_(n+1)`.  Thus every proper
role-process marginal is product.

The complete tuple recovers `K_n=sum_(j<=r)A_j(n)`.  Over the remote pad
base it is the two-point isometric skew product

```text
(A_1,...,A_(r-1),K_0)
  ->(shift A_1,...,shift A_(r-1),K_0+A_1(0)).           (4.8)
```

Globally it is Bernoulli, since `(K_n)_n,A_2,...,A_(r-1)` are independent
Bernoulli coordinates and generate the whole system.  Hence a component can
be globally mixing while the anchor extension over the remote coalition is
genuinely compact/isometric.  The global compact/weak-mixing dichotomy does
not coincide with the relative dichotomy over that coalition.

## 5. The weakly mixing branch and the anchor channel

Assume now that `(W,eta,S)` is weakly mixing.  Choose coordinate `0` as the
anchor and write

```text
z=(x_1,...,x_(r-1)),
eta(dx,dz)=mu^(r-1)(dz)K_z(dx).                          (5.1)
```

The Markov operator

```text
Jf(z)=int f(x)K_z(dx)                                   (5.2)
```

intertwines `U_T` with `U_(T^(x(r-1)))`.  Proper product marginals give

```text
E(Jf | z_i:i in I)=0                                    (5.3)
```

for centered `f` and every proper subset `I` of the remote roles.  If
`eta` is nonproduct, `J` is nonzero on a centered function.

The relative independent square over the remote tuple is

```text
eta tensor_Z eta
 =mu^(r-1)(dz)K_z(dx)K_z(dx'),                          (5.4)
```

and its anchor projection is the invariant self-joining

```text
kappa(dx,dx')=int K_z(dx)K_z(dx')dmu^(r-1)(z).          (5.5)
```

Its Markov operator is `P=J^*J`, and for a witness `Jf!=0`,

```text
int f(x)conjugate(f(x'))dkappa=||Jf||_2^2>0.            (5.6)
```

Thus `kappa` is nonproduct.  It is an invariant joining, not an
off-diagonal graph limit.  Weak mixing of the joining system does not
change that distinction.

### Global weak mixing says nothing decisive about the extension

The factor map `W->Z` can exhibit all three behaviors while `W` is globally
mixing.

1. In deterministic XOR, the anchor is a function of the remote tuple; the
   extension is deterministic/compact and `W` is Bernoulli.
2. In noisy XOR with Bernoulli noise, the extension is relatively mixing
   and `W` is Bernoulli.
3. The binary compact cocycle (4.6)--(4.8) is relatively two-point
   isometric but globally Bernoulli.

Hence one cannot replace the requested global dichotomy by a relative
Furstenberg--Zimmer dichotomy without keeping its intermediate tower.

## 6. Relative powers and Cesaro shifts

There are four natural attempts to realize (5.4) or (5.5) without weights.
All miss the synchronized remote tuple.

### 6.1 Graph powers of the joining system

Ergodicity of `S` already gives

```text
(1/N)sum_(n<N)(Id,S^n)_*eta -> eta tensor eta           (6.1)
```

weakly on `W x W`; weak mixing additionally gives an ordinary density-one
subsequence with that limit.  The remote coordinates in the two copies
become independent.  The target (5.4), in contrast, puts them exactly equal.
Thus (6.1) erases the conditional-square signal.

### 6.2 Common diagonal shifts

Since `eta` is invariant,

```text
(S^n)_*eta=eta                                         (6.2)
```

for every `n`.  Averaging common shifts cannot select a component or create
a second conditionally independent anchor.

### 6.3 Shifting one anchor of the square

For every invariant twofold joining `kappa` of a mixing `T`,

```text
(Id x T^n)_*kappa ->mu tensor mu.                       (6.3)
```

Indeed, if `P_kappa` is its Markov operator and `f,g` are centered,

```text
int f(x)g(T^n x')dkappa=<f,P_kappa U^n g> ->0,          (6.4)
```

because `U^n g->0` weakly.  Therefore every genuine remote shift of the
anchor square destroys, rather than realizes, its nonproduct coefficient.

### 6.4 Relative powers

If the extension has a vertical automorphism `R` fixing `Z`, graphs of
`R^n` may under additional relative-mixing hypotheses average to the
relative product.  There is no canonical such `R` for (5.1), and its powers
would be powers of an automorphism of the joining extension, not powers of
the original coordinate action `T` on one copy of `X`.  Turning them into
an off-diagonal `T`-graph requires exactly the missing centralizer/origin
relation.

Relative weak mixing can make `S x_Z S` ergodic on (5.4).  Ergodicity of an
already constructed relative square still does not express that measure as
an unweighted graph limit.  Re-identifying the two remote tuples requires a
diagonal matching event or density involving all `r-1` remote roles, the
same weighted selector encountered in finite relative-square
regularizations.

## 7. Weakly mixing secret-sharing countermodels

Let `G` be a nontrivial finite abelian group and let

```text
(X,mu,T)=(G^Z,Haar^Z,shift).
```

Take independent Haar Bernoulli processes `A_1,...,A_(r-1)` and an
independent stationary noise process `N`, and put

```text
A_r=sum_(j<r)A_j+N.                                    (7.1)
```

Every proper process marginal is product.  If `N` is a mixing non-Haar
Bernoulli process, the complete joining system is isomorphic to

```text
(A_1,...,A_(r-1),N),                                   (7.2)
```

so it is Bernoulli and mixing.  The joining is nonproduct.  For a character
`chi`,

```text
J chi=E[chi(N)] product_(j<r)chi(A_j),
P chi=|E chi(N)|^2 chi.                                 (7.3)
```

The relative anchor square is nonproduct whenever the displayed noise
coefficient is nonzero, yet no shifted graph power of the Bernoulli
coordinate action can converge to it because ordinary twofold graph powers
converge to product.

For the identically zero noise process, (7.1) is deterministic XOR.  Its
diagonal joining system is still
Bernoulli/mixing, and one coordinate is determined by all the others.  This
shows directly that the global weak-mixing branch permits a perfect
quasigroup secret.  Full-support non-Haar noise gives a stochastic channel
with no deterministic secret.  Every intermediate noise law is compatible
with diagonal ergodicity or mixing.

These joinings are not off-diagonal clusters of the Bernoulli shift, which
is mixing of all orders.  They falsify conclusions based only on proper
product marginals plus weak mixing of the component.

## 8. Component selection is a weighted full-row operation

Let `C` be a measurable set in the component parameter space of (1.4).
The selected invariant measure is

```text
lambda_C=theta(C)^(-1)int_C lambda_omega theta(domega). (8.1)
```

At the weak-limit level this is legitimate.  At graph stage `m`, however,
an approximation to the component label is a function of the complete
row

```text
(T^(n_0(m))x,...,T^(n_(r-1)(m))x).                     (8.2)
```

Conditioning or multiplying by that function produces a weighted graph
joining.  It need not have source marginal `mu`, and the weight uses all
`r` roles.  No ordinary subsequence of unweighted graph measures is thereby
selected.  In fact, once `lambda_m->lambda` has been fixed, every subsequence
still converges to `lambda`; a different component could only arise from a
genuinely new derived graph construction, not from subsequence extraction.

The static mixture (4.5) is the exact finite model: selecting `lambda_+`
conditions on the full parity label.  In a moving graph approximation that
label becomes a moving full-row event.  Diagonal Cesaro shifts cannot help,
because every finite graph measure and the limiting joining are already
diagonally invariant.

There is no contradiction in ergodic graph measures converging to a
nonergodic joining; ergodicity is not weakly closed.  Conversely, an
ergodic component of a limit need not occur as a limit point of the original
sequence.  This is the exact point at which component provenance is lost.

## 9. Quantifier and strength audit

1. **All proper marginals.**  Theorem 1.1 is simultaneous over all proper
   coordinate subsets and uses only mixing of finite Cartesian powers.
2. **Arbitrary signed tuples.**  A common translation normalizes one time to
   zero; every argument depends only on differences and remains valid for
   negative times.
3. **Compact versus relative compact.**  The dichotomy concerns eigenvalues
   of the full component system.  A globally weakly mixing component may
   still be a compact extension of a remote coalition.
4. **Ordinary versus Cesaro.**  Equation (6.1) is explicitly a Cesaro
   conclusion and converges to the wrong measure.  It is never substituted
   for an ordinary off-diagonal limit.
5. **No PID or deterministic-kernel assumption.**  XOR, compact rotations,
   full-support noisy XOR, and compact cocycles realize deterministic,
   stochastic, compact, weakly mixing, and mixed behaviors.
6. **Component origin.**  No selected component or relative square is
   asserted to be a graph cluster.

## 10. Exact frontier

The strongest new structural conclusions are:

- every diagonal ergodic component retains all proper product marginals;
- every compact factor of a component is a pure `r`-way secret independent
  of every proper coordinate block;
- every nonproduct component, including a weakly mixing one, has a nonzero
  top channel and a positive nonproduct invariant anchor square;
- all natural unweighted diagonal/anchor shifts converge either to the
  original joining or to product, never to the synchronized relative square.

There are two distinct missing assertions.  An unweighted off-diagonal
realization of a chosen component would restore its origin tag, but would
still be an `r`-role nonproduct cluster and would not by itself lower order.
The decisive unresolved assertion is:

> Starting from the original off-diagonal data, realize the anchor projection
> of a synchronized component-relative square by a derived unweighted
> separated graph sequence, or extract from a component eigenfunction a
> fixed nonzero coefficient involving fewer than `r` role clusters.

In the compact branch this would make a joint eigenfunction descend to a
compact factor or fixed coefficient of the original mixing coordinate
system.  In the weakly mixing branch it would turn `J^*J` into a remote
twofold graph limit.  Either decisive conclusion contradicts mixing or
least-order minimality and is therefore theorem-strength.  Proper marginals,
ergodicity, weak mixing, compact structure, relative powers, and Cesaro
averaging do not supply it; the explicit models above satisfy all those
structural alternatives after off-diagonal provenance is forgotten.
