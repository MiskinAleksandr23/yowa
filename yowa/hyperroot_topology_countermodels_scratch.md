# R-097 scratch: discontinuous rational actions and hyperpower coefficients

## 1. The two useful nondiscrete topologies

Let `G=Q^d` and write `e_1=(1,0,...,0)`.

There is an important terminology correction.  The abstract profinite
completion of `Q^d` is trivial.  Indeed, if `F` is finite and
`phi:Q^d->F` is a homomorphism, then, for `m=|F|` and every `x`, write
`x=my`; hence `phi(x)=m phi(y)=0`.  Consequently there is no nontrivial
Hausdorff topology on `Q^d` obtained from its finite quotients, and no
injective homomorphism from `Q^d` into a profinite group.

The standard replacement is the **finite-adelic topology**.  Embed `Q^d`
diagonally and densely in `A_f^d`.  Its restriction to the open subgroup
`Z^d` is the ordinary profinite topology, the completion is `A_f^d`, and

```text
t_n=n! e_1 -> 0.                                      (1.1)
```

For (1.1), a basic adelic neighborhood constrains only finitely many
`p`-adic coordinates beyond integrality, while `v_p(n!)->infinity` for
each fixed `p`.  This topology is Hausdorff and metrizable but `Q^d` is a
proper dense subgroup of its completion and is not a Baire group.

There is also a canonical **solenoidal topology**.  Put

```text
Sigma_d=Hom(Q^d,T)=widehat{Q^d_discrete}
```

and embed

```text
j(t)(s)=exp(2 pi i <s,t>),       s,t in Q^d.           (1.2)
```

The map `j` is injective.  Its image is dense because its annihilator in
`widehat{Sigma_d}=Q^d` is zero.  Thus `G` receives a Hausdorff metrizable
precompact topology whose completion is the compact connected universal
`d`-solenoid.  In this topology both

```text
n!e_1 ->0,             e_1/n! ->0.                    (1.3)
```

For the first convergence, every fixed rational `s_1` has
`s_1 n! in Z` eventually.  For the second, `s_1/n!->0` in `R`.

In either topology `G` is countable, Hausdorff, nondiscrete, and meagre in
itself.  More generally, a countable Hausdorff Baire topological group is
discrete: it is a countable union of closed singletons, so some singleton
has interior, and translations make every singleton open.

## 2. The separable regular representation and exact spikes

On the separable Hilbert space `ell^2(G)`, let

```text
lambda(t) delta_s=delta_(t+s).                         (2.1)
```

For every nonzero `t`,

```text
||lambda(t)delta_0-delta_0||=sqrt(2).                  (2.2)
```

Therefore `lambda:G->U(ell^2(G))` is not strongly (or weakly) continuous
for either topology.  Along either sequence `t_n` above it stays a fixed
distance from the identity.

The coefficient

```text
c_a(t)=<lambda(t)delta_0,delta_a>=1_{t=a}              (2.3)
```

is the requested exact isolated spike.  In particular,

```text
c_(e_1)(e_1)=1,       c_(e_1)(t_n)=0                  (2.4)
```

for every nonzero sequence `t_n->0` avoiding `e_1`.  Its discontinuity is
seen at `e_1+t_n->e_1`, where its values are zero.  The positive-definite
coefficient

```text
p(t)=<lambda(t)delta_0,delta_0>=1_{t=0}                (2.5)
```

satisfies `p(t_n)=0` but `p(0)=1`, so it witnesses discontinuity directly
at the topological identity.

If one wants one coefficient which is nonzero at both `0` and `e_1` and
zero on `t_n`, take

```text
b(t)=<lambda(t)delta_0,delta_0+delta_(e_1)>
    =1_{t=0}+1_{t=e_1}.                               (2.6)
```

A positive-definite version is obtained from
`xi=(delta_0+delta_(e_1))/sqrt(2)`:

```text
<lambda(t)xi,xi>
 =1_{t=0}+(1/2)1_{t=e_1}+(1/2)1_{t=-e_1}.            (2.7)
```

All these are Fourier--Stieltjes, hence weakly almost periodic, functions
of the **abstract discrete group** `G`.  Equivalently, they obey the
Grothendieck double-limit criterion without reference to the imposed
topology.  They are not elements of the usual topological `WAP(G_tau)`,
because that algebra is defined inside `C_b(G_tau)` and the displayed
spikes are discontinuous.  This distinction is essential: `WAP` as used
for a discrete root lattice supplies no continuity in a separately imposed
adelic or solenoidal topology.

## 3. Borel and Baire measurability give no rescue

For either topology every singleton is closed.  Since `G` is countable,
every subset is an `F_sigma`, hence Borel.  In fact every subset has the
Baire property because the whole space is meagre.  Thus every map from `G`
to a second-countable space is Borel and Baire measurable.  In particular,
`lambda:G->U(ell^2(G))`, with the strong operator topology, is a Borel/Baire
homomorphism despite (2.2).

The scalar spike `1_{a}` is even Baire class one for either compatible
metric: it is the pointwise limit of continuous bump functions supported
in shrinking metric balls about `a`.  It is continuous away from `a` and
discontinuous at `a`.

This does not contradict automatic-continuity theorems.  A nondiscrete
countable Hausdorff group is not Polish/Baire, whereas the theorems for
Borel homomorphisms into Polish groups require a Polish (or an appropriate
locally compact/Baire) source.  The representation cannot extend to a
strongly continuous representation of `A_f^d` or `Sigma_d`: such an
extension would make (2.5) continuous at zero.

## 4. Probability realizations

### 4.1 Bernoulli and Gaussian shifts

Let `(K,kappa)` be a nontrivial standard probability space and put

```text
Omega=K^G,       nu=kappa^G,
(S_t x)_s=x_(s+t).                                     (4.1)
```

This is a standard probability-preserving action of the abstract countable
group `G`.  If `A={x:x_0 in B}` and `p=kappa(B) in (0,1)`, then for every
`t!=0`, `A` and `S_t^{-1}A` depend on different coordinates, so

```text
nu(A triangle S_t^{-1}A)=2p(1-p).                     (4.2)
```

Consequently `t->S_t` is discontinuous as a homomorphism into
`Aut(Omega,nu)` with its weak topology.  It is nevertheless Borel and
Baire measurable, for the same countability reason as above.  With
`f=1_A-p`,

```text
<U_t f,f>=p(1-p)1_{t=0},
<U_t f,U_(e_1)f>=p(1-p)1_{t=e_1}.                     (4.3)
```

Thus the exact positive-definite identity spike and the isolated spike at
`e_1` occur in a separable Koopman representation.

Taking `K=R` with standard Gaussian measure makes (4.1) the Gaussian action
associated with the real regular representation.  If `X_s(x)=x_s`, then

```text
E[X_t X_a]=1_{t=a}.                                   (4.4)
```

This is the same construction on the first Gaussian chaos.  Thresholding
the coordinates gives bounded Bernoulli-style witnesses if desired.

As an action of the discrete group, (4.1) is mixing: two fixed cylinders
are independent once the translating element leaves a finite set.  Thus a
sequence which converges to the topological identity can simultaneously be
a mixing sequence for the abstract group action.  That is precisely the
failure of compatibility with the imposed topology.

### 4.2 Coinduced compatible roots

Let `H=Z^d<G=Q^d`, `C=G/H`, choose a section `sigma:C->G`, and let `alpha`
be a probability-preserving `H`-action on `(X,mu)`.  Define

```text
kappa(t,c)=sigma(c)+t-sigma(c+t) in H,
Y=X^C,
(S_t x)_c=alpha_(kappa(t,c)) x_(c+t).                  (4.5)
```

The cocycle identity makes (4.5) an exact `Q^d`-action.  It is standard
because `C` is countable.  If `alpha` is a Bernoulli `Z^d`-action, then:

* for the finite-adelic null sequence `t_n=n!e_1 in H`, the coordinate-zero
  cylinder is moved by `alpha_(t_n)` and is exactly independent of itself;
* for the solenoidal null sequence `t_n=e_1/n!`, the zero coset is moved to
  a different product coordinate, again giving exact independence.

Thus the coinduced action is Borel but discontinuous for both topologies.
Moreover, for every `t!=0` some integer `m` has `mt in H\{0}` and
`S_t^m=S_(mt)`, a countable product of nonzero Bernoulli `H`-translations.
Hence every nonzero rational time map is mixing.  In dimension one this
also gives the exact compatible-root identities

```text
S_(1/q)^q=S_1.                                        (4.6)
```

So compatible roots, standardness, separability, and mixing of every
nonzero time map still do not imply adelic or solenoidal continuity.

## 5. The regular model already occurs inside internal hyperpowers

The most relevant audit is that the unitary countermodel does **not** lose
internal-hyperpower provenance.

Let `T` be any mixing probability-preserving transformation and pass to its
Loeb ultrapower.  For `0<=j<d`, put

```text
H_j=[M! M^j] in *Z,
tau(t)=sum_(j<d)t_j H_j,       t in Q^d.               (5.1)
```

Each `H_j` lies in `D=intersection_(q>=1) q *Z`, so every rational multiple
in (5.1) is an internal integer.  A nonzero fixed rational combination is
infinite: after clearing denominators it is `M!` times a nonzero rational
polynomial in `M`.  Therefore

```text
S_t=tilde T^(tau(t))                                  (5.2)
```

is an exact action by internal powers of one generator, and
`tau(t)-tau(s)` is infinite whenever `t!=s`.

Let `f in L^2_0(X)` be nonzero and let `Df` be its diagonal ultrapower copy.
Mixing, with its quantified definition transferred to an infinite exponent,
gives

```text
<S_t Df,S_s Df>=||f||_2^2 1_{t=s}.                    (5.3)
```

Consequently

```text
delta_t |-> ||f||_2^(-1) S_t Df                       (5.4)
```

is an intertwining unitary from `ell^2(Q^d)` onto the cyclic subspace
generated by `Df`.  The regular representation, including all coefficients
(2.3)--(2.7), is literally present on a **fixed diagonal observable** under
internal hyperpowers of one fixed mixing transformation.  In particular,

```text
<S_t Df,S_(e_1)Df>=||f||_2^2 1_{t=e_1}.               (5.5)
```

For the external solenoidal null sequence `t_n=e_1/n!`, each
`tau(t_n)=H_0/n!` is still infinite; for `t_n=n!e_1`, each `tau(t_n)` is
also infinite.  Hence

```text
||S_(t_n)Df-Df||_2=sqrt(2)||f||_2                     (5.6)
```

for every `n`.  Divisibility gives exact roots, not small roots.

The same conclusion holds at the probability-algebra level.  Take a
countable standard algebra in `X` and the separable Loeb factor generated by
all of its diagonal copies translated by `S_t`, `t in Q^d`.  This is a
standard probability `Q^d`-system.  If `A` has measure `p in (0,1)`, mixing
gives, for `t!=0`,

```text
nu(DA intersect S_t DA)=p^2,
nu(DA triangle S_t DA)=2p(1-p),                       (5.7)
```

so the internal-hyperpower action itself is discontinuous in the weak
automorphism topology.

For a Bernoulli base transformation, the factor generated by one coordinate
and its rational hyperpower translates is exactly the Bernoulli `Q`-shift;
distinct rational labels correspond to distinct internal Bernoulli
coordinates.  For a general merely mixing base, (5.3) and (5.7) remain
exact, although higher joint laws need not be Bernoulli.

## 6. What is and is not absent

Therefore no adelic/solenoidal continuity, uniform continuity, continuous
extension to the completion, or useful automatic-continuity hypothesis is
hidden in the words "separable action" or "internal divisible
hyperpowers."  The rational label is an abstract countable parameter, and
the internal construction has no uniform estimate as the denominator or
factorial label varies externally.

The abstract coinduced/Gaussian/Bernoulli examples may fail the full target
provenance: they need not be the particular factor generated by diagonal
copies inside the ultrapower of the given `T`, and they do not encode the
specific higher-order bad off-diagonal joining.  But that distinction cannot
support a **topological continuity** argument, because Section 5 restores
one-generator internal provenance and fixed diagonal observables while
retaining the discontinuity and spike.

What remains special to the original problem is consequently the coupled
higher-order graph/off-diagonal origin of the bad cell, not any continuity
of the `Q^d` action at the profinite or solenoidal identity.  Any successful
argument must extract a finite or quantitatively uniform identity from that
origin; it cannot obtain it from separability, Borel/Baire measurability,
WAP on the discrete root lattice, exact rational roots, or internal
hyperpower provenance alone.
