# R-355 — Distributed equivariant Latin dilations: conditional cocycles, relative Pinsker localization, and compact-fibre stresses

## 0. Scope and outcome

Let `(X,B,mu,T)` be a nontrivial mixing zero-entropy system and let

```text
lambda in Prob(X_0 times X_1 times X_2)                  (0.1)
```

be an invariant threefold self-joining whose pair marginals are all
`mu^2`.  This note studies a **distributed equivariant Latin dilation**:
three autonomous extensions

```text
pi_i:(Z_i,nu_i,S_i)->(X,mu,T),                           (0.2)
```

and a measured full-Latin operation

```text
F:Z_0 times Z_1->Z_2                                    (0.3)
```

such that

```text
F(S_0z_0,S_1z_1)=S_2F(z_0,z_1),                         (0.4)
```

and the coordinate factor of its graph law is `lambda`:

```text
Law(pi_0z_0,pi_1z_1,pi_2F(z_0,z_1))=lambda              (0.5)
```

for independent `z_0~nu_0,z_1~nu_1`.  Full Latin means that almost every
row `z_1|->F(z_0,z_1)` and almost every column
`z_0|->F(z_0,z_1)` is a measure-preserving mod-zero isomorphism, with
measurable divisions.

The principal conclusions are these.

1. There is an exact conditional-kernel/cocycle formulation.  It exposes
   the distinction between independent role extensions and the correlated
   fine labels which appear after conditioning on the coarse triple.
2. Every coarse output decoded from a pair of role extensions belongs to
   the relative Pinsker algebra of that pair over its two coarse bases.
   Hence relatively Bernoulli, or more generally relative-K, input
   extensions cannot dilate a genuinely soft conditional kernel.  Adding
   independent Bernoulli randomness is not universal; its relative-K part
   is invisible to the zero-relative-entropy output.
3. If the two input extensions are compact/isometric over their bases,
   then the joining extension `lambda->mu^2` must be compact.  A nontrivial
   relatively weakly mixing conditional joining therefore has no finite-
   cocycle or compact-group distributed dilation through that pair.
4. Finite cocycle models reduce, in the fibrewise hard subcase, to an
   explicit autotopism cocycle equation.  For affine abelian fibres this
   is a two-variable cohomological equation; it is a real obstruction, but
   applies only to that subcase.  A finite cocycle need not create a
   nonmixing factor.
5. An exact finite affine model gives a soft, nonproduct,
   pairwise-independent invariant joining together with a distributed
   equivariant full-Latin dilation.  Its compact selector lies entirely in
   the relative Pinsker fibre.  The base is periodic, not mixing, so this
   is a stress for algebraic and cocycle-only impossibility claims, not a
   counterexample to multiple mixing.

No relative product-dilation theorem retaining off-diagonal provenance is
proved.  An invariant distributed graph joining is not automatically an
off-diagonal cluster of one common extension; that final provenance would
require new control of the relative Pinsker fibres along the escaping
times.

---

## 1. The conditional kernel of the coarse joining

Disintegrate `lambda` over its first two roles:

```text
lambda(dx,dy,dz)=mu(dx)mu(dy) kappa_(x,y)(dz).           (1.1)
```

Pairwise independence is equivalent to the two bistochastic identities

```text
integral kappa_(x,y)(A)dmu(y)=mu(A)       for mu-a.e. x,
integral kappa_(x,y)(A)dmu(x)=mu(A)       for mu-a.e. y  (1.2)
```

for every member `A` of a countable determining algebra.  Invariance is
equivalent to

```text
kappa_(Tx,Ty)=T_*kappa_(x,y)                mu^2-a.e.    (1.3)
```

The kernel is **soft in the output direction** when it is non-Dirac on a
set of positive `mu^2` measure.

Disintegrate each role extension:

```text
nu_i(dz_i)=mu(dx_i)m_i^(x_i)(du_i),
z_i=(x_i,u_i),                                           (1.4)
```

using a measurable field of standard probability fibres.  Every extension
automorphism has a fibre form

```text
S_i(x,u)=(Tx,A_i(x)u),                                   (1.5)
```

where `A_i(x)` is a measurable field of probability-space isomorphisms
from the fibre over `x` to the fibre over `Tx`.

Write the operation as

```text
F((x,a),(y,b))=
 (Phi(x,y,a,b),Psi(x,y,a,b)).                            (1.6)
```

The second component belongs to the fibre of `Z_2` over the first.

### Proposition 1.1 (exact distributed-kernel equations)

The coordinate factor condition (0.5) is equivalent to

```text
kappa_(x,y)
 =Phi(x,y,.,.)_*(m_0^x times m_1^y)         mu^2-a.e.   (1.7)
```

Equivariance is equivalent to the simultaneous equations

```text
Phi(Tx,Ty,A_0(x)a,A_1(y)b)=T Phi(x,y,a,b),               (1.8)

Psi(Tx,Ty,A_0(x)a,A_1(y)b)
 =A_2(Phi(x,y,a,b)) Psi(x,y,a,b).                        (1.9)
```

The full-Latin assertion is exactly that, for almost every `(x,a)`, the
map

```text
(y,b)|->(Phi(x,y,a,b),Psi(x,y,a,b))                     (1.10)
```

is an isomorphism from `(Z_1,nu_1)` to `(Z_2,nu_2)`, and the analogous
map in `(x,a)` is an isomorphism from `Z_0` to `Z_2` for almost every
`(y,b)`.

#### Proof

Under `nu_0 times nu_1`, condition first on `(x,y)`.  The two fibre labels
then have product law `m_0^x times m_1^y`, so the conditional law of the
coarse output in (1.6) is the right side of (1.7).  This proves the first
equivalence.  Apply `pi_2` to (0.4) to obtain (1.8); equality in the
output fibre gives (1.9).  Finally, the row and column formulations are
the definition of a measured full-Latin operation after the
disintegrations (1.4).  `square`

Equation (1.7) is not a faithful coordinate-local lift of a previously
sampled coarse triple.  Before the output is formed, `a,b` are independent;
after one conditions also on `z=Phi(x,y,a,b)`, their posterior is generally
correlated.  That posterior correlation is exactly how a hard fine graph
can project to a soft coarse kernel without contradicting R-346's local-
channel impossibility theorem.

The measurable divisions of `F` obey the corresponding covariance
identities.  For example, if `D_1(z_0,z_2)` recovers `z_1`, then

```text
D_1(S_0z_0,S_2z_2)=S_1D_1(z_0,z_2).                     (1.11)
```

Thus every pair of fine roles gives an equivariant decoder of the third.

---

## 2. Relative Pinsker localization

Let

```text
B_ij=sigma(pi_i,pi_j)                                    (2.1)
```

on `Z_i times Z_j`, and let

```text
Pi_ij=Pi(S_i times S_j | B_ij)                           (2.2)
```

denote the relative Pinsker algebra: the largest invariant
sigma-algebra containing `B_ij` whose entropy relative to `B_ij` is zero.

For the pair `(0,1)`, define the factor map

```text
Theta_01(z_0,z_1)
 =(pi_0z_0,pi_1z_1,pi_2F(z_0,z_1)).                     (2.3)
```

For the other two pairs use the appropriate Latin division.  Pairwise
product of the fine graph law makes the domain measure in every case
`nu_i times nu_j`.

### Theorem 2.1 (every coarse decoder is relative-Pinsker measurable)

For every permutation `{i,j,k}={0,1,2}`, the complete factor algebra

```text
Theta_ij^(-1)(B(X^3))                                   (2.4)
```

is contained in `Pi_ij`.  In particular,

```text
pi_k o D_k:Z_i times Z_j->X                              (2.5)
```

is `Pi_ij`-measurable, where `D_k` denotes `F` or the required division.

#### Proof

The system `(X^3,lambda,T^3)` is generated by its three coordinate
factors.  Entropy subadditivity gives

```text
h_lambda(T^3)<=sum_(ell=0)^2 h_mu(T)=0.                  (2.6)
```

Its two-coordinate base factor also has entropy zero.  Hence the factor
extension

```text
(X^3,lambda,T^3)->(X^2,mu^2,T^2)                        (2.7)
```

has zero relative entropy.  The map `Theta_01` is equivariant by (0.4),
preserves the first two coarse coordinates, and has image law `lambda`.
Its factor algebra therefore has zero entropy over `B_01` and is contained
in the maximal such algebra `Pi_01`.  Equivariant Latin divisions give the
same proof for the other two pairs.  `square`

### Corollary 2.2 (relative-K obstruction)

If

```text
Pi(S_i times S_j | B_ij)=B_ij,                           (2.8)
```

then the conditional law of role `k` over roles `i,j` in `lambda` is
Dirac almost everywhere.  In particular, a distributed dilation of a
joining soft in that direction cannot use a relative-K product extension
for that input pair.

#### Proof

Theorem 2.1 makes the decoded coarse coordinate `B_ij`-measurable.  Its
conditional law over the two base coordinates is therefore Dirac.  `square`

### Corollary 2.3 (independent Bernoulli randomizers are not universal)

If `S_i->T` and `S_j->T` are relatively Bernoulli extensions, their
independent product over the product base is relative K, so (2.8) holds.
They cannot realize a soft conditional kernel in the missing role.

More generally, whenever the standard relative Pinsker product formula

```text
Pi(S_i times S_j | B_ij)
 =Pi(S_i|X_i) join Pi(S_j|X_j)                            (2.9)
```

is available, the decoded coarse output is measurable using only the two
individual relative Pinsker factors.  Every relative-K/Bernoulli
coordinate outside those factors is irrelevant to the decoder.

This is the precise relative-entropy reason that a Bernoulli extension is
not a universal source of the correlated fine labels.  Since the target
joining has zero relative entropy, a relative-K source can contribute no
new target factor over the base.

### Proposition 2.4 (entropy balance of the fine roles)

The shear

```text
(z_0,z_1)|->(z_0,F(z_0,z_1))                             (2.10)
```

is a measure conjugacy from `S_0 times S_1` to
`S_0 times S_2`.  The analogous statement holds for every pair.  If the
three entropies are finite, then

```text
h(S_0)=h(S_1)=h(S_2).                                    (2.11)
```

#### Proof

The row division is the inverse of (2.10), the row-Latin property
preserves product measure, and (0.4) intertwines the product dynamics.
Additivity of entropy for independent Cartesian products gives equality
of the three pairwise sums and hence (2.11).  `square`

Equation (2.11) does not imply that the common entropy is zero.  Nor does
positive relative entropy help with (0.5): Theorem 2.1 localizes the
coarse decoder to its zero-relative-entropy part.

---

## 3. Compact and finite-cocycle obstructions

### Theorem 3.1 (compact inputs force a compact conditional joining)

Fix distinct roles `i,j,k`.  Suppose `S_i->T` and `S_j->T` are compact
(isometric) extensions in the Furstenberg--Zimmer sense.  If a distributed
Latin dilation exists, then

```text
(X^3,lambda,T^3)->(X_i times X_j,mu^2,T^2)              (3.1)
```

is a compact extension.

Consequently, if (3.1) is relatively weakly mixing and nontrivial, no such
dilation can use compact extensions in both input roles.  This excludes
finite-fibre cocycle extensions as a special case.

#### Proof

The independent Cartesian product of two compact extensions is compact
over the product base.  The map `Theta_ij` in (2.3), using a division when
necessary, makes (3.1) an intermediate factor of that compact extension.
Factors of compact extensions are compact.  A relatively weakly mixing
compact extension is trivial: in its relative square, the finite-rank
fibre modules supplied by compactness give nonconstant invariant vectors
unless the fibre algebra equals the base.  Hence a nontrivial extension
cannot have both properties.  `square`

This obstruction is already visible for `lambda=mu^3`.  Over its first two
coordinates, the third independent copy is a nontrivial relatively weakly
mixing extension whenever `T` is weakly mixing.  Therefore two compact
input extensions cannot be a universal distributed dilation even for the
product coarse joining.

### 3.1 General compact skew equations

For a compact group skew product, take a compact group `K_i` with Haar
measure and a measurable cocycle `alpha_i:X->K_i`,

```text
S_i(x,a)=(Tx,alpha_i(x)a).                               (3.2)
```

Equations (1.7)--(1.9) become

```text
kappa_(x,y)=Phi_(x,y)_*(m_(K_0) times m_(K_1)),          (3.3)

Phi_(Tx,Ty)(alpha_0(x)a,alpha_1(y)b)=T Phi_(x,y)(a,b),   (3.4)

Psi_(Tx,Ty)(alpha_0(x)a,alpha_1(y)b)
 =alpha_2(Phi_(x,y)(a,b))Psi_(x,y)(a,b).                 (3.5)
```

Together with the global row and column isomorphism conditions (1.10),
these are the exact compact-cocycle equations.  Notice that `Phi` may
depend on both fibre variables.  Replacing it by a deterministic coarse
map is an additional hard-joining hypothesis.

### 3.2 The fibrewise-hard finite-table subcase

Suppose, additionally, that the coarse output is a fixed equivariant map
`f(x,y)` and the finite fibres have a fixed Latin table

```text
q:K_0 times K_1->K_2.                                   (3.6)
```

Let the fibre cocycles be permutations
`a_i(x) in Sym(K_i)`.  Equivariance is then exactly

```text
q(a_0(x)u,a_1(y)v)=a_2(f(x,y))q(u,v)                    (3.7)
```

for almost every `(x,y,u,v)`.  Thus

```text
(a_0(x),a_1(y),a_2(f(x,y))) in Atp(q),                  (3.8)
```

where `Atp(q)` is the autotopism group of the Latin table.

If the table is allowed to vary measurably with `(x,y)`, (3.7) is replaced
by

```text
q_(Tx,Ty)(a_0(x)u,a_1(y)v)
 =a_2(f(x,y))q_(x,y)(u,v),                               (3.9)
```

which is a cocycle-conjugacy equation on the bundle of Latin tables.

For a common finite abelian fibre written additively, take

```text
q_(x,y)(u,v)=A u+B v+c(x,y)                              (3.10)
```

with commuting automorphisms `A,B`, and translation cocycles
`alpha_i(x)`.  Equation (3.9) reduces to the explicit cohomological
condition

```text
c(Tx,Ty)-c(x,y)
 =alpha_2(f(x,y))-A alpha_0(x)-B alpha_1(y).             (3.11)
```

Therefore the right side must be a coboundary for `T times T`.  Applying
every character of the finite abelian fibre gives the corresponding
circle-valued coboundary obstruction.  This is a legitimate obstruction
for the fibrewise-hard affine subcase; it says nothing about a soft
`Phi_(x,y)(u,v)` in (3.3).

### 3.3 A finite cocycle need not destroy mixing

No argument may replace “finite cocycle” by “nonmixing finite factor.”
Let `sigma` be the fair two-shift and put

```text
S(x,k)=(sigma x,k+x_0)             on {0,1}^Z times Z/2Z. (3.12)
```

Define a bi-infinite sequence `y` by `y_0=k` and

```text
y_(n+1)-y_n=x_n.                                          (3.13)
```

The map `(x,k)|->y` is an invertible measure isomorphism, sends product
measure to the fair Bernoulli measure, and conjugates `S` to the shift.
Thus the finite cocycle extension is itself Bernoulli and mixing.  This
positive-entropy example only falsifies a general cocycle shortcut; it is
not used in the zero-entropy conclusion.

---

## 4. An exact invariant soft distributed dilation

The following model shows that conditional softness, pairwise
independence, finite fibres, cocycle covariance, and a full-Latin graph
can coexist exactly.

Let

```text
G=Z/pZ,               K=Z/qZ                             (4.1)
```

for odd primes `p,q`, and let `phi:K->G` be any map.  On the coarse space
`X=G` take uniform measure and

```text
Tg=g+1.                                                  (4.2)
```

For all three fine roles let

```text
Z_i=G times K,              S_i(g,a)=(g+1,a),            (4.3)
```

with uniform measure.  Define the factor maps

```text
pi_0(g,a)=g,              pi_1(g,a)=g,
pi_2(g,a)=g+phi(a),                                      (4.4)
```

and the fine operation

```text
F((g,a),(h,b))=(2g-h,2a-b).                              (4.5)
```

All arithmetic is in the indicated groups.

### Theorem 4.1 (finite affine invariant stress)

The data (4.1)--(4.5) form a distributed equivariant measured full-Latin
dilation.  Its coarse graph law is

```text
lambda_phi
 =Law(X,Y,2X-Y+N),                                      (4.6)
```

where `X,Y` are independent uniform on `G` and

```text
N=phi(C),                 C uniform on K                (4.7)
```

is independent of them.  The law `lambda_phi` is invariant and pairwise
independent.  It is nonproduct when `phi_*m_K` is not uniform on `G`, and
its output kernel is non-Dirac when `phi_*m_K` is not a point mass.

#### Proof

Because `p,q` are odd, both multiplication by `2` and multiplication by
`-1` are bijections.  Formula (4.5) is therefore a full Latin operation
on `G times K`; it is affine with commuting coefficients and hence medial.
Moreover

```text
F(S_0(g,a),S_1(h,b))
 =(2g-h+1,2a-b)=S_2F((g,a),(h,b)),                       (4.8)
```

and every map in (4.4) intertwines `S_i` with `T`.

For independent uniform fine inputs, `C=2a-b` is uniform on `K` and
independent of `g,h`.  Applying `pi_2` to (4.5) gives (4.6)--(4.7).
The first two coarse coordinates are independent.  Conditional on `X`,
the variable `-Y+N` added to `2X` is uniform because `Y` is uniform; hence
`(X,2X-Y+N)` is product.  Conditional on `Y`, the variable `2X+N` is
uniform because multiplication by `2` is invertible; hence the remaining
pair is product.  Diagonal translation sends the expression in (4.6) to

```text
2(X+1)-(Y+1)+N=(2X-Y+N)+1,                              (4.9)
```

so the law is invariant.  Finally its conditional output law over `(X,Y)`
is the translate of `phi_*m_K`, proving the last assertions.  `square`

For a concrete soft nonproduct choice take `p=q=3` and

```text
phi(0)=phi(1)=0,                 phi(2)=1.               (4.10)
```

Then the noise law is `(2/3,1/3,0)`: neither uniform nor Dirac.

The fine labels conditioned on the coarse triple are correlated by the
constraint `phi(2a-b)=z-(2x-y)`.  Therefore this is not the local product
lift excluded in R-346.  The selector `a,b` lies in a finite compact
relative-Pinsker fibre.  The transformations (4.2)--(4.3) are periodic and
the fine extensions are not ergodic; the example is an exact invariant
stress, not a mixing example.

It proves that the conditional equations (1.7)--(1.10), the affine
cocycle equations, and pairwise independence alone do not force the
coarse joining to be product.  Any exclusion must genuinely use mixing,
off-diagonal provenance, or a relative-structure property absent here.

---

## 5. What off-diagonal provenance would additionally require

An invariant distributed dilation gives the graph joining

```text
tilde(lambda)
 =(z_0,z_1 |->(z_0,z_1,F(z_0,z_1)))_*(nu_0 times nu_1). (5.1)
```

It does not give a single transformation whose separated powers converge
to (5.1).  To retain the original off-diagonal provenance one would have
to prove all of the following additional statements.

1. The three extensions can be realized as role factors of one common
   extension `(Z,nu,S)->(X,mu,T)`.
2. At the original signed time tuples, the three fine role laws converge
   to `tilde(lambda)`, not merely their coarse factors to `lambda`.
3. Every pair of fine roles converges to product, so that the hard graph is
   a genuine least-order endpoint rather than pre-existing fibre
   dependence.
4. The common extension retains the required mixing and zero-entropy
   hypotheses.

Relatively Bernoulli fibres do give pairwise and higher fibre mixing, but
Corollary 2.3 says their relative-K noise cannot create a soft
zero-relative-entropy decoder.  Compact/finite fibres can carry the needed
relative Pinsker selector, as Section 4 shows, but their cocycle sums along
the escaping times determine whether the common extension mixes and
whether the selector survives.  Neither conclusion follows from static
compactness or from the one-step cocycle equation.

If one common mixing zero-entropy extension carried one homogeneous
equivariant full-Latin operation and its graph joining were itself an
ordinary off-diagonal cluster, the coordinatewise-origin theorem of R-336
would force mediality and the measured affine rectification would make the
system trivial.  Thus a successful distributed construction cannot simply
identify the three roles and declare its invariant graph to have
off-diagonal origin.

The exact remaining problem is therefore not static Latin dilation.  It is
a **relative Pinsker provenance theorem**: construct correlated
zero-relative-entropy fine labels from one cyclic orbit while preserving
pairwise product limits, or prove that every such cyclic selector collapses
to the two-role base.  That statement is not supplied by Bernoulli
universality, finite cocycles, or compact-group skew products.

---

## 6. Registry ledger

### Proposed mechanism

Replace one soft invariant threefold joining by a hard Latin graph on
three autonomous role extensions, enforce equivariance through fibre
cocycles, and then lift the original off-diagonal rows to those extensions.

### Strongest rigorously proved statements

- Proposition 1.1 gives the complete conditional-kernel and fibre-cocycle
  equations.
- Theorem 2.1 localizes every coarse decoder to the relative Pinsker
  algebra of its two input extensions.
- Corollary 2.3 excludes all-relatively-Bernoulli/local-K randomization for
  a soft output.
- Theorem 3.1 excludes two compact input extensions whenever the target
  conditional joining is nontrivial relatively weakly mixing.
- Equations (3.7)--(3.11) give the exact finite autotopism and affine
  cohomological obstructions in the fibrewise-hard subcase.
- Theorem 4.1 gives an exact soft nonproduct invariant distributed Latin
  dilation with finite compact fibres.

### Exact unresolved step

Build the correlated fine labels inside relative zero-entropy factors of
one common mixing extension and prove that their physical separated-power
rows converge to the hard graph law; or prove that such a cyclic relative-
Pinsker selector is base-measurable.  An arbitrary invariant distributed
dilation does not address this step.

### Strength classification

Relative Pinsker localization and compact/weak-mixing exclusion are strict
special-sector results.  The affine periodic stress satisfies all static
and cocycle identities but lacks mixing.  A provenance theorem for a
general zero-entropy mixing base would close the hard threefold endpoint
and is theorem-strength absent a new mechanism.

### Concrete tests

Relative Bernoulli products; finite compact cocycles; relatively weakly
mixing conditional joinings; finite Latin autotopism groups; affine
abelian fibre cocycles; the Bernoulli parity cocycle (3.12); and the exact
`Z/3` soft affine stress (4.10).

### Adversarial objections answered

- Fine role labels are independent before applying `F`, but are not
  falsely declared conditionally independent after the coarse output is
  fixed.
- Every use of relative entropy is over the explicit two-role base.
- A Bernoulli extension is used only under the relative-K theorem, not as
  a universal simulator.
- Finite cocycles are not assumed nonmixing.
- Compactness is invoked only under the exact FZ compact-extension
  hypothesis and only to infer compactness of an intermediate factor.
- The finite affine stress is invariant, full Latin, pairwise independent,
  soft, and nonproduct, but is explicitly not mixing.
- Three autonomous extensions are not silently identified with one common
  off-diagonal extension.

**Status:** completed distributed conditional/cocycle and relative-Pinsker
audit.  The relative-K and compact sectors have exact obstructions; a
compact invariant stress shows those obstructions do not extend to all
zero-relative-entropy dilations.  Off-diagonal provenance remains the
separate theorem-strength step.
