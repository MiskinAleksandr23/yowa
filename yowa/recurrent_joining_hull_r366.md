# R-366 — Recurrent envelopes of a graph-cluster orbit: the only recurrent base point is product

## 0. Scope and outcome

Let `r>=3` be the least possibly failed mixing order of an invertible
probability automorphism `(X,mu,T)`, and put

```text
G=Z^r/Z(1,...,1) ~= Z^(r-1).                          (0.1)
```

Assume that a pairwise-separated ordinary graph row converges to a
nonproduct joining `lambda`.  Every proper marginal of `lambda` is product.
The proposed route is to close the graph orbit under the independent root
action of `G`, select a minimal or recurrent nonproduct point (possibly in
a compact lift carrying norming witnesses), and combine recurrence or
Følner invariance with the known two-stage product identities.

The exact answer is negative, for a reason stronger than failure of an
abstract fixed-point theorem.

1. The complete tail class `C_r(T)` of pairwise-separated graph clusters is
   compact and `G`-invariant.  Its nonproduct part is invariant but is never
   closed when it is nonempty.  A fixed positive-defect level is closed but
   is never invariant.
2. If `eta` has all proper marginals product, then

   ```text
   B_g eta ->Pi             whenever g leaves finite subsets of G.       (0.2)
   ```

   This holds for every signed escape direction, not just pairwise-separated
   `g`.  Hence the orbit closure of every `eta!=Pi` is the one-point
   compactification `G union {infinity}`, with `Pi` at infinity.  The point
   `eta` has trivial stabilizer, no escaping return, and no nonproduct
   minimal subflow.
3. Every compact equivariant lift projects recurrence to the base.  Thus no
   honest compact lift carrying normalized response witnesses can contain a
   recurrent point above `lambda`.  Every minimal lifted subflow projects
   to `{Pi}`.  A lift can retain a witness only in a corona over `Pi`, where
   it no longer certifies a nonproduct joining.
4. The only invariant probability on `C_r(T)` is `delta_Pi`; the same is
   true on the complete labelled WAP graph hull.  Every Følner or Reiter
   orbit distribution converges to `delta_Pi`, uniformly over starting
   points and translates.  Its joining barycenter converges to `Pi`.
   Barycentric productness alone would not determine the distribution, but
   recurrence upgrades it to the point mass here.
5. There is a sharp response-operator theorem.  On

   ```text
   H_top=L2_0(mu)^(tensor(r-1)),
   C_eta:H_top->L2_0(mu),                               (0.3)
   ```

   one has, for every `eta` with proper product marginals,

   ```text
   eta!=Pi  iff C_eta!=0,
   ||C_eta||_ess=||C_eta||.                             (0.4)
   ```

   The equality follows because `C_eta* C_eta` commutes with a mixing
   diagonal product representation; a spectral slice above the essential
   norm would otherwise be a nonzero finite-dimensional invariant space.
   Coordinate shifts preserve both norms, while (0.2) makes the operators
   converge weakly to zero.  Thus neither operator norm nor essential norm
   is upper semicontinuous at the product boundary.
6. Norming-witness compactification fails literally.  Shift a remote
   near-maximizer contragrediently while translating `eta`; the response
   coefficient stays fixed, but the joining tends to `Pi` and the unit
   witness tends weakly to zero.  Unit spheres and orthonormal frames are
   not weakly compact; closing them adds zero or a singular state at
   infinity and loses the response equation.

Four origin-sensitive stresses locate the boundary precisely.

* For one fixed Bernoulli shift, the genuine two-coordinate graph joinings
  `(Id,T^n)_*mu` converge ordinarily to product while their response
  operators `U^n` have norm and essential norm one.  Their Følner
  barycenters converge to product even though the averaged response has
  norm and essential norm one at every stage.  This is a literal common-`T`
  graph-origin stress, and it occurs on every pair face of the `r`-graph
  hull.
* A fixed Bernoulli system also has centralizer involutions `C_m` whose
  mixing graph joinings converge ordinarily to a nonproduct two-component
  graph mixture.  Every fixed root translate of the limit is again an
  ordinary limit of those graph joinings, yet its orbit hull is a
  one-point compactification with product as the only recurrent/minimal
  point and Følner barycenter.  The maps `C_m` are not powers of `T`; this
  is the exact cyclic-origin boundary.
* The superlacunary three-layer WAP hull can be embedded with deterministic
  multigraph points converging to a nonproduct proper-product boundary and
  then to product.  It has the complete compact graph-stage topology,
  inversion, parastrophes, positivity, and the Ellis equation `p^2=c_Pi`,
  yet no nonproduct recurrent point.  Its one missing axiom is that all
  graph maps are powers of one common `T`; adding that axiom together with
  a nonproduct boundary is already the multiple-mixing problem.
* Stationary noisy parity has one common Bernoulli coordinate action, all
  proper marginals product, the exact transient orbit topology, and
  nonzero response with norm equal to essential norm.  It is not itself an
  off-diagonal graph cluster of that Bernoulli marginal; this isolates the
  remaining singular graph-origin tag.

Consequently Ellis idempotents and Følner invariance do force **the point
they select** to be product.  They do not force the original transient
`lambda` to equal product.  A successful recurrence route would need a new
same-`T` theorem making a bad level recurrent; compactness, graphness,
normalizing witnesses, operator essential norm, and the established
composition identities all point in the opposite direction.

---

## 1. Three different closures which must not be conflated

For a representative `g=(g_0,...,g_(r-1))` and a diagonally invariant
self-joining `eta`, define

```text
B_g eta=(T^(g_0) times ... times T^(g_(r-1)))_*eta.    (1.1)
```

This depends only on the class of `g` in `G`.  Let

```text
Delta_g=B_g Delta,
sep(g)=min_(i!=j)|g_i-g_j|.                            (1.2)
```

Work in the joining topology given by a fixed countable generating
probability algebra.  It is compact metrizable and detects ordinary weak
convergence of all bounded rectangle moments.

### 1.1 The complete separated cluster class

Put

```text
C_r(T)=intersection_(R>=1)
       closure{Delta_g:sep(g)>=R}.                     (1.3)
```

Equivalently, `eta in C_r(T)` exactly when one ordinary sequence satisfies

```text
Delta_(g(m))->eta,          sep(g(m))->infinity.       (1.4)
```

The diagonal selection proving the equivalence is standard: for the `j`th
target joining choose one graph row with separation at least `j` and
accuracy `1/j` on the first `j` tests.

### Proposition 1.1 (compactness and genuine invariance)

The set `C_r(T)` is compact and

```text
B_h C_r(T)=C_r(T)             for every fixed h in G. (1.5)
```

Every member belongs to

```text
P_r={eta:eta_I=mu^I for every proper I subsetneq [r]}. (1.6)
```

#### Proof

Formula (1.3) is an intersection of compact sets.  If (1.4) realizes
`eta`, then

```text
B_h eta=lim_m Delta_(g(m)+h).                          (1.7)
```

For fixed `h`, every pairwise difference in `g(m)+h` is the corresponding
difference in `g(m)` plus a fixed integer, so its absolute value still
tends to infinity.  This proves one inclusion in (1.5); use `-h` for the
other.  Projection of (1.4) onto a proper role set is a separated graph row
of order `<r`, so lower-order mixing gives the product marginal (1.6).
QED.

Thus it would be incorrect to say that the full tail cluster class is not
invariant.  The failure occurs in the subsets on which one wants to use
minimality.

### 1.2 The selected-sequence cluster set

For one chosen bad sequence `v_m`, its set of subsequential limits

```text
L(v)=intersection_N closure{Delta_(v_m):m>=N}          (1.8)
```

is compact but need not be invariant.  In general

```text
B_h L(v)=L(v+h),                                      (1.9)
```

the cluster set of a different sequence.  Saturating even one finite graph
point under all of `G` recovers the whole graph orbit, not a compact
bad-specific subsystem.

### 1.3 The nonproduct and fixed-defect subsets

Since every `B_h` is invertible and fixes `Pi`,

```text
C_r(T)\{Pi}                                           (1.10)
```

is invariant.  Section 2 shows that if it is nonempty, every one of its
orbits accumulates at `Pi`.  Hence (1.10) is not closed and not compact.

Let `Phi` be a continuous rectangle detector with `Phi(Pi)=0`.  For
`epsilon>0`, the bad level

```text
D_(Phi,epsilon)={eta in C_r(T):|Phi(eta)|>=epsilon}    (1.11)
```

is compact and disjoint from `Pi`, but it is not invariant when nonempty:
every escaping translate of each of its points eventually leaves it.  One
therefore cannot apply Zorn or Ellis minimality inside a set which is both
compact and known to retain the defect.  Compactness and invariance reside
in different subsets.

---

## 2. Full escape on the proper-product stratum

The basic theorem needs only twofold mixing of `T`.

### Theorem 2.1 (all-direction annihilation)

For every `eta in P_r`,

```text
B_g eta ->Pi             as g leaves finite subsets of G.       (2.1)
```

No positivity cone, ordering, or pairwise separation of the translating
`g` is required.

#### Proof

It suffices to treat an arbitrary sequence `g(m)->infinity`.  Normalize
each representative by `g_0(m)=0`.  After a subsequence, every bounded
coordinate is constant and every unbounded coordinate escapes in absolute
value.  Write the resulting nonempty partition as

```text
C={i:g_i(m)=c_i},        D={i:|g_i(m)|->infinity},     (2.2)
```

with `0 in C` and `D!=empty`.  Both `C` and `D` are proper role sets, so
the corresponding marginals of `eta` are `mu^C` and `mu^D`.

The coupling defines a contraction

```text
K_eta^(C,D):L2(mu^D)->L2(mu^C),
K_eta^(C,D)F=E_eta(F(x_D)|x_C).                        (2.3)
```

For bounded role tests put

```text
F_C=product_(i in C)U^(c_i)f_i,
F_D(m)=tensor_(i in D)U^(g_i(m))f_i.                   (2.4)
```

Against an elementary tensor `tensor_(i in D)h_i`, the matrix coefficient
of `F_D(m)` factors under `mu^D` as

```text
product_(i in D)<h_i,U^(g_i(m))f_i>
 ->product_(i in D)<h_i,1>mu(f_i).                    (2.5)
```

Twofold mixing treats both signs.  Density and uniform boundedness give
weak convergence of `F_D(m)` to the tensor of the means.  Apply the fixed
contraction (2.3), test against `F_C`, and use the product `C`-marginal.
The resulting rectangle moment is

```text
product_(i<r)mu(f_i).                                  (2.6)
```

Every subsequence has a further subsequence with this limit, so the
original sequence converges to `Pi`.  QED.

### Corollary 2.2 (exact orbit topology)

If `eta in P_r\{Pi}`, then its stabilizer in `G` is trivial and

```text
closure{B_g eta:g in G}
 ={B_g eta:g in G} union {Pi}                         (2.7)
```

is equivariantly homeomorphic to the Alexandroff one-point compactification
of the discrete group `G`.

#### Proof

If `B_h eta=eta` for `h!=0`, then `nh->infinity` in the torsion-free group
`G`, whereas `B_(nh)eta=eta`; Theorem 2.1 would give `eta=Pi`.  The orbit
map is therefore injective.  Theorem 2.1 says precisely that it extends by
`infinity|->Pi`; the extension is a continuous bijection from a compact
space to the Hausdorff orbit closure.  QED.

### Recurrence consequences

A point is recurrent here only if some sequence of distinct group elements
leaving finite sets returns it to each neighborhood.  Corollary 2.2 gives:

```text
eta in P_r is recurrent  iff  eta=Pi;                  (2.8)
the only minimal subflow of an orbit closure in P_r is {Pi}.             (2.9)
```

In fact a nonproduct orbit point is isolated in its own orbit closure.  Its
return set to a sufficiently small neighborhood is finite.  Calling the
bad boundary point recurrent would be an additional assertion which
already contradicts (2.1), not a consequence of compactness.

---

## 3. Ellis idempotents and compact lifts

### 3.1 What the composition identity actually selects

On the complete labelled WAP graph hull, let `p` be an Ellis limit of a
root-proper row and suppose

```text
p Delta=lambda.                                        (3.1)
```

Every directional Ellis remainder sends the graph hull into `P_r`, and
Theorem 2.1 makes any second directional remainder send that image to
`Pi`.  Thus for directional `p,q`,

```text
pq=c_Pi                                                (3.2)
```

on the complete hull.  In particular

```text
p^2=c_Pi,             p* p=c_Pi.                      (3.3)
```

A directional idempotent `e=e^2` therefore equals `c_Pi`.  Minimal-ideal
or IP-idempotent selection does not rigidify `lambda`; it applies a second
independent escaping index and erases it.

In ordinary sequence notation, for every escaping `w_n`,

```text
lim_n lim_m Delta_(v_m+w_n)=Pi.                        (3.4)
```

The iterated product can be diagonalized to one ordinary separated graph
sequence by choosing the inner index after the outer row.  This remains
true for arbitrary signs, because adding one fixed outer row cannot cancel
an inner difference once the inner index is sufficiently large.

The synchronized inverse identity is different:

```text
Delta_(v_m-v_m)=Delta.                                 (3.5)
```

Equation (3.5) couples the two indices.  Ellis multiplication and (3.4)
use independent iterated indices.  Replacing one by the other is exactly
the forbidden same-index/iterated-limit exchange; it supplies no return of
`lambda`.

### 3.2 No compact equivariant lift creates recurrence above `lambda`

### Proposition 3.1 (recurrence descends through every compact lift)

Let `pi_tilde:Z->C_r(T)` be a continuous equivariant map of compact
`G`-flows.  Then:

1. if `z in Z` is recurrent, `pi_tilde(z)` is recurrent;
2. the image of every minimal subflow of `Z` is a minimal subflow of
   `C_r(T)`;
3. consequently no recurrent point lies above a nonproduct member of
   `C_r(T)`, and every minimal subflow of `Z` projects to `{Pi}`.

#### Proof

If `g_n z->z`, continuity and equivariance give
`g_n pi_tilde(z)->pi_tilde(z)`.  The image of a compact minimal flow is a
compact minimal flow.  Apply (2.8)--(2.9).  QED.

This proposition is independent of how many witness coordinates are added.
A compact bundle of response vectors, states, frames, conditional kernels,
or finite partitions cannot make a point over `lambda` recurrent while
remaining a continuous equivariant lift.  It may have a minimal fiber
above `Pi`; that fiber does not change the joining coordinate selected by
Ellis or Følner arguments.

---

## 4. Invariant measures, Følner averages, and barycenters

### Theorem 4.1 (unique invariant probability on the tail class)

Every `G`-invariant Borel probability on `C_r(T)` is `delta_Pi`.

#### Proof

Fix any nonzero `h in G`.  For every `eta!=Pi`, Theorem 2.1 gives

```text
B_(nh)eta->Pi          as |n|->infinity.               (4.1)
```

Thus no nonproduct point is recurrent under the single automorphism `B_h`.
Poincare recurrence says that almost every point for a `B_h`-invariant
probability is recurrent.  Hence an invariant probability gives full mass
to `{Pi}`.  QED.

On the complete labelled graph hull, the same conclusion also follows
from the WAP identity (3.3).  A `G`-invariant probability is invariant under
every WAP Ellis map; applying `p` twice gives the point mass at the all-
product fixed point.  Therefore adjoining finite graph points, inverse
labels, and parastrophes creates no nonproduct invariant support.

### Theorem 4.2 (uniform Følner and Reiter erasure)

Let `(F_N)` be any Følner sequence in `G`.  For every continuous
`H:C_r(T)->C`,

```text
sup_(eta in C_r(T), h in G)
 | |F_N|^(-1)sum_(g in F_N)H(B_(g+h)eta)-H(Pi) | ->0. (4.2)
```

More generally, if `a_N` are Reiter probabilities on `G`,

```text
||tau_h a_N-a_N||_1->0       for every fixed h,        (4.3)
```

then the orbit distributions

```text
M_(N,eta)=sum_g a_N(g)delta_(B_g eta)                  (4.4)
```

converge to `delta_Pi`, uniformly in `eta`.

#### Proof

If uniform convergence failed, choose starting points and translates
witnessing a fixed error.  A weak cluster of the empirical probabilities
would be invariant by the Følner property, contradicting Theorem 4.1.
The same argument with the total-variation estimate (4.3) proves the Reiter
version.  QED.

Let

```text
bar:M_1(C_r(T))->J_r(T),        bar(M)=integral eta dM(eta)     (4.5)
```

be the joining barycenter.  It is continuous, affine, and equivariant.
Theorem 4.2 gives the ordinary joining limit

```text
sum_g a_N(g)B_g eta ->Pi.                              (4.6)
```

No density-one graph subsequence is extracted: (4.6) is a convex mixture,
not one unweighted graph row.

### Barycenter productness alone is weaker

If `M` is merely invariant, its barycenter is independently invariant in
every role and hence product.  One can see this without recurrence: shift
one coordinate by `T^n`, use invariance of the barycenter, and let
`|n|->infinity`; ergodicity factors that coordinate, and iteration factors
all roles.

The implication

```text
bar(M)=Pi  =>  M=delta_Pi                              (4.7)
```

is false in an ambient coupling simplex.  For signs, the two finite
proper-product laws

```text
p_+/-rho(x)=2^(-r)(1+/-rho product_i x_i),             (4.8)
```

with `0<rho<=1`, satisfy

```text
(p_rho+p_(-rho))/2=uniform product,                    (4.9)
```

while both components are nonproduct.  Theorem 4.1 obtains the stronger
point-mass conclusion only because an invariant probability is recurrent
almost everywhere and the actual root action has no nonproduct recurrent
point.  A proof using only the barycenter equation misses this support
step.

---

## 5. The top response and its essential norm

Put

```text
H_0=L2_0(X,mu),
H_top=H_0^(tensor(r-1)).                               (5.1)
```

For `eta in P_r`, its remote marginal is `mu^(r-1)`.  Define the top
response contraction

```text
C_eta:H_top->H_0                                      (5.2)
```

by

```text
<f_0,C_eta(f_1 tensor ... tensor f_(r-1))>
 =integral conjugate(f_0(x_0)) product_(i=1)^(r-1)f_i(x_i)deta. (5.3)
```

### Proposition 5.1 (continuity, covariance, and complete detection)

For `eta in P_r`:

```text
C_eta=0  iff eta=Pi.                                   (5.4)
```

Joining convergence inside `P_r` implies weak-operator convergence of
`C_eta`.  If `W_g=U^(g_1) tensor ... tensor U^(g_(r-1))`, then

```text
C_(B_g eta)=U^(-g_0) C_eta W_g.                        (5.5)
```

Diagonal invariance of `eta` gives the intertwining identity

```text
C_eta (U^n)^(tensor(r-1))=U^n C_eta,       n in Z.     (5.6)
```

#### Proof

Expand every bounded role test into its mean plus a centered part.  Since
every proper marginal of `eta` equals the corresponding product marginal,
all terms except the full centered tensor agree with `Pi`.  The remaining
term is exactly (5.3).  Hence (5.4).  Rectangle convergence proves WOT
convergence first on bounded elementary tensors; contraction and `L2`
density extend it to all vectors.

Formula (5.5) follows by changing variables in (5.3).  Formula (5.6)
follows by applying the common diagonal invariance of `eta`.  QED.

### Theorem 5.2 (response norm equals essential norm)

If `T` is mixing, then for every `eta in P_r`,

```text
||C_eta||_ess=||C_eta||.                               (5.7)
```

In particular every nonproduct pure-top response is noncompact.

#### Proof

The diagonal tensor representation

```text
V_n=(U^n)^(tensor(r-1)) on H_top                      (5.8)
```

is mixing: on elementary tensors its matrix coefficients are products of
centered mixing coefficients, and density completes the proof.  It has no
nonzero finite-dimensional invariant subspace.

Put `A=C_eta* C_eta`.  Equation (5.6) makes `A` commute with every `V_n`.
Suppose

```text
||C_eta||_ess<||C_eta||.                               (5.9)
```

Choose `t` strictly between their squared values.  By the Calkin
`C*`-identity, the spectral projection

```text
E=1_(t,infinity)(A)                                    (5.10)
```

is finite dimensional; it is nonzero because `t<||A||`.  Since `A`
commutes with `V_n`, its spectral projection `E` is invariant under every
`V_n`.  This contradicts mixing of (5.8).  Therefore (5.7) holds.  QED.

The usual compact-intertwiner obstruction gives only
`C_eta compact =>C_eta=0`.  Theorem 5.2 is sharper: the entire norm lies in
the essential spectrum.

### Corollary 5.3 (constant essential norm, weak product limit)

For every `g in G`, (5.5) gives

```text
||C_(B_g eta)||=||C_eta||,
||C_(B_g eta)||_ess=||C_eta||_ess.                     (5.11)
```

If `eta!=Pi` and `g_m->infinity`, Theorem 2.1 and Proposition 5.1 give

```text
C_(B_(g_m)eta)->0                 in WOT,              (5.12)
||C_(B_(g_m)eta)||_ess=||C_eta||>0.                    (5.13)
```

Thus on `P_r` the norm and essential norm coincide and are lower
semicontinuous, but they are not upper semicontinuous.  Compactness can
minimize such a functional; it cannot force a positive maximum to persist
at a cluster selected by recurrence or averaging.

---

## 6. Why normalized witness bundles are not compact

Fix `eta!=Pi`, choose

```text
0<c<||C_eta||,                                        (6.1)
```

and take unit vectors `F in H_top`, `f in H_0` with

```text
|<f,C_eta F>|>c.                                      (6.2)
```

Represent every `g` by `g_0=0`.  On the translated joining put

```text
F_g=W_g^(-1)F,               f_g=f.                   (6.3)
```

Equations (5.5) and (6.2) give the exact normalization

```text
|<f_g,C_(B_g eta)F_g>|>c       for every g.            (6.4)
```

### Lemma 6.1 (the normalizer escapes weakly)

As `g->infinity` in `G`,

```text
F_g->0 weakly in H_top.                                (6.5)
```

#### Proof

The independent-coordinate representation

```text
W_g=U^(g_1) tensor ... tensor U^(g_(r-1))              (6.6)
```

is a `C_0` representation of `G` on `H_top`.  Against two elementary
tensors, its coefficient is a product of centered Koopman coefficients.
If `g` leaves finite sets after `g_0=0`, at least one coordinate exponent
escapes in absolute value, so one factor tends to zero.  Density gives the
claim for arbitrary vectors.  QED.

Combining (2.1), (6.4), and (6.5), in the compact product of the joining
space with weak unit balls one has

```text
(B_g eta,F_g,f) ->(Pi,0,f),                            (6.7)
```

while the finite-stage coefficients stay above `c`.  At the limit the
response coefficient is zero.  Consequently the locus

```text
{(nu,F',f'):||F'||=||f'||=1,
                 |<f',C_nu F'>|>=c}                   (6.8)
```

is not compact in the weak product topology.  The unit sphere is not weakly
closed, and the response pairing is not jointly continuous when both the
operator and its vectors move.

### Essential-norm witnesses do not repair the loss

For every `c<||C_eta||_ess`, the spectral proof of Theorem 5.2 supplies an
infinite orthonormal family on which the response stays above `c` after a
minor spectral cutoff.  Translate the entire frame by `W_g^(-1)`.  Each
fixed frame vector tends weakly to zero.  Coordinatewise weak closure
therefore loses both unit norm and the Gram matrix.  The space of normalized
orthonormal frames is not compact.

One may retain normalization by passing to states on `B(H_top)` or the
Calkin algebra.  Cluster states at infinity are then singular and can norm
the essential class.  But the map

```text
nu |-> C_nu* C_nu                                    (6.9)
```

is not continuous for joining/WOT convergence: (5.12)--(5.13) are already
a counterexample.  Hence the equation tying such a singular state to the
base response is not closed.  A minimal state in the witness corona lies
over `Pi`, in agreement with Proposition 3.1, and yields no fixed
observable detecting `lambda`.

---

## 7. Mandatory origin-sensitive stresses

### 7.1 A genuine common-`T` graph sequence with fixed essential norm

Let `T` be the fair two-sided Bernoulli shift and `U` its Koopman unitary on
`H_0`.  The twofold graph joinings

```text
gamma_n=(Id,T^n)_*mu                                  (7.1)
```

converge ordinarily to `mu^2` as `|n|->infinity`.  Their conditional
responses from the second coordinate to the first are, up to the harmless
adjoint convention,

```text
K_(gamma_n)=U^n.                                      (7.2)
```

Therefore

```text
K_(gamma_n)->0 in WOT on H_0,
||K_(gamma_n)||=||K_(gamma_n)||_ess=1.                 (7.3)
```

This is not an abstract joining model: every stage is one actual graph of
a power of one fixed mixing transformation, and the limit is ordinary.
The same sequence is any chosen pair face of an `r`-fold graph row.

There is a stronger Følner stress.  Put

```text
sigma_N=N^(-1)sum_(n=0)^(N-1)gamma_n,
A_N=N^(-1)sum_(n=0)^(N-1)U^n.                         (7.4)
```

Then

```text
sigma_N->mu^2,
A_N->0 strongly on H_0,                               (7.5)
```

but

```text
||A_N||=||A_N||_ess=1           for every N.           (7.6)
```

Indeed, the closed span of the Bernoulli coordinate signs is a bilateral
shift copy of `ell^2(Z)`.  Under Fourier transform, `A_N` is multiplication
by

```text
m_N(z)=N^(-1)sum_(n=0)^(N-1)z^n.                      (7.7)
```

Its essential supremum on the circle is one: on every neighborhood of
`z=1` it is arbitrarily close to one.  This proves (7.6), while the mean
ergodic theorem proves (7.5).  Norming vectors concentrate in progressively
smaller spectral neighborhoods of `1`; no fixed vector survives.

Thus even a genuine graph-origin Følner barycenter may converge to product
while response norm and essential norm remain maximal.  These norms cannot
be the upper-semicontinuous invariant needed to keep a fixed defect.

### 7.2 A stationary centralizer-graph limit with no nonproduct recurrence

There is a nonproduct ordinary graph limit in one fixed finite-alphabet
stationary system which realizes the whole recurrence failure, missing only
the requirement that the graph maps be powers.

Let

```text
X=({0,1}^Z)^2,
mu=(fair Bernoulli)^2,                                  (7.8)
```

write points as `(a,b)`, and let `T` shift both tracks.  For `m>=1`, define
the equivariant majority mask

```text
s_t^(m)(b)=1{sum_(j=-m)^m b_(t+j)>m},                  (7.9)
```

and the automorphisms

```text
C_m(a,b)=(a xor s^(m)(b),b),
F(a,b)=(1-a,b).                                       (7.10)
```

Conditional on `b`, `C_m` is translation by a fixed element of the Haar
Bernoulli `a`-track.  Hence it preserves `mu`, is an involution, and
commutes with `T`.  Every graph system

```text
Gamma_m=(Id,C_m)_*mu                                  (7.11)
```

is isomorphic to the fixed Bernoulli shift and is mixing.

For every fixed finite set of times, the overlapping odd majority windows
agree with probability `1-O(m^(-1/2))`; after conditioning on the finitely
many visible `b` bits, their common value is asymptotically a fair
independent bit.  Cylinder convergence therefore gives the ordinary limit

```text
Gamma_m->Gamma=(Delta_Id+Delta_F)/2.                   (7.12)
```

This limit is nonproduct.  Let the root action be

```text
R_k rho=(Id,T^k)_*rho.                                (7.13)
```

Since `C_m` and `F` commute with `T`, for every fixed `k`,

```text
R_k Gamma_m=(Id,T^k C_m)_*mu
 ->Gamma_k:=(Delta_(T^k)+Delta_(T^k F))/2.             (7.14)
```

Thus every point of the root orbit of `Gamma` is itself an ordinary limit
of genuine mixing graph joinings in the centralizer of the same `T`.

Mixing gives

```text
Gamma_k->Pi                  as |k|->infinity.          (7.15)
```

The points are distinct.  If `v(a,b)=(-1)^(b_0)`, then `F` leaves the
`b`-track fixed and

```text
integral v(x)v(y)dGamma_k=1_(k=0).                     (7.16)
```

Consequently

```text
closure{Gamma_k:k in Z}={Gamma_k:k in Z} union {Pi},  (7.17)
```

with no nonproduct recurrent point, unique minimal set `{Pi}`, and unique
invariant probability `delta_Pi`.  For every Følner sequence `F_N` and
arbitrary starting translates `s_N`,

```text
|F_N|^(-1)sum_(k in F_N)R_(s_N+k)Gamma->Pi.            (7.18)
```

The detector (7.16) contributes at most `1/|F_N|` when `F_N` is an interval
and tends to zero for arbitrary Følner sets by the finite-exception
argument.

This is stronger than an abstract PI-joining stress: it uses one fixed
stationary Bernoulli system, actual measure-preserving graph maps, mixing
of every finite graph system, ordinary cylinder limits, and the literal
root action on the whole limit orbit.  Its exact missing property is

```text
C_m=T^(n_m) for integers n_m.                          (7.19)
```

The example therefore refutes a general graph-compactness-to-recurrence
lemma without pretending to refute twofold mixing of powers.

### 7.3 A deterministic multigraph WAP hull with the complete transient package

Let `G=Z^(r-1)` and choose a signed Weyl-symmetric superlacunary,
translation-finite set `S`.  In the shift hull of its marker there are
exactly three layers

```text
{R_g a:g in G},       {R_g e_0:g in G},       {0},     (7.20)
```

and along the marked escaping sequence the Ellis map satisfies

```text
P(R_g a)=R_g e_0,
P(R_g e_0)=0,
P(0)=0,
P*=P,                 P^2=c_0.                        (7.21)
```

The orbit closure of `e_0` is the one-point compactification of `G`; its
only minimal point and invariant probability are `0` and `delta_0`.

The probability realization of the graphical WAP construction embeds this
hull continuously in fixed-marginal `r`-couplings so that

```text
R_g a       |-> Gamma_g,       Gamma_g deterministic multigraph,
R_g e_0     |-> eta_g in P_r\{Pi},
0           |-> Pi,                                      (7.22)
```

with

```text
Gamma_(v_m+g)->eta_g,
eta_(v_m+g)->Pi.                                      (7.23)
```

The `Gamma_g` can be chosen mutually singular.  Finite labelled copies
make inversion and every parastrophe literal; convexification makes the
action positive affine.  Hence this is a compact graph-stage stress, not
merely an abstract pairwise-independent joining.  It realizes the same
transient graph-to-pure-top-to-product topology and the full Ellis identity
used by the recurrence proposal.

What it does not realize is one common cyclic spatialization

```text
Gamma_g=(Id,T^(g_1),...,T^(g_(r-1)))_*mu
for one fixed T and all g.                             (7.24)
```

The graph maps in (7.22) are selected separately.  This is the exact sole
missing axiom.  A stress satisfying (7.24), lower-order mixing, and a
nonproduct boundary in (7.23) would itself be a least-order counterexample.
Thus (7.20)--(7.23) refute every recurrence conclusion based only on the
proved compact/topological/graph-stage package, while making no claim to
solve the open problem.

### 7.4 Stationary noisy parity: the full response package with one common action

For `0<|rho|<1`, put an iid copy at each time of the sign law

```text
P(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                         (7.25)
```

Every coordinate process is the same Bernoulli shift `T`, every proper
role family is independent, and the joining `eta_rho` is nonproduct and
diagonally Bernoulli.  The independent coordinate powers `B_g` are literal
powers of this one common `T`.  Theorem 2.1 gives

```text
B_g eta_rho->Pi             as g->infinity,            (7.26)
```

and its orbit closure is the one-point compactification of `G`.

On Walsh functions, the response maps a common finite-time remote parity
to the anchor parity with coefficient `rho^|A|` and kills mismatched time
sets.  Hence

```text
||C_(eta_rho)||=||C_(eta_rho)||_ess=|rho|.             (7.27)
```

This standard stationary model simultaneously realizes common-`T`
coordinate spatiality, proper independence, soft nonzero response,
essential norm, and the exact transient orbit topology.  It is not an
off-diagonal graph cluster of its Bernoulli marginal, because that marginal
mixes of all orders.  Its missing datum is only the singular graph-to-
boundary origin.  Together, Sections 7.1--7.4 isolate every axiom rather
than replacing the problem by an arbitrary PI coupling.

---

## 8. Signed rows, ordinary limits, and quantifier audit

1. **Signs and interlacing.**  The group is the quotient by common
   translations.  Representatives are normalized by `g_0=0`, not ordered.
   Theorem 2.1 separates bounded from absolute-value escaping coordinates
   and treats positive and negative powers identically.
2. **Fixed translations.**  Invariance of `C_r(T)` uses only a fixed `h`.
   The synchronized choice `h_m=-v_m` is not one group action iterated on a
   fixed point and is never called recurrence.
3. **Ordinary convergence.**  The class `C_r(T)` is defined by ordinary
   sequences.  Equations (2.1), (3.4), (4.2), (4.6), and all four stresses
   have ordinary sequential formulations.  Ellis nets are used only to
   summarize the already-proved composition law on the complete hull.
4. **No limit exchange.**  The product identity takes two independent
   iterated escaping limits.  Same-index inverse cancellation is retained
   separately in (3.5).
5. **Fixed versus moving witnesses.**  Every fixed response matrix
   coefficient vanishes at the product boundary.  Equations (6.3)--(6.5)
   display the exact moving witness needed to retain the norm.  It is never
   inserted into a mixing limit as though fixed.
6. **Averages are not rows.**  Følner and Reiter barycenters are convex
   weighted joinings.  Their convergence to product is not substituted for
   convergence along the original arbitrary graph sequence.
7. **Stress status.**  The Bernoulli pair model has exact common-`T` graph
   origin but only tests the operator compactification.  The multigraph WAP
   hull has the entire graph-stage recurrence package but not one common
   power generator.  Noisy parity has the common action and pure-top
   response but not graph-cluster origin.  The stationary centralizer model
   has a nonproduct ordinary limit of mixing graph systems but its maps are
   not powers.  None is claimed as a multiple-mixing counterexample.

---

## 9. Exact frontier

The compactness/recurrent route proves a complete conditional statement:

```text
if a nonproduct bad level contained a recurrent or invariantly supported
graph-cluster point, then that point would equal Pi.                    (9.1)
```

But the actual dynamical theorem is stronger in the opposite direction:
every hypothetical nonproduct `lambda in C_r(T)` is transient, its bad
return sets are finite near the orbit point and have zero upper Banach
density, and every normalized invariant average erases it.

The response norm provides no hidden compact mass.  It equals its essential
norm, stays constant under root translation, and is carried by witnesses
which escape weakly.  Any honest compact lift still projects recurrence to
`Pi`; any corona retaining normalization loses the continuous equation to
the joining response.

Therefore a positive R-366 continuation would require a new theorem using
the simultaneous common-power identities of one fixed `T` to prove that a
fixed nonzero graph correlation level is recurrent, piecewise syndetic, or
has positive invariant mass.  The established Ellis product law, Følner
invariance, barycenters, operator norm, essential norm, and compact witness
lifts do not provide such a theorem.
