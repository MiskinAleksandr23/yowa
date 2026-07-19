# R-325 — Nonabelian compact cocycles, regular representations, and Fock stationarization

## 0. Scope and exact outcome

Let a hypothetical least-order failure be put in the lossless phase form of
R-318.  Thus, after normalizing one time to zero, there are unit-modulus
functions `u_0,...,u_(r-1)` and separated integers `n_i(m)` such that

```text
h_m=product_(i=1)^(r-1) u_i o T^(n_i(m)),
|h_m|=1,
|int u_0 h_m dmu|>=delta>0.                           (0.1)
```

R-318 realizes (0.1) as a matrix coefficient of a moving circle shear, but
an abelian cocycle cannot stationarize those shears because of its rectangle
identity.  This report tests whether noncommutativity removes that obstruction.

The following conclusions are proved.

1.  A nonabelian compact cocycle still satisfies an exact ordered rectangle
    identity.  If a selected matrix coefficient realizes `h_m` at the
    Cauchy--Schwarz bound, then there is a sharp dichotomy.  Either the
    associated projective stabilizer is proper, in which case a compact
    homogeneous factor is rigid along the selected times and the skew product
    is not mixing, or the encoded line is invariant and the construction has
    collapsed to a one-dimensional abelian character.  The statement remains
    true under asymptotically exact `L2` realization.
2.  Over a base which factors onto the physical phase-lift action, the
    character alternative obeys exactly the scalar rectangle contradicted in
    R-318.  Hence no compact nonabelian group, including a countable product of
    unitary groups, gives an exact lossless repair of the moving shear.
3.  For a countable group acting by a `C_0` probability action, cocycle escape
    in probability gives a mixing classical skew product.  Every regular,
    Bernoulli, Gaussian, and centered Fock coefficient is then erased.  A
    coefficient bounded away from zero quantitatively forces failure of
    escape.
4.  Independent nonabelian compact noise has an exact Fourier-operator
    criterion.  Central noise and, more generally, noise with strict Fourier
    operator-norm contraction attenuate every interspersed signal uniformly.
    Norm-one noncentral noise admits an orientation-recycling phenomenon; a
    two-dimensional example shows why spectral radius alone is insufficient
    after deterministic signal matrices are inserted.
5.  The saturation hypothesis is essential.  An explicit `SU(2)` family has
    matrix coefficient `c z`, `0<c<1`, for every phase `z`, while its
    projective images move through a latitude and are not contained in a fixed
    stabilizer coset.  Thus the untested residual architecture is a
    nonsaturated, correlated, finite-dimensional compact cocycle over a base
    not preserving the physical time factor.  It would have to use hidden
    projective orientations to satisfy all ordered cocycle rectangles and
    prove mixing without strict Fourier contraction.  No such stationarization
    is constructed here.

The results below are architecture theorems, not an assertion that every
possible encoder belongs to one of these classes.

---

## 1. Nonabelian compact skew products and their ordered rectangle

Let `(W,nu,R)` be an invertible probability system, let `K` be a compact
metrizable group with Haar probability `m_K`, and let `a:W->K` be measurable.
Use the left skew product

```text
S(w,k)=(Rw,a(w)k).                                     (1.1)
```

For `n>0`, put

```text
A_n(w)=a(R^(n-1)w)...a(Rw)a(w),
A_0=e,
A_(-n)(w)=A_n(R^(-n)w)^(-1).                          (1.2)
```

Then, for all signed integers `n,l`,

```text
A_(n+l)(w)=A_l(R^n w)A_n(w).                          (1.3)
```

Since `n+l=l+n`, noncommutativity does not remove compatibility.  It changes
it to the ordered rectangle

```text
A_l(R^n w)A_n(w)=A_n(R^l w)A_l(w).                   (1.4)
```

Let `pi:K->U(H_pi)` be an irreducible continuous unitary representation.
Peter--Weyl decomposition of `L2(K)` shows that the nontrivial `pi`-sector is
transported by the matrix cocycle `pi(A_n)`.  We record the exact criterion
because it prevents a mixing proof from being hidden in notation.

### Proposition 1.1 (nonabelian compact-skew criterion)

The skew product (1.1) is mixing if and only if `R` is mixing and, for every
nontrivial irreducible `pi`, every `xi,eta in H_pi`, and every bounded
`f,g` on `W`,

```text
int conjugate(f(w)) g(R^n w)
    <xi,pi(A_n(w))eta> dnu(w) ->0                    (1.5)
```

as `|n|->infinity`.

#### Proof

The matrix coefficients of all irreducible representations form a dense
subspace of `L2(K)`.  Under left multiplication by `A_n(w)`, the row index of
a `pi`-matrix coefficient is multiplied by `pi(A_n(w))` (or its adjoint,
depending on the inner-product convention).  Distinct Peter--Weyl sectors are
orthogonal.  The trivial sector is exactly the Koopman representation of `R`,
and every nontrivial sector gives (1.5).  Necessity follows by testing these
sectors.  Sufficiency follows first for finite Peter--Weyl sums and bounded
base functions, then for all of `L2(W times K)` by density and unitary
boundedness.  QED.

Thus proving (1.5) for the particular coefficient carrying (0.1) is part of
the desired conclusion; Peter--Weyl decomposition alone supplies no decay.

---

## 2. Saturated matrix coefficients force a homogeneous rigid factor

Fix a continuous unitary representation `pi:K->U(H)` and unit vectors `p,q`.
The projective stabilizer of `q` is

```text
H_q={g in K: pi(g)q belongs to C q}.                  (2.1)
```

It is a closed subgroup.  The orbit of the line `[q]` is canonically the
compact homogeneous space `K/H_q`.

### Theorem 2.1 (approximate saturation/coset dichotomy)

Let `N_m` be signed integers with `|N_m|->infinity`, and let `z_m:W->S^1`.
Assume

```text
|| <p,pi(A_(N_m))q>-z_m ||_(L2(W)) ->0.               (2.2)
```

Then exactly one of the following structural alternatives applies.

1. `H_q` is a proper subgroup.  In this case the compact skew product `S` is
   not mixing.  More precisely, its associated `K/H_q` factor has two fixed
   bounded continuous observables whose correlation along `N_m` tends to a
   nonproduct limit.
2. `H_q=K`.  Then `Cq` is a `K`-invariant line.  There is a continuous
   character `chi:K->S^1` such that

   ```text
   pi(g)q=chi(g)q                                      (2.3)
   ```

   for every `g`, the line `Cp` equals `Cq`, and (2.2) is a scalar-character
   cocycle realization, up to one fixed phase.

#### Proof

For a unitary `U` and a unit phase `z`, equality at the Cauchy--Schwarz bound
has the quantitative form

```text
||Uq-zp||^2=2-2 Re(conjugate(z)<p,Uq>).                (2.4)
```

Consequently (2.2) implies

```text
int ||pi(A_(N_m)(w))q-z_m(w)p||^2 dnu(w)->0.           (2.5)
```

In particular, the projective orbit `K[q]` approaches `[p]`.  Since that
orbit is compact, `[p]` belongs to it.  Choose `g_0 in K` with

```text
pi(g_0)q belongs to C p.                               (2.6)
```

The quotient map `K/H_q -> K[q]` is a homeomorphism.  Equation (2.5) therefore
gives

```text
dist_(K/H_q)(A_(N_m)(w)H_q,g_0H_q)->0                 (2.7)
```

in probability.

Suppose first that `H_q` is proper.  Equip `K` with a compatible bi-invariant
metric and `K/H_q` with the induced invariant metric.  There exists a
nonconstant continuous function `phi` on `K/H_q` which is invariant under
left multiplication by `H_q`; for example, take a nonconstant continuous
function of the distance to the base point `H_q`.  On the associated factor

```text
S_bar(w,xH_q)=(Rw,a(w)xH_q),                           (2.8)
```

define

```text
F(w,xH_q)=phi(xH_q),
G(w,xH_q)=phi(g_0^(-1)xH_q).                           (2.9)
```

By (2.7), bi-invariance of the metric, and uniform continuity of `phi`,

```text
G o S_bar^(N_m)-F ->0 in L2.                           (2.10)
```

Indeed, when `A_(N_m)=g_0h` with `h in H_q`, the two functions agree exactly,
because `phi(hxH_q)=phi(xH_q)`; (2.7) gives the approximate statement.
It follows that

```text
int F (G o S_bar^(N_m)) -> int phi^2 dm_(K/H_q)
  > (int phi dm_(K/H_q))^2.                            (2.11)
```

This contradicts mixing.

If `H_q=K`, every `pi(g)` preserves `Cq`.  The scalar in (2.3) is continuous
and multiplicative, hence a character.  Equation (2.6) forces `Cp=Cq`, and
(2.2) is the asserted character realization.  QED.

### Corollary 2.2 (exact projective rigidity)

If

```text
<p,pi(A_(N_m)(w))q>=z_m(w)                            (2.12)
```

almost surely for every `m`, and `H_q` is proper, then the factor (2.8) is
exactly rigid between two fixed fiber sets.  Namely, for a sufficiently small
ball `C` about `H_q`, with `0<m(C)<1`,

```text
S_bar^(N_m)(W times C)=W times g_0 C                 (2.13)
```

modulo null sets.  Thus the corresponding intersection has measure `m(C)`
rather than `m(C)^2`.

#### Proof

Equation (2.12) and (2.4) give `A_(N_m)(w) in g_0H_q`.  A metric ball about
the base point is invariant under left `H_q`, so (2.13) follows.  QED.

This conclusion uses neither commutativity nor finite dimensionality.  It
applies to every continuous unitary representation of every compact
metrizable group.

---

## 3. The ordered rectangle collapses on a saturated line

Theorem 2.1 already excludes the proper-stabilizer case from any mixing
construction.  In the invariant-line case, noncommutativity disappears.

### Proposition 3.1 (scalar rectangle on the coherent line)

Assume that a base extension `(W,R)` factors onto the phase-lift action
`(X,T)` and that `h_m` in (0.1) is pulled back to `W`.  Suppose unit vectors
`p,q`, a compact cocycle, and encoder times `N_m` satisfy (2.2).  If the
resulting compact skew product can be mixing, then the character alternative
of Theorem 2.1 must hold.  Put

```text
B_n=chi(A_n).                                         (3.1)
```

Then `B_n` is a circle cocycle and

```text
B_l o R^n times B_n = B_n o R^l times B_l             (3.2)
```

for all signed `n,l`.  Moreover, after a fixed phase normalization,

```text
||B_(N_m)-h_m||_2->0.                                 (3.3)
```

Consequently the uniform phase-site rectangle gap of R-318 contradicts
(3.3).

#### Proof

Apply `chi` to (1.3)--(1.4).  Since `chi` is one-dimensional, the ordered
products become the scalar identity (3.2).  The last assertion of Theorem
2.1 gives (3.3).  On the physical phase factor, the two monomials

```text
h_m(h_l o R^(N_m)),
h_l(h_m o R^(N_l))                                    (3.4)
```

have, for each role `i>0`, phase-site multisets

```text
{n_i(m),N_m+n_i(l)},
{n_i(l),N_l+n_i(m)}.                                  (3.5)
```

After thinning the `n_i(m)` and nonzero one-sign `N_m` to be distinct, these
multisets cannot agree.  In the nondegenerate phase lift of R-318, every
uncancelled phase coordinate has all nonzero conditional Fourier coefficients
bounded by `theta<1`.  Hence

```text
||h_m(h_l o R^(N_m))-h_l(h_m o R^(N_l))||_2
 >=sqrt(2(1-theta)).                                  (3.6)
```

On the other hand, (3.2)--(3.3) bound the left side by twice the sum of the
two interpolation errors.  This tends to zero for two sufficiently large
distinct indices, a contradiction.  The cocycle identity and the argument
are valid for signed times by (1.2).  QED.

### Remark 3.2 (diagonal version without invoking characters)

If `p=q` and

```text
||pi(A_(N_m))q-h_m q||_(L2(W;H))->0,                  (3.7)
```

one may apply the noncommutative rectangle (1.4) directly to `q`.  Unitarity
gives

```text
||h_m(h_l o R^(N_m))-h_l(h_m o R^(N_l))||_2
 <=2(e_m+e_l),                                        (3.8)
```

where `e_j` is the error in (3.7).  Thus the nonabelian matrices themselves
already reproduce the forbidden scalar rectangle on a coherent line.

### Corollary 3.3 (compact products do not repair saturation)

Theorems 2.1 and 3.1 apply without change when `K` is a finite or countable
product of compact metrizable unitary groups.  Passing to more matrix blocks
does not evade the dichotomy: the one coefficient which reaches its
Cauchy--Schwarz bound either generates a rigid homogeneous factor or lies on
a character line.

### Proposition 3.4 (direct free-word interpolation fails the ordered rectangle)

Let `s=r-1>=2`, let

```text
Gamma=K_1 * K_2 * ... * K_s                            (3.9)
```

be a free product of nontrivial groups, and let `iota_i:K_i->Gamma` be the
canonical injections.  Suppose the phase variables in (0.1) take values in
subgroups `K_i` (in particular, one may take every `K_i=S^1`) and define the
reduced role word

```text
G_m(x)=iota_1(u_1(T^(n_1(m))x)) ...
       iota_s(u_s(T^(n_s(m))x)).                       (3.10)
```

There is no `Gamma`-valued cocycle over the physical phase-lift action and no
distinct nonzero encoder times `N_m` for which

```text
A_(N_m)=G_m                                            (3.11)
```

almost surely for two distinct sufficiently thinned stages.

#### Proof

The ordered rectangle (1.4) would give

```text
G_l(T^(N_m)x)G_m(x)=G_m(T^(N_l)x)G_l(x).              (3.12)
```

On the event that all displayed letters are nonidentity, both sides are
reduced words with the same factor-type sequence

```text
(1,2,...,s,1,2,...,s).                                (3.13)
```

Uniqueness of free-product normal form therefore equates the letters
position by position.  In particular, for every role `i`, it requires

```text
u_i(T^(n_i(m))x)=u_i(T^(n_i(l))x).                    (3.14)
```

The nondegenerate phase lift of R-318 gives every phase site an independent
Haar component of weight at least `1-theta>0`.  Since the two sites in (3.14)
are distinct after thinning, there is positive probability that all letters
in (3.12) are drawn from their Haar components; on that event they are
nonidentity and (3.14) has probability zero.  Hence (3.12) cannot hold almost
surely.  QED.

Thus putting the `r-1` physical phases into distinct free factors does avoid
commuting them, but it makes the cocycle rectangle more rigid, not less.  A
free-product proposal can survive only by adding hidden word segments whose
normal-form cancellations vary with the stage.  If those segments escape in
word length, Section 5 erases every fixed regular/Fock coefficient; if they
return to a bounded word sector with positive mass, the same escape proof of
mixing is unavailable.

---

## 4. Sharpness: nonsaturated `SU(2)` phases need not lie in one coset

Fix `0<c<1`, put `s=sqrt(1-c^2)`, and for `z in S^1` define

```text
g(z)= [ c z       -s       ]
      [ s          c z_bar ].                         (4.1)
```

Then `g(z) in SU(2)` and, in the defining representation,

```text
<e_1,g(z)e_1>=c z.                                    (4.2)
```

The projective lines

```text
[g(z)e_1]=[c z,s]                                     (4.3)
```

vary with `z`.  The projective stabilizer of `e_1` is the diagonal torus,
and a fixed left coset of that stabilizer sends `[e_1]` to one fixed line.
Thus the family (4.1) is not contained in a fixed such coset.

This proves that the saturation threshold in Theorem 2.1 is real.  From the
identity `<p,Uq>=c z` with `c<1` one cannot infer a coherent projective line.
Any no-go theorem for the residual compact architecture must use the full
cocycle compatibility, stationarity, or mixing, not only one matrix entry.

### Proposition 4.1 (diagonal replica tomography is nonergodic)

One might try to remove the factor `c` in (4.2) by taking many independent
Haar probes driven by the same compact cocycle and applying a law-of-large-
numbers phase decoder.  This destroys ergodicity before any limit is taken.
For every `L>=2`, consider

```text
S_L(w,k_1,...,k_L)
 =(Rw,a(w)k_1,...,a(w)k_L).                            (4.4)
```

Then every relative coordinate

```text
k_i^(-1)k_j                                            (4.5)
```

is invariant under `S_L`.  If `K` is nontrivial, this gives a nonconstant
invariant factor, so `S_L` is not ergodic and cannot be mixing.  The same is
true for countably many diagonal replicas.  Giving the replicas independent
noise removes the invariant ratios, but then Propositions 7.1--7.2 apply and
the common phase is attenuated.

Thus empirical tomography of a nonsaturated matrix entry is not a lossless
mixing repair.

---

## 5. Countable-group cocycles and the exact `C_0` escape mechanism

Let `Gamma` be a countable discrete group acting by p.m.p. automorphisms
`alpha_g` on a standard probability space `(Y,lambda)`.  The action is `C_0`
if, for all centered `P,Q in L2(Y)`,

```text
<P,U_(alpha_g)Q> ->0                                  (5.1)
```

as `g` leaves every finite subset of `Gamma`.

Let `a:W->Gamma` be a cocycle generator, define `A_n` by the ordered formulas
(1.2), and set

```text
S_Gamma(w,y)=(Rw,alpha_(a(w))y).                       (5.2)
```

### Theorem 5.1 (`C_0` cocycle escape implies mixing)

Assume `R` is mixing, the `Gamma`-action is `C_0`, and, for every finite
`E subset Gamma`,

```text
nu{A_n in E}->0                                       (5.3)
```

as `|n|->infinity`.  Then (5.2) is mixing.

#### Proof

For simple tensors, the fiber part of a matrix coefficient is

```text
phi(A_n(w))=<P,U_(alpha_(A_n(w)))Q>.                  (5.4)
```

If `P,Q` are centered, (5.1) makes `phi` uniformly small outside a finite
set, and (5.3) removes that finite set.  Bounded base multipliers do not
change the estimate.  If exactly one of `P,Q` is constant, the coefficient
is zero; if both are constant, mixing reduces to mixing of `R`.  Finite sums
of simple tensors are dense, and unitary boundedness completes the proof.
The signed-time assertion uses `A_(-n)(w)=A_n(R^(-n)w)^(-1)`.  QED.

### Proposition 5.2 (quantitative retention forces nonescape)

Let `phi in c_0(Gamma)`, let `|b_n(w)|<=B`, and suppose

```text
|int b_n(w)phi(A_n(w))dnu(w)|>=delta>0.               (5.5)
```

Choose a finite `E` such that

```text
sup_(g notin E)|phi(g)|<=delta/(2B).                  (5.6)
```

Then

```text
nu{A_n in E}>=delta/(2B||phi||_infinity).             (5.7)
```

In particular, a fixed positive fraction of the bad row cannot coexist with
the escape hypothesis used to prove mixing.

#### Proof

Split (5.5) over `E` and its complement, use (5.6), and rearrange.  QED.

For the left regular representation `lambda_Gamma` on `l2(Gamma)`, every
coefficient

```text
g |-> <xi,lambda_Gamma(g)eta>                          (5.8)
```

belongs to `c_0(Gamma)`: approximate `xi,eta` by finitely supported vectors.
Thus free-group regular representations provide exceptionally clean escape,
but exactly that escape erases every fixed regular coefficient.

The Bernoulli action of any countable group is a classical standard p.m.p.
`C_0` action.  Consequently a free-group Bernoulli skew product is mixing
under (5.3), but a retained row must occur on a finite-word routing event of
positive mass and violates (5.3).

---

## 6. Fock representations and classical Gaussian realization

Let `rho` be a `C_0` unitary representation of a countable group on a
separable Hilbert space `H`.  For every `d>=1`, the tensor power
`rho^(tensor d)` is `C_0`: this is immediate for simple tensors, whose
coefficients are products of coefficients of `rho`, and follows in general
by density.  Hence the centered full Fock representation

```text
F_0(H)=direct_sum_(d>=1) H^(tensor d)                  (6.1)
```

is `C_0`.  To see this for arbitrary Fock vectors, first truncate the chaos
degree, use `C_0` on the finite sum, and then bound both tails by
Cauchy--Schwarz.  The same statement holds for symmetric and antisymmetric
tensor powers.

There are two distinct interpretations which must not be conflated.

1. The full free Fock space with its vacuum state is a noncommutative
   probability construction.  By itself it is not a classical standard
   probability automorphism and cannot be the final encoder required here.
2. Realifying `rho` and applying the classical Gaussian functor gives a
   standard p.m.p. Gaussian `Gamma`-action.  Its centered Koopman
   representation is the symmetric Fock sum and is `C_0`.  It is therefore a
   legitimate classical fiber, but Theorem 5.1 and Proposition 5.2 apply
   exactly.

Thus regular-to-Fock amplification creates many nonlinear chaoses but no
nondecaying fixed coefficient.  A vacuum component is invariant and carries
only a constant; a centered component lies in a `C_0` chaos and is erased by
cocycle escape.  Orthogonally tagging infinitely many words instead invokes
the same `l2` mass budget as R-318 and R-322.

---

## 7. Independent compact noise: exact Fourier contraction

Let `xi_j` be iid with law `sigma` on a compact metrizable group `K`.  On
`K^Z times K`, define the invertible random-walk skew

```text
R_sigma((xi_j)_j,k)=((xi_(j+1))_j,xi_0 k).             (7.1)
```

It preserves `sigma^Z times m_K`.  For an irreducible representation `pi`,
write

```text
Q_pi=int_K pi(g) dsigma(g).                            (7.2)
```

### Proposition 7.1 (random-walk skew criterion)

The transformation (7.1) is mixing if and only if

```text
spectral_radius(Q_pi)<1                                (7.3)
```

for every nontrivial irreducible `pi`.

#### Proof

For observables depending only on the compact state, the `n`-step
Peter--Weyl coefficient is a matrix coefficient of `Q_pi^n` (up to adjoints
from convention).  Thus (7.3) is necessary.  It is sufficient on state
Peter--Weyl polynomials.  General cylinder functions use finitely many
innovation coordinates at each endpoint; after integrating those endpoint
coordinates, the middle block still contributes `Q_pi^(n-O(1))`.  Condition
(7.3) gives decay.  Peter--Weyl and cylinder density complete the proof.
For negative time the relevant operator is the adjoint Fourier operator and
has the same spectral radius.  QED.

If `spectral_radius(Q_pi)=1`, contraction of `Q_pi` gives a unit vector `v`
and `|lambda|=1` with `Q_pi v=lambda v`.  Equality in the triangle inequality
then forces

```text
pi(g)v=lambda v                                       (7.4)
```

for `sigma`-almost every `g`.  Thus the nondecaying Fourier mode is an exact
one-dimensional channel, not a diffuse nonabelian effect.

Now intersperse a measurable signal `b:W->K` with independent noise and use
increments

```text
a(w,xi)=b(w)xi_0.                                     (7.5)
```

### Proposition 7.2 (strict Fourier contraction survives every signal)

Assume `(W,R)` is mixing and, for every nontrivial irreducible `pi`,

```text
||Q_pi||<=q_pi<1.                                     (7.6)
```

Then the skew product over `R times shift` with increments (7.5) is mixing,
for every measurable signal `b`.  Every `pi`-sector crossing `n` unused
innovation coordinates is bounded in operator norm by `q_pi^n`; endpoint
cylinders change `n` only by `O(1)`.

#### Proof

Condition on the base path and integrate the independent innovations in
chronological order.  In the `pi` sector, every integrated innovation inserts
one factor `Q_pi`, while every signal inserts a unitary matrix `pi(b)`.  Hence
the norm of the middle product is at most `q_pi^(n-O(1))`.  The trivial sector
reduces to the mixing base `R times shift`.  Peter--Weyl and cylinder density
finish the proof.  QED.

If `sigma` is conjugation invariant, Schur's lemma gives

```text
Q_pi=c_pi I.                                          (7.7)
```

Then the pure-noise mixing condition is `|c_pi|<1`, and every interspersed
signal receives the exact attenuation `c_pi^n`.  Haar noise is the extreme
case `c_pi=0` for all nontrivial `pi`.  If `|c_pi|=1`, (7.4) holds on the
whole irreducible space and the noise has a scalar nonmixing Fourier mode.

Thus central nonabelian noise has precisely the same attenuation/eigenchannel
dichotomy as abelian phase noise.

### Example 7.3 (noncentral norm-one orientation recycling)

Strict operator-norm contraction in Proposition 7.2 cannot be replaced by
the pure-noise spectral-radius condition.  In `U(2)`, put

```text
U_1=[0  1],       U_2=[0 -1],
    [1  0]            [1  0],
Q=(U_1+U_2)/2=[0 0].                                  (7.8)
                   [1 0]
```

Then `||Q||=1` but `Q^2=0`, so this representation of the pure random walk
is killed after two steps.  Insert the deterministic signal `B=U_1`.  Since

```text
BQ=[1 0],
   [0 0],                                               (7.9)
```

the interspersed averaged channel has eigenvalue one.  At the level of the
actual noise matrices, both `BU_1` and `BU_2` preserve the line `C e_1`.
Thus the repaired channel is projectively coherent rather than mixing.

This example identifies the only gap between Propositions 7.1 and 7.2:
noncentral norm-one Fourier operators can have transient singular directions
which a signal rotates back into place.  Exact perpetual recycling produces
an invariant projective line (or a measurable projective subbundle) and hence
does not give the desired mixing encoder.  A nonsaturated construction which
recycles orientations only collectively, while retaining no invariant
projective factor, is not ruled out by the present argument.

---

## 8. Negative times, standardness, and circularity audit

1. All cocycle identities were stated for signed integers using (1.2).  From
   any unbounded encoder sequence one may pass to a one-sign subsequence, but
   none of the proofs requires silently replacing pairwise separation by
   positivity of all physical times.
2. Compact groups are assumed metrizable, countable groups are discrete, and
   all Hilbert representations are separable.  Their Haar, Bernoulli, and
   classical Gaussian spaces are standard probability spaces.  Every skew
   product displayed above is invertible modulo null sets.
3. Theorem 5.1 proves mixing solely from base mixing, a `C_0` fiber action,
   and explicit cocycle escape.  Proposition 7.2 proves mixing solely from
   base mixing and strict independent Fourier contraction.  Neither proof
   invokes higher-order mixing of `T`.
4. Proposition 1.1 is only an exact criterion.  It must not be cited as a
   proof of mixing when the coefficient in (1.5) is the original bad row.
5. Theorem 2.1 does not assert that a coefficient of modulus strictly below
   its Cauchy--Schwarz bound has a stabilizer coset.  Example 4.1 explicitly
   falsifies that strengthening.
6. Free Fock probability is noncommutative.  Only its Hilbert representation
   or the classical Gaussian realization can be used in the present p.m.p.
   problem.

---

## 9. Registry verdict

The nonabelian/Fock portfolio divides sharply as follows.

```text
compact coefficient at Cauchy saturation
    -> proper projective stabilizer: rigid homogeneous factor, nonmixing;
    -> invariant line: abelian character and R-318 rectangle gap.

free/regular/Bernoulli/Gaussian/Fock C_0 fiber
    -> cocycle escape proves mixing;
    -> the same escape erases every fixed retained coefficient.

independent compact noise
    -> strict Fourier norm contraction: uniform attenuation;
    -> central norm-one mode: scalar nonmixing channel;
    -> noncentral norm-one mode: possible orientation recycling.
```

The surviving subarchitecture is now precise: a stationarization would need
a nonsaturated finite-dimensional compact matrix coefficient, hidden
projective orientations not concentrated near any stabilizer coset, a base
which is not an extension of the physical time action covered by R-318, and
a proof of mixing not based on `C_0` escape or strict Fourier contraction.  It
must also solve every ordered rectangle (1.4) for one stationary cocycle and
retain a fixed positive fraction of (0.1).  The `SU(2)` stress (4.1) shows that
this residual is algebraically nonempty at one time, but it supplies no
stationary cocycle and no mixing construction.

Status: completed/registered as a rigorous no-go for the saturated compact,
regular/free/Fock, and strict-noise families; no full multiple-mixing proof.
