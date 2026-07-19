# R-790: adaptive binary Riesz means converge before the endpoint diagonal, not after it

## 0. Verdict

Adaptive superincreasing spacers give a genuine new positive statement.
For every **already fixed** unitary `mathcal R` on a separable Hilbert space
and every prescribed sequence of lower bounds, one can choose positive
integers

```text
a_j>4 sum_(i<j)a_i
```

and beyond those lower bounds so that

```text
P_d(mathcal R)
 :=product_(j<d)(I+mathcal R^(a_j))/2
 ->P_inv                                             (0.1)
```

strongly, where `P_inv` is the invariant projection of `mathcal R`.  The
choice may simultaneously handle any fixed countable direct-sum catalogue.
No spectral gap, mixing rate or absolute continuity is required.

For a binary endpoint packet with

```text
C_d=sum_(j<d)a_j,
X_d={sum_(j<d)theta_ja_j:theta_j in {0,1}},         (0.2)
```

the coherent two-endpoint tensor average is exactly

```text
2^(-d)sum_(x in X_d) W^xF tensor W^(C_d-x)G
 =(I tensor W^(C_d))P_d(W tensor W^(-1))(F tensor G). (0.3)
```

Thus (0.1) strongly averages the endpoint tensor to its equal-eigenvalue
part, even with the moving terminal translate retained.

This does **not** prove decay of the R-786/R-789 physical square
barycenter.  The exact relative-square formula is

```text
b_d=P_0 J Delta^* (I tensor W^(C_d))
                 P_d(W tensor W^(-1))(F tensor G), (0.4)
```

termwise after finite polarization.  Here `Delta^*(H tensor K)=HK` is
multiplication on the physical endpoint diagonal, `J` is conditional
expectation to the source, and `P_0` centers.  On a nonatomic space

```text
Delta^*:L2(rho_A) tensor_2 L2(rho_A)->L2(rho_A)    (0.5)
```

is unbounded.  Strong convergence in (0.1) therefore cannot be passed
through (0.4).  Uniform `L_infinity` bounds of the individual factors and
convex Riesz weights do not repair this: an explicit orthonormal phase
catalogue has tensor average tending strongly to zero while every diagonal
average is the same fixed centered function.

There is an exact conditional closure.  If the complete reader family

```text
P_0JDelta^*(I tensor W^(C_d))                      (0.6)
```

has uniformly bounded extensions on a licensed tensor space containing both
the Riesz cyclic family and bounded finite invariant approximants,
then the noninvariant error in (0.4) vanishes.  The same bound is needed on
tails of the possibly infinite invariant tensor: control only on
`(P_d-P_inv)Xi` is insufficient.  The invariant tensor is a sum of
equal-eigenvalue pairs.  After multiplication each finite such pair has
eigenvalue `lambda^2`; conditional expectation intertwines this with the
mixing source, so its centered image is zero.  Uniform invariant-tail
control then passes this identity to the full projection.  Under this
strengthened version of (0.6), therefore, `b_d->0`.

But (0.6) is essentially the missing bounded diagonal/finite-channel or
same-row release from R-781 and R-788--R-789.  A bound at one fixed terminal
translate is not enough; the whole moving family `C_d` must be controlled.
The unitary factor `I tensor W^(C_d)` does not harm tensor convergence, but
after the unbounded diagonal it locks the moving endpoint test and prevents
a fixed-test WOT substitute.

The chronology is legal for a newly constructed post-cluster version of
the R-788/R-789 gate.  There the original
graph sequence, its cluster `Q`, and hence the endpoint relative-square
operator are fixed **before** the auxiliary Cantor packet.  The adaptive
`a_j` are later external Koopman translations.  After a finite depth is
frozen, the same-sequence replica rows may be chosen beyond its finite
offset catalogue exactly as in R-788 Section 1.1.  Ternary powers are needed
for R-784's special midpoint recursion, but not for the R-788 origin
certificate or R-789's algebraic top-channel equivalence.  Thus the new
packet is noncircular.  However, the frozen upstream R-784/R-786 marked
scalar is represented by its literal ternary complement packet.  Nothing
proved here says that decay for a newly chosen adaptive barycenter implies
decay for that original barycenter, or that the hierarchy may be rebuilt
after its cluster is known.  A packet-replacement/origin bridge is therefore
still required for the global application.  The choice is also spectral
and depends on the already fixed `W`; it is not one universal arithmetic
sequence for all possible endpoint systems.

The sharpened sufficient gate is
`G_adaptive-Riesz-diagonal-transfer`: license the adaptive packet as a
replacement for the literal upstream packet and prove the full uniform
diagonal-reader estimate (0.6), or release the same tensor before
multiplication to a proper face.  This gate is open.  No universal
multiple-mixing theorem and no graph-origin counterexample is claimed.

---

## 1. Adaptive strong binary Riesz averaging

### Lemma 1.1 (arbitrarily sparse Riesz mean ergodic sequence)

Let `mathcal R` be a unitary operator on a separable Hilbert space `K`, let
`P_inv` be the projection onto `Fix(mathcal R)`, and let `(L_j)` be arbitrary
positive lower bounds.  There are positive integers `a_j` satisfying

```text
a_j>max(L_j,4 sum_(i<j)a_i)                         (1.1)
```

such that (0.1) holds strongly.

The same sequence works for a fixed countable family of unitary
representations by applying the construction to their Hilbert direct sum.

#### Proof

Work first on `K_0=Fix(mathcal R)^perp`.  Choose one finite measure `tau`
representing the maximal spectral type of `mathcal R|K_0`.  It has no atom
at `1`.  Put

```text
p_0(z)=1,
p_d(z)=product_(j<d)(1+z^(a_j))/2.                 (1.2)
```

Suppose `a_0,...,a_(d-1)` have been chosen and set

```text
dnu_d=|p_d|^2 dtau.                                 (1.3)
```

Again `nu_d({1})=0`.  For every starting point `N`, dominated convergence
applied to a long consecutive block gives

```text
lim_(M->infinity) 1/M sum_(n=N+1)^(N+M)
 int |(1+z^n)/2|^2 dnu_d(z)
 =1/2 nu_d(T).                                     (1.4)
```

Indeed

```text
|(1+z^n)/2|^2=(1+Re z^n)/2,                       (1.5)
```

and the block average of `z^n` tends to zero for every `z!=1`.  Take `N`
larger than the right side of (1.1).  Some `n` in a sufficiently long block
then satisfies

```text
int |p_d(z)|^2 |(1+z^n)/2|^2dtau(z)
 <=3/4 int|p_d(z)|^2dtau(z).                       (1.6)
```

Choose that `n` as `a_d`.  Iteration makes `int|p_d|^2dtau` decay
geometrically.  Since `|p_(d+1)(z)|<=|p_d(z)|`, the pointwise limiting
modulus is zero `tau`-almost everywhere.  Every vector spectral measure on
`K_0` is absolutely continuous with respect to `tau`, so dominated
convergence gives

```text
p_d(mathcal R)v->0                 for every v in K_0. (1.7)
```

On `Fix(mathcal R)`, every factor is the identity.  This proves (0.1).
For a countable family take a finite maximal spectral control measure for
the direct-sum representation.  `QED`

The construction can impose any finite graph-avoidance thresholds at stage
`d` by adding them to `L_d`.  It is spectral and adaptive, not universal in
the unknown representation.

### 1.1 Superincreasing endpoint separation

Condition (1.1) implies uniqueness of all binary subset sums.  If two finite
addresses first differ when read from the newest differing digit `j`, then

```text
|x_d(omega)-x_d(eta)|
 >=a_j-sum_(i<j)a_i>3 sum_(i<j)a_i.                (1.8)
```

For two independently sampled infinite addresses, their newest differing
digit tends to infinity almost surely, so their two start times separate.
At one leaf the endpoint gap is

```text
C_d-2x_d=sum_(j<d)(1-2theta_j)a_j.                 (1.9)
```

Its newest coefficient is `+1` or `-1`; (1.1) gives

```text
|C_d-2x_d|>=a_(d-1)-sum_(j<d-1)a_j ->infinity     (1.10)
```

uniformly over paths.  For two addresses `theta,eta`, a cross endpoint gap
has coefficients

```text
x_d(theta)-(C_d-x_d(eta))
 =sum_(j<d)(theta_j+eta_j-1)a_j.                  (1.11)
```

Its newest nonzero coefficient again dominates all older digits.  Under
independent fair addresses, equal digits occur infinitely often almost
surely, so (1.11) also escapes.  At finite depth the exact exceptional
pairs are the diagonal pairs for `x_d(theta)-x_d(eta)` and the complementary
pairs for (1.11); each class has pair probability `2^(-d)`.  More generally,
for every fixed `L`, the pairs for which either gap has absolute value at
most `L` have probability `O_L(2^(-d))`: above the last scale whose dominance
margin is at most `L`, every later digit must respectively agree or be
complementary.  Repeated physical labels in those exceptional monomials are
grouped, as required by R-788.  Hence adaptive spacers give precisely the
almost-sure/in-probability signed endpoint separation used by the Cantor
compiler; they do not assert pointwise separation for every address pair.

---

## 2. Exact endpoint tensor formula

Retain the R-787 relative-square notation.  Thus `rho` is the square of the
conditional joining over the source, `A` is the paired remote variable,
`rho_A` its marginal, `W` the diagonal remote action on

```text
H=L2(A,rho_A),                                      (2.1)
```

and

```text
F=f tensor conjugate(f),
G=g tensor conjugate(g)                            (2.2)
```

for one polarized elementary square.  Let

```text
mathcal R=W tensor W^(-1)        on H tensor_2 H.  (2.3)
```

For `x in X_d`, direct multiplication of the two tensor operators gives

```text
W^xF tensor W^(C_d-x)G
 =(I tensor W^(C_d))mathcal R^x(F tensor G).        (2.4)
```

The subset-sum generating identity is

```text
2^(-d)sum_(x in X_d)mathcal R^x
 =product_(j<d)(I+mathcal R^(a_j))/2.              (2.5)
```

Equations (2.4)--(2.5) prove (0.3).  They hold for arbitrary signed unitary
spectra and require no mixing assumption.

The moving terminal factor does not spoil the tensor estimate:

```text
||(I tensor W^(C_d))(P_d-P_inv)Xi||_2
 =||(P_d-P_inv)Xi||_2 ->0.                         (2.6)
```

Thus it is inaccurate to blame `W^(C_d)` before the physical reader.  Its
role becomes binding only because the reader after it is not known to be
uniformly continuous in tensor norm.

---

## 3. The physical square and the unbounded diagonal

Let

```text
Delta^*(H_1 tensor H_2)=H_1H_2                    (3.1)
```

on bounded algebraic tensors in `H tensor H`.  Let

```text
(JH)(z)=E_rho[H(A)|z]                              (3.2)
```

and let `P_0` subtract the source mean.  The relative-square identity from
R-787 gives

```text
P_0JDelta^*[W^xF tensor W^(C_d-x)G]
 =S(Q[(U^xf)(U^(C_d-x)g)]).                       (3.3)
```

Averaging (3.3) and using (2.4)--(2.5) proves (0.4).  A bounded
finite-projective payload gives a fixed finite polarized sum of such
formulas.

On every nonatomic probability space, `Delta^*` has no bounded extension
from the Hilbert tensor product.  A particularly sharp centered stress uses
one bounded orthonormal unimodular family `(p_s)` and one fixed centered
unimodular `h`.  Put

```text
z_s=p_s tensor conjugate(p_s)h,
Z_N=N^(-1)sum_(s<=N)z_s.                           (3.4)
```

The tensors `z_s` are orthonormal because their first slots are, and hence

```text
||Z_N||_(H tensor_2 H)=N^(-1/2)->0.                (3.5)
```

Every factor is bounded by one and the coefficients in (3.4) are positive
with total mass one.  Nevertheless

```text
Delta^*Z_N=N^(-1)sum_s p_s conjugate(p_s)h=h.       (3.6)
```

With `J=I`, centering leaves the same nonzero `h`.  Thus

```text
strong tensor convergence + convex weights
+ uniformly bounded individual factors
 -> centered diagonal convergence;                 FALSE. (3.7)
```

The catalogue (3.4) is not asserted to be the orbit of one fixed endpoint
payload under one adaptive Riesz product.  It is an exact continuity
firewall: any use of (0.1) must prove an origin-specific estimate stronger
than Hilbert tensor convergence.  R-785 supplies compatible finite-depth
literal graph stresses, while R-786/R-789 identify the cofinal fixed-data
version as the still-open top square.

### 3.1 The moving terminal reader

Even if one fixed operator `P_0JDelta^*` happened to be bounded on a chosen
finite subspace, the actual error is read by

```text
L_d=P_0JDelta^*(I tensor W^(C_d)).                 (3.8)
```

For each polarized payload `Xi`, choose finite sums `Z_N` of bounded simple
equal-eigenvalue tensors with `Z_N->P_inv Xi`; Section 4 justifies that such
approximants exist.  Let `D_Xi` be the closed span of the cyclic tensors
`{mathcal R^nXi:n in Z}` together with all the `Z_N`.  The enlargement by
`Z_N` is essential: the invariant intersection of the cyclic space alone
can be only `span{P_inv Xi}` and need not contain physical finite-eigen
approximants.  A clean sufficient estimate is that every `L_d`, initially
defined on its bounded algebraic domain, extends to `D_Xi` and

```text
sup_d ||L_d:D_Xi->L2_0(mu)|| <=K.                  (3.9)
```

It implies the required error estimate

```text
||L_d(P_d-P_inv)Xi||_2
 <=K||(P_d-P_inv)Xi||_2 ->0.                       (3.10)
```

It also controls the chosen invariant tails uniformly.  This second use must not be
omitted: (3.10) alone says nothing about applying the unbounded reader to
an infinite equal-eigenvalue expansion of `P_inv Xi`.  A weaker sufficient
premise for this one vector takes (3.10) directly and combines it with the
chosen finite invariant simple tensors `Z_N->P_inv Xi` satisfying

```text
lim_(N->infinity) sup_d ||L_d(P_inv Xi-Z_N)||_2=0. (3.11)
```

Pointwise boundedness for each fixed `d`, or WOT convergence on every fixed
tensor, gives neither (3.9) nor (3.11).  The terminal shift can move
concentration back onto the physical diagonal, just as the locked slope
moves both tests in R-784--R-786.

---

## 4. Conditional closure after a licensed diagonal bound

The invariant projection in (0.1) has a simple exact spectral form.

### Lemma 4.1 (equal-eigenvalue invariant sector)

For a unitary `W` on a separable Hilbert space,

```text
Fix(W tensor W^(-1))
 =direct_sum_(lambda in sigma_p(W))
    E_lambda(W) tensor_2 E_lambda(W).              (4.1)
```

The sum ranges over the countable point spectrum.  In particular, the
continuous spectral part contributes no invariant Hilbert tensor.

**Proof.**  In a spectral representation, `W tensor W^(-1)` multiplies by
`z conjugate(w)`.  Its invariant set is the diagonal `z=w`.  A product
spectral measure charges that diagonal only at common atoms.  Decomposing
by those atoms gives (4.1).  Equivalently, invariant Hilbert tensors are
Hilbert--Schmidt intertwiners of `W`, and a decomposable Hilbert--Schmidt
operator on a nonatomic spectral band is zero.  `QED`

Suppose now that `W` and the source operator `V` are Koopman operators, `V`
is mixing, `JW=VJ`, and the moving readers have the bounded extensions
(3.9) (or, for the fixed payload, (3.10)--(3.11)).  If

```text
u in E_lambda(W),          v in E_lambda(W),        (4.2)
```

then

```text
(I tensor W^(C_d))(u tensor v)=lambda^(C_d)u tensor v,
W(uv)=lambda^2uv.                                  (4.3)
```

Bounded vectors are dense in every Koopman eigenspace: truncate an
eigenfunction `u` by the invariant sets `{|u|<=N}`.  Thus it suffices first
to take bounded `u,v`, for which `uv` and the physical reader are defined.
Then `J(uv)` is a source eigenfunction of eigenvalue `lambda^2`.
Mixing has no nonconstant eigenfunctions.  If `lambda^2!=1`, then
`J(uv)=0`; if `lambda^2=1`, its image is constant and `P_0` kills it.  Thus

```text
P_0JDelta^*(I tensor W^(C_d))P_inv Xi=0            (4.4)
```

for every `d`, first on finite bounded eigen-tensor sums.  Approximate the
full invariant projection by such sums and use (3.9), or the explicit tail
condition (3.11), uniformly in `d` to obtain (4.4) as stated.  Without this
tail step, (4.4) would be an unjustified passage through `Delta^*`.

Combining (2.6), either (3.9) (which gives (3.10)--(3.11)) or the direct
pair (3.10)--(3.11), and (4.4) proves the conditional implication

```text
adaptive Riesz strong convergence
+ uniform moving diagonal-reader bound
+ mixing source intertwining
 -> ||b_d||_2->0.                                  (4.5)
```

This is a complete sufficient lemma.  Its middle premise is not registered
for the actual graph-origin top channel.

---

## 5. Quantifier and chronology audit

Lemma 1.1 selects `a_d` using the measure

```text
dnu_d=|p_d|^2dtau,                                  (5.1)
```

where `tau` is a maximal spectral control measure of the **completed**
endpoint relative-square unitary.  For a generalized post-cluster
R-788/R-789 packet the legal order is

```text
original separated graph sequence clustered to Q
 -> rho_A and W fixed
 -> spectral type tau fixed
 -> auxiliary spacers a_d selected
 -> finite endpoint packet frozen at depth d
 -> same-sequence graph replica rows selected past all its offsets. (5.2)
```

The first arrow is completed before the auxiliary packet is introduced:
R-788 Section 1 fixes the graph sequence and `Q`, while Section 1.1 permits
the nested graph rows to be chosen after each finite leaf catalogue, with
an avoidance margin larger than its largest endpoint offset.  Consequently
the later `a_d` do not feed back into `Q`, and (5.2) is not circular.  A
diagonal choice over `d` retains the one-original-sequence origin tag.

The literal powers `3^j` support the additional complement/midpoint
recursion of R-784.  Replacing them forfeits that exact recursion.  But the
R-789 normal-form equivalence uses only a finite endpoint set, its uniform
average, the full-top projection, and the same-sequence spatialization;
R-788's arithmetic input is exactly the vanishing exceptional-pair property
proved in Section 1.1 above.  Thus the adaptive packet is a legal new packet
for the R-789 normal form, not a modification of the already clustered bad
graph sequence.

This does not yet connect the new barycenter to the one inherited from the
R-784/R-786 complement recursion.  That inherited scalar uses literal
ternary word sets, midpoint gauges, and upstream matching weights.  Decay
of an arbitrary newly constructed average does not imply decay of that
specific average.  One must prove either that the global contradiction was
free to choose this auxiliary packet after `Q`, or a packet-replacement
lemma transferring persistence from the literal ternary barycenter to an
adaptive post-cluster barycenter.  Neither statement is supplied by the
abstract Riesz lemma.

Nor does superincrease alone imply (0.1).  Arithmetic sparsity guarantees
endpoint separation, while spectral averaging depends on how `a_d` meets
the actual spectral measure.  Even a single eigenvalue survives whenever
`lambda^(a_d)=1` for every `d`; for example `lambda=-1` survives an all-even
superincreasing sequence.  Lemma 1.1 avoids such sectors precisely by
adapting to `tau`.

Thus R-790 does not prove a universal spacer rule independent of `W`.
It proves that a post-cluster packet can be selected without circularity,
but not that this packet is the compiler packet needed upstream.  This
conclusion must not be transplanted
into an earlier construction in which the operator itself depends on the
same spacers, nor combined silently with R-784's lost ternary recursion.

---

## 6. Final ledger and sharpened gate

```text
fixed separable endpoint unitary
 -> arbitrarily superincreasing adaptive Riesz means
    converge strongly to P_inv;                              PROVED

one fixed countable direct-sum catalogue
 -> one common adaptive spacer sequence;                     PROVED

superincrease
 -> endpoint gaps separate outside pair mass O_L(2^(-d));    PROVED

binary subset-sum average
 -> tensor identity (0.3);                                   PROVED

moving terminal W^(C_d)
 -> destroys tensor strong convergence;                      FALSE
                                  it is unitary before reader

tensor strong convergence
 -> physical centered-square convergence;                    FALSE
                                  unbounded diagonal

uniform enlarged-space moving reader estimate (3.9)
+ source mixing
 -> invariant part killed and b_d->0;                        PROVED

error-only estimate (3.10)
 -> invariant part killed;                                   FALSE
                                  invariant tails also need (3.11)

fixed bounded factors + convex weights
 -> diagonal-reader estimate;                                FALSE
                                  phase catalogue (3.4)

adaptive choice after completed rho_A
 -> legal newly constructed post-cluster packet;              PROVED

new adaptive packet
 -> replaces literal R-784/R-786 ternary barycenter;           OPEN

adaptive replacement of 3^j
 -> retains R-784 exact midpoint recursion;                   FALSE
                                  generalized R-789 algebra does not need it

arithmetic superincrease alone
 -> spectral Riesz convergence;                              FALSE

actual cofinal graph top channel
 -> G_adaptive-Riesz-diagonal-transfer;                       OPEN.
```

### `G_adaptive-Riesz-diagonal-transfer`

For the fixed R-789 full-top channel, first prove that the post-cluster
adaptive packet is an admissible replacement for the literal ternary
R-784/R-786 barycenter (or show directly that the upstream construction was
free to choose it).  After that origin bridge, either:

1. choose the adaptive spacers of Lemma 1.1 in the licensed order (5.2),
   and prove the enlarged-space uniform moving reader estimate (3.9), including
   the invariant-tail consequence (3.11), for every finite polarized term;
   or
2. before applying `Delta^*`, use the same-row multiplicative graph origin
   to release the complete reader problem, including both the noninvariant
   Riesz error and the invariant-tail passage, to a proper face, collision,
   compact/common-root, reader-last/Bessel or typed mirror endpoint.

The adaptive spectral average supplies the strong tensor input but neither
the upstream packet-replacement bridge nor the last physical transfer.
Once packet origin is licensed, the exact analytic obstruction is the
physical diagonal with its moving terminal slot, not failure of the
abstract Riesz mean ergodic construction.

## Frozen inputs

```text
r789_same_sequence_full_top_equivalence_audit.md
r788_strict_cofinal_two_leaf_product_gate.md
r785_finite_depth_graph_cycle_infinite_consistency_firewall.md
```
