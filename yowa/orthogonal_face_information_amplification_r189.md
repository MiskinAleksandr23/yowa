# R-189: exact information amplification in an orthogonal-face tower

## 0. Result

There is a quantitative obstruction to making the finite soft towers of
R-187 uniformly perturbative.  In any all-depth tower with the same exact
proper-slab, face-channel, and independent pair-face identities, the
chi-square norm of the successive relative density kernels satisfies

```text
chi_(d+1) >= 3 chi_d,             chi_1=rho^2,         (0.1)
```

and the relative entropy satisfies

```text
I_(d+1) >= 2 I_d.                                    (0.2)
```

Thus a fixed nonzero `rho` forces

```text
chi_d >= 3^(d-1)rho^2,
I_d >= 2^(d-1)I_1.                                   (0.3)
```

The first inequality is an exact orthogonal decomposition, not merely a
data-processing estimate.  It proves that no construction with a uniform
`L^2` bound on the relative kernels can produce a fixed-`rho` inverse
limit.  Any possible all-depth soft tower must leave every uniformly
chi-square-bounded neighborhood of the preceding three-slab product laws.

These estimates do not force `rho=0`: the ambient entropy grows on the
larger scale `3^d`.  They therefore delimit, but do not complete, either
the compactness route or the sought contradiction.

---

## 1. Exact tower hypotheses

Let `eta_0` be the fair law on one sign and, for `d>=1`, let `eta_d` be a
law on `{+-1}^([3]^d)`.  Regard `eta_d` as a law on three innermost slabs,
each with law `eta_(d-1)`.  Assume every proper slab family has the product
law.  Relative to the three-slab product put

```text
D_d={d eta_d over d eta_(d-1)^3}=1+k_d,
k_d in H_(d-1)^(tensor3),
H_j=L^2_0(eta_j).                                     (1.1)
```

The formula remains meaningful if some later law has zero atoms: restrict
to the support of `eta_(d-1)^3`.  The prescribed slab marginals make
`eta_d` absolutely continuous there, and all spaces are finite.

Suppose the three complete outer faces of `eta_d` have common law
`eta_(d-1)` and every pair is independent.  Their centered pullbacks

```text
J_(d,a):H_(d-1)->H_d,             a=0,1,2,            (1.2)
```

are isometries with mutually orthogonal ranges

```text
V_(d,a)=J_(d,a)H_(d-1).                               (1.3)
```

Finally assume the full face-channel identities in every innermost target
role.  Equivalently, for every `a` and every tensor leg `ell`, the
orthogonal projection of `k_(d+1)` onto tensors whose `ell`-th factor lies
in `V_(d,a)` is

```text
e_(d,a)=(J_(d,a) tensor J_(d,a) tensor J_(d,a))k_d.  (1.4)
```

For the symmetric R-187 package it is enough to impose one target-role
cochannel identity: the `S_3` symmetry permuting the three innermost slabs
gives the other two.  Conversely, (1.4) is just the matrix-coefficient
form of those identities.  Indeed, for centered `f,g,h`,

```text
<k_(d+1),J_(d,a)f tensor g tensor h>
 =<k_d,f tensor J_(d,a)^*g tensor J_(d,a)^*h>.        (1.5)
```

No graph-origin or positivity assertion beyond the displayed finite laws
is used below.

---

## 2. Orthogonal density decomposition

Put

```text
V_d=V_(d,0) direct_sum V_(d,1) direct_sum V_(d,2),
K_d=H_d minus V_d.                                    (2.1)
```

### Proposition 2.1

Under the hypotheses of Section 1 there is a unique
`G_(d+1) in K_d^(tensor3)` such that

```text
k_(d+1)=sum_(a=0)^2 e_(d,a)+G_(d+1).                 (2.2)
```

Consequently, writing `chi_d=||k_d||_2^2`,

```text
chi_(d+1)=3chi_d+||G_(d+1)||_2^2 >=3chi_d.           (2.3)
```

#### Proof

Decompose `H_d^(tensor3)` using the mutually orthogonal factors

```text
H_d=V_(d,0) direct_sum V_(d,1) direct_sum
    V_(d,2) direct_sum K_d.                           (2.4)
```

Fix `a`.  Equation (1.4), in each of the three tensor legs, says that the
sum of every sector having a `V_(d,a)` factor is exactly `e_(d,a)`.
Since `e_(d,a)` lies in `V_(d,a)^(tensor3)`, all other such sectors vanish.
Doing this for `a=0,1,2` leaves only the sector `K_d^(tensor3)`, proving
(2.2).

Each `J_(d,a)^(tensor3)` is an isometry.  The three vectors `e_(d,a)`
are mutually orthogonal, and each is orthogonal to `G_(d+1)`.  Taking
squared norms in (2.2) gives (2.3).  QED.

For the base parity law

```text
{d eta_1 over d eta_0^3}=1+rho x_0x_1x_2,            (2.5)
```

one has `chi_1=rho^2`.  Iterating (2.3) therefore gives

```text
chi_d>=3^(d-1)rho^2.                                  (2.6)
```

In particular, if all depths exist at one fixed `rho!=0`, the relative
density kernels cannot be uniformly bounded in `L^2`.  A compactness
argument based on a depth-independent chi-square perturbative ball, or on
a uniformly bounded Hoeffding right inverse together with uniformly small
`L^2` defects, cannot close R-187.

### 2.1 The pair-face correction forces eventual squaring

Pair-face independence gives a nonlinear strengthening once `chi_d` is
large.  Fix two outer faces `a,b` and let `c` be the remaining face.  Under
the three-slab reference law, write `k_a,k_b,k_c` for the three embedded
copies of `k_d`.  Projecting (2.2) to the complete `(a,b)` face arrays and
comparing with their required product density gives

```text
Q_(ab)^(tensor3)G_(d+1)=k_ak_b-L_(ab),
L_(ab)=E(k_c | complete face arrays a,b).             (2.7)
```

Here `Q_(ab)^(tensor3)` is an orthogonal conditional-expectation
projection, hence a contraction.  The two face arrays `a,b` are independent
under the reference law, so

```text
||k_ak_b||_2=||k_a||_2||k_b||_2=chi_d.               (2.8)
```

On the other hand conditional expectation is contractive and
`||k_c||_2=sqrt(chi_d)`, whence

```text
||L_(ab)||_2<=sqrt(chi_d).                            (2.9)
```

Equations (2.7)--(2.9) imply

```text
||G_(d+1)||_2 >=(chi_d-sqrt(chi_d))_+,
chi_(d+1)>=3chi_d+(chi_d-sqrt(chi_d))_+^2.           (2.10)
```

Since (2.6) eventually makes `chi_d>4`, (2.10) then gives

```text
chi_(d+1)>=chi_d^2/4.                                (2.11)
```

Thus for every fixed nonzero `rho`, after a finite initial depth there are
constants `d_0` and `c_rho>0` such that

```text
log chi_d >=c_rho 2^(d-d_0).                         (2.12)
```

This eventual squaring is sharp in its depth exponent for the abstract
package.  In the hard tensor-parity tower,

```text
1+chi_d=2^(2^(d-1)),                                 (2.13)
```

so `1+chi_(d+1)=(1+chi_d)^2`.  Consequently no argument using only this
chi-square recurrence can produce growth on a scale faster than the hard
all-depth stress model.

---

## 3. Relative-entropy amplification

Define

```text
I_d=D(eta_d || eta_(d-1)^3),
H_d=Shannon entropy of eta_d.                         (3.1)
```

The three slab marginals give the exact identity

```text
I_d=3H_(d-1)-H_d.                                    (3.2)
```

### Proposition 3.1

Pairwise independence of the three complete outer faces implies

```text
I_(d+1)>=2I_d.                                       (3.3)
```

#### Proof

Project both `eta_(d+1)` and its reference law `eta_d^3` onto any two
complete outer-face arrays.  Under `eta_(d+1)` the projected law is
`eta_d tensor eta_d`.  In each reference slab the corresponding two faces
are independent, and the slabs themselves are independent, so the
projected reference law is

```text
eta_(d-1)^3 tensor eta_(d-1)^3.                      (3.4)
```

Relative entropy decreases under a measurable projection.  Hence

```text
I_(d+1)
 >=D(eta_d tensor eta_d ||
      eta_(d-1)^3 tensor eta_(d-1)^3)
 =2I_d.                                               (3.5)
```

QED.

For the base law,

```text
I_1=((1+rho)/2)log(1+rho)
   +((1-rho)/2)log(1-rho).                            (3.6)
```

Thus (3.3) yields `I_d>=2^(d-1)I_1`.  Iterating (3.2) also gives

```text
H_d=3^d log 2-sum_(j=1)^d 3^(d-j)I_j,                (3.7)
```

and consequently

```text
H_d<=3^d(log 2-I_1)+2^d I_1.                         (3.8)
```

This is compatible with nonnegative entropy for every `|rho|<1`; the
information forced by the independent faces grows like `2^d`, while the
number of binary cells grows like `3^d`.  Thus entropy amplification alone
does not force `rho=0`.

### 3.1 Soft conditional noise cannot disappear

The full forward face-channel identity gives one further
softness-sensitive monotonicity.  Define

```text
s_d=H_d-2H_(d-1).                                    (3.9)
```

Because any two innermost slabs are independent, `s_d` is exactly the
conditional entropy of one target slab given the other two.  Fix a
complete outer face `a` inside that target slab.  The forward channel
identity says that its conditional law given the two *entire* remote slabs
depends only on the corresponding two remote faces and is the preceding
level conditional kernel.  Hence

```text
H(target face a | two full remote slabs)=s_d.        (3.10)
```

The target face is a function of the full target slab, so

```text
s_(d+1)>=s_d.                                        (3.11)
```

On the other hand `I_d=H_(d-1)-s_d`, and (3.3) is equivalent to

```text
s_(d+1)<=3s_d.                                       (3.12)
```

At the base,

```text
s_1=log 2-I_1
   =h_2((1+rho)/2)>0                 (|rho|<1).       (3.13)
```

Thus a soft tower cannot converge to the deterministic hard completion in
the strong sense of losing all target-given-remote conditional entropy:
at least the base parity-noise entropy survives at every depth.  This still
does not yield an extensive lower bound.  The same conditional noise may
be shared across an entire growing face, so (3.11) supplies only one
depth-independent amount rather than one independent copy per cell.  The
hidden-addition stress realizes precisely this kind of shared-state
storage.

---

## 4. Exact frontier

### 4.1 Hellinger amplification against the iid cell law

There is a stronger, bounded divergence which does not depend on small
reference atoms.  Let `nu_d` be the fair iid law on the `3^d` individual
binary cells and put

```text
B_d=B(eta_d,nu_d)=sum_x sqrt(eta_d(x)nu_d(x)).        (4.1)
```

Project level `d+1` to any two complete parallel outer faces.  Their law
under `eta_(d+1)` is `eta_d tensor eta_d`, while under `nu_(d+1)` it is
`nu_d tensor nu_d`.  Hellinger affinity can only increase under a
measurable projection and is multiplicative on products.  Therefore

```text
B_(d+1)<=B_d^2.                                      (4.2)
```

At the base level,

```text
B_1={sqrt(1+rho)+sqrt(1-rho) over 2}<1               (4.3)
```

for every `rho!=0`.  Hence

```text
B_d<=B_1^(2^(d-1)).                                  (4.4)
```

In particular the total-variation distance satisfies

```text
||eta_d-nu_d||_TV >=1-B_d ->1.                       (4.5)
```

Indeed `sum_x min(eta_d(x),nu_d(x))<=B_d`.  If `E_d` is
the likelihood-ratio test `{eta_d>=nu_d}`, then

```text
eta_d(E_d^c)+nu_d(E_d)=1-||eta_d-nu_d||_TV<=B_d.     (4.6)
```

Thus an all-depth soft tower has classifiers with both errors tending to
zero doubly exponentially in depth.

If the tower is projectively consistent along a chosen nested face chain,
Kolmogorov extension gives inverse-limit measures `eta_infinity` and
`nu_infinity`.  Their finite-level affinities tend to zero, so the two
inverse-limit measures are mutually singular.  Equivalently, the
likelihood-ratio martingale supplies an asymptotic classifier.  This is a
classifier in the inverse-limit array.  It is not, without an additional
descent argument, a fixed finite-coordinate observable or a nontrivial
factor of the original one-generator system.

There is also a completely explicit decoder of one distinguished cell.
Let

```text
S=X_(0,...,0),
Y_j=X_(0,...,0,1,0,...,0)X_(0,...,0,2,0,...,0),     (4.7)
```

where the nonzero entry is in coordinate direction `j`.  The axis-line law
gives `E(SY_j)=rho`.  For `j!=k`, the two predictors lie in one coordinate
square.  The crossed row/column moment required by the full face-channel
identity is

```text
E(Y_jY_k)=rho^2.                                     (4.8)
```

Consequently the residuals `Y_j-rho S` are pairwise orthogonal and

```text
|| (1/d)sum_(j=1)^d Y_j-rho S ||_2^2
 ={1-rho^2 over d}.                                  (4.9)
```

For the genuine additive labeling (5.1), (4.9) becomes the literal orbit
identity

```text
|| (1/d)sum_(j=1)^d
      (G o T^(B_j))(G o T^(2B_j))-rho G ||_2^2
 ={1-rho^2 over d}.                                  (4.10)
```

at every exact finite chart.  Thus an all-depth chart would recover the
present sign from an average of increasingly remote quadratic
observables.  This is stronger and more concrete than abstract
singularity, but every summand has a moving internal gap `B_j`; it is not a
translate of one fixed observable to which twofold mixing applies.

The precise tail consequence is the following.

**Lemma 4.1 (quadratic decoder localizes in Pinsker).**  Put

```text
P=sigma(G),
F_G=join_(n in Z) U^n P,
F_N^+=join_(n>=N) U^n P,
F_infinity^+=intersection_N F_N^+.                    (4.10a)
```

Suppose `0<B_1<B_2<...`, `B_j->infinity`, and

```text
A_d=(1/d)sum_(j<=d)U^(B_j)G U^(2B_j)G,
limsup_d ||A_d-rho G||_2 <= epsilon,   rho!=0.         (4.10b)
```

Then

```text
||G-E(G|F_infinity^+)||_2 <= epsilon/|rho|.            (4.10c)
```

In particular, the exact limit in (4.10) puts `G` in
`F_infinity^+`.  Since this tail is `U`-invariant, it then contains every
translate of `G`, and hence

```text
F_infinity^+=F_G.                                     (4.10d)
```

**Proof.**  Fix `J`.  Deleting the first `J-1` summands and renormalizing
does not change the limit or the limsup error.  Every remaining summand is
`F_(B_J)^+`-measurable.  Closedness of `L2(F_(B_J)^+)` therefore gives

```text
dist_(L2)(rho G,L2(F_(B_J)^+))<=epsilon.               (4.10e)
```

Let `J->infinity` and use reverse-martingale convergence of the conditional
expectations onto the decreasing algebras `F_(B_J)^+`.  This gives
`dist(rho G,L2(F_infinity^+))<=epsilon`, which is (4.10c).  When
`epsilon=0`, invariance of the intersection under both `U` and `U^(-1)`
gives (4.10d).  QED.

For a finite generator of its own factor, Rokhlin--Sinai identifies
`F_infinity^+` with the Pinsker algebra (up to the harmless choice of time
orientation).  Thus the decoder recovers exactly Pinsker localization; after
passing to the zero-entropy bad factor it gives no contradiction.  It does
force maximal nonuniform process dependence: if `G` is a fair sign and the
limit is exact, then, for

```text
alpha_G(N)=sup{|mu(A intersection B)-mu(A)mu(B)|:
 A in sigma(G), B in F_N^+},                           (4.10f)
```

one has `alpha_G(N)=1/4` for every `N`.  This is compatible with ordinary
mixing because the optimizing remote event depends on `N`.

There is a useful operator form of the exact remaining obstruction.  In
the Hilbert tensor product put

```text
Z_d=(1/d)sum_(j=1)^d
       U^(B_j)G tensor U^(2B_j)G
    =(1/d)sum_j (U tensor U^2)^(B_j)(G tensor G).     (4.11)
```

The product transformation `T tensor T^2` is mixing.  For any distinct
integers `B_j`, the usual Blum--Hanson norm computation gives

```text
||Z_d||_(L2 tensor L2)->0.                            (4.12)
```

Indeed, after choosing `K` so that the matrix coefficient of
`G tensor G` is small outside `[-K,K]`, distinctness leaves only
`O(Kd)` pairs with a difference in that interval.  However the diagonal
multiplication rule

```text
M(f tensor g)=fg                                     (4.13)
```

sends (4.11) to the left side of (4.10), which converges to `rho G!=0`.
Thus a closing argument would follow from closability of diagonal
multiplication on this orbit-generated tensor sector, but (4.11)--(4.13)
exhibit exactly its failure.  Multiplication is not a bounded, or generally
closable, map from the Hilbert tensor product to `L2`; imposing such a
property would be an additional theorem-strength regularity assumption.

The failure of closability is already exact on uniformly bounded finite
tensor sums.  Let `A_1,...,A_n` be an equal-measure partition and put

```text
z_n=sum_(i=1)^n 1_(A_i) tensor 1_(A_i).                (4.14)
```

Then `0<=z_n<=1`, `||z_n||_(L2(mu^2))=n^(-1/2)`, while

```text
M z_n=sum_i 1_(A_i)=1.                                (4.15)
```

Thus even a uniform `L-infinity` bound does not make diagonal restriction
closable.

There is also a genuine mixing zero-entropy stress for all the decoder
geometry except the decisive orbit identities.  Take a mixing rank-one
zero-entropy automorphism and a fair binary finite generator `G`.  Its
remote future tail is the whole algebra.  On the nonatomic space choose iid
fair signs `R_j`, iid signs `Z_j` with `E Z_j=rho`, and make these families
independent of each other and of `G`.  Set

```text
a_j=R_j,       b_j=R_j G Z_j,       Y_j=a_jb_j=GZ_j.  (4.16)
```

All these functions belong to every remote future algebra, and

```text
E(GY_j)=rho,
E(Y_jY_k)=rho^2 (j!=k),
||(1/d)sum_jY_j-rho G||_2^2=(1-rho^2)/d.              (4.17)
```

Moreover

```text
||(1/d)sum_j a_j tensor b_j||_(L2(mu^2))^2=1/d,       (4.18)
```

whereas diagonal multiplication sends this average to the left side of
(4.17), converging to `rho G`.  Hence mixing, zero entropy, tail
measurability, pairwise orthogonality, boundedness, and tensor convergence
all coexist.  What this stress does not realize is

```text
a_j=U^(B_j)G,       b_j=U^(2B_j)G;                    (4.19)
```

that fixed-orbit constraint is precisely the surviving higher-correlation
content.

### 4.2 Why the classifier is not yet an order reduction

The estimates prove a necessary unbounded information degeneration for
any positive answer to the all-depth soft-tower compactness question:

* no fixed nonzero `rho` tower can have `sup_d ||k_d||_2<infinity`;
* no proof of a uniform R-187 radius can keep every new law in one
  depth-independent chi-square neighborhood of its slab product;
* pair-face independence itself consumes at least `2I_d` units of relative
  entropy at the next level;
* relative to the full iid cell law, the depth laws become asymptotically
  singular at the explicit rate (4.4).

They do not prove nonexistence.  In particular, neither finite alphabet
size nor nonnegative Shannon entropy supplies an upper bound on `I_d` at
the same `2^d` scale, and the chi-square norm has no useful uniform upper
bound when reference atoms become small.  Any contradiction still needs
an invariant peculiar to a binary full-state tower or to genuine
off-diagonal graph origin, beyond the abstract face/channel package used
here.

---

## 5. Audit against a genuine additive `Z` chart

There is a prior origin issue which must be kept explicit.  As audited in
R-206, the ordered graph recursion supplies the face-channel identity in
its distinguished limit order, whereas independence of two complete
transverse faces is obtained by freezing the inner finite table and taking
the outer mixing limit first.  Twofold mixing gives no diagonal which
simultaneously exchanges those orders.  Therefore the full tower package
assumed in Sections 1--4 is a conditional amplification theorem and an
exact finite-model stress; it has not itself been derived at all depths
from one hypothetical bad graph sequence.

R-188 labels a fixed depth-`D` array by

```text
L(v)=sum_(j=1)^D B_jv_j,
B_j>4sum_(i<j)B_i,
F_D=L({0,1,2}^D).                                    (5.1)
```

After shrinking the finite-depth soft parameter, it realizes the law
exactly as `(G_D o T_D^n)_(n in F_D)` in one mixing finite-state Markov
shift.  Therefore the likelihood test in (4.6), with whatever finite-depth
error bound its allowed `rho` gives, becomes a literal Boolean function of
a sparse block of one orbit.  The interaction range, the parameter, the
system, and the test all depend on `D`.  Consequently no
argument from one finite additive chart and its classifier can be a
mixing contradiction unless it supplies a bound uniform in these data.

There is also no entropy-rate contradiction hidden in (5.1).  Put

```text
S_D=sum_(j<=D)B_j,             R_D=2S_D.             (5.2)
```

The superincreasing condition gives `S_D>5S_(D-1)`, whereas
`|F_D|=3^D`.  Hence

```text
3^D=o(R_D).                                           (5.3)
```

For a stationary binary process of entropy rate zero,

```text
H((G o T^n)_(n in F_D))
 <=H((G o T^n)_(0<=n<=R_D))=o(R_D).                  (5.4)
```

Even the maximal possible sparse entropy `3^D log 2` already satisfies
the right-hand asymptotic scale in (5.4).  Thus zero entropy, which is a
legitimate reduction in the multiple-mixing problem, leaves enough room
for a completely informative additive chart.  A choice of still larger
gaps only weakens the ledger.

For an actual one-generator bad-row hierarchy, each fixed-depth
likelihood test can likewise be transferred back to sufficiently late
finite sign tables, because the alphabet at that fixed depth is finite.
But the test at depth `D` is a new function of a new moving sparse block.
Twofold mixing gives

```text
<F,U^nH> -> <F,1><1,H>                               (5.5)
```

for two fixed functions `F,H`; it gives no estimate uniform over the
depth-dependent likelihood functions.  In fact the uniform strong-mixing
coefficient over all measurable moving functions is useless for an
invertible deterministic transformation: one may take `H=U^(-n)F`.

### 5.1 Coordinate orderings cannot be summed

The genuine recursive cluster construction takes ordered iterated limits.
For a permutation `pi` of the depth axes, reversing the order of the weak
limits generally produces a different law `eta_D^pi`.  Commutativity of
the finite sums of times identifies the finite array after simultaneously
permuting its scale parameters; it does not exchange the iterated limits.
Thus the information lower bounds obtained from different orderings live
on different probability measures and cannot be added as if they were
independent projections of one law.

Taking a common diagonal of all scales does not repair this: the proper
slab product law used in (1.1) was proved by first freezing one finite
block and only then sending the next scale to infinity.  Along a diagonal,
that block itself moves, and twofold mixing supplies no uniform estimate.
Symmetrizing the different limit laws gives a valid convex invariant
joining, but not the ordinary off-diagonal cluster recursion needed to
iterate the argument.  Entropy convexity does not restore that lost tag.

### 5.2 Why random restrictions and influences do not descend the test

Let `phi_D` be a likelihood classifier from (4.6).  A discrete derivative
or influence in one cell writes a possible correlation as

```text
x_v times Psi_D((x_w)_(w!=v)),                       (5.6)
```

where `Psi_D` still depends on the other `3^D-1` cells.  After the additive
labeling, the second factor is a depth-dependent observable whose internal
gaps grow with `D`.  Formula (5.5) cannot be applied to it as one fixed
remote observable.  Conditioning a random restriction to make `Psi_D`
small-dimensional has the same problem: the conditioning cylinder may
have probability tending to zero, and no unconditional coefficient is
retained uniformly.

The injectivity on the difference box used in R-188 gives an additional
exact audit.  If two subsets of `F_D` are integer translates within the
chart, their preimages differ by one coordinatewise partial permutation.
Translation therefore creates no accidental arithmetic collision of orbit
sites: every cancellation is a literal overlap in that partial-permutation
geometry.  Deliberately multiplying a growing network of translated line
characters can still cancel its interior and leave a small boundary; the
Frobenius certificates of R-203 do exactly this.  Their number of soft line
factors is unbounded, so the surviving estimate loses a factor such as
`|rho|^K` (or an error proportional to the certificate weight) and gives no
fixed-soft lower bound.  A direct two-cell coefficient is in any case
exactly zero in the pairwise-independent tower.

Three stress models show that this is not merely a missing estimate.

1. The hard binary tensor-code sequence is asymptotically singular to iid,
   has every two-cell marginal product, and satisfies the full face/channel
   package.  Its likelihood test decodes a growing parity code, not a
   two-cell witness.
2. The soft binary tensor code of R-104 is full support at every depth and
   has the same static singular-classifier phenomenon.  It fails the first
   soft face-channel identity, so it does not refute a future argument
   which genuinely uses that identity; it does refute a Hellinger- or
   influence-only descent.
3. The hidden-addition tower of R-109 stores the classifier in a growing
   hidden group state.  At the full-state level addition supplies the exact
   all-depth face reductions, while a soft binary observation loses the
   required visible reduction.  Recovering the hidden state from more and
   more faces produces an inverse-limit tail secret, not a fixed binary
   two-point coefficient.

There is an even sharper zero-entropy audit.  In the homogeneous factor
reduction the orbit of the binary partition generated by `G` may be taken
to generate the factor, and that factor has entropy zero.  The
Rokhlin--Sinai tail theorem identifies the remote-past tail of a
finite-entropy generator with the Pinsker algebra.  Here the Pinsker algebra
is the whole factor.  Consequently `G` is already measurable, up to
arbitrarily small error by finite cylinders, from coordinates arbitrarily
far in its past.  A growing sparse decoder of the present bit is therefore
compatible with mixing after the zero-entropy reduction; tail recovery by
itself is not a new rigidity statement.

Finally, Hellinger distance is especially hostile to graph limits.  On a
nonatomic space every finite off-diagonal graph joining is singular to the
corresponding product measure, even in a Bernoulli system where those graph
joinings converge weakly to product.  Thus singularity is not closed in
the topology which constructs the off-diagonal limit.  Finite sign factors
restore continuity only one fixed depth at a time, exactly where the
moving-test obstruction above remains.

### 5.3 Exact entropy-polymatroid stress

For any one coordinate direction, two independent complete faces give the
elementary Shannon inequality

```text
H_d>=2H_(d-1),                                       (5.7)
```

and hence `H_d>=2^d log 2`.  Imposing the same inequality in every axis or
in every ordering does not improve its depth exponent.  The hard tensor
code is invariant under axis permutations and has exactly

```text
H_d^hard=2^d log 2,                                  (5.8)
```

so it simultaneously saturates (5.7) in all directions.  Because it is an
actual linear-code distribution, its entropy set function satisfies every
universal polymatroid and linear-rank inequality, not only Shannon
submodularity.

The soft R-104 tensor-code laws are actual full-support distributions at
one fixed `0<|rho|<1` for every depth, with product proper slabs in every
coordinate direction.  Their entropy vectors therefore give an all-depth
soft counterstress to every proposed inequality which uses only the
entropies of static faces, their intersections, and the declared product
marginals.  Their known failure of the soft face-channel identity marks the
precise extra datum an entropy argument would still have to encode.

Thus summing polymatroid inequalities over coordinate orderings cannot
produce growth faster than the ambient `3^d` merely from the face ledger.
Any successful softness-sensitive inequality must use a quantitative
consequence of the full conditional-response identities or of graph
origin which is absent from these actual entropy vectors.

### 5.4 Shared-anchor graph replicas do not make the classifier finite

R-211 supplies the relevant stronger graph-origin fact.  Distinct ordered
stages sharing one anchor converge to conditionally iid samples from the
limiting response kernel.  If that kernel is minimally sufficient, an
infinite replica sample recovers the anchor, and every fixed accuracy uses
some finite number of sufficiently separated graph stages.

This is consistent with the tail audit above.  The required replica count,
finite-algebra decoder, graph stages, and partition resolution all depend
on the requested accuracy.  The posterior operator `QQ^*` is forced by
mixing to be noncompact on the centered space, and its finite-partition
Hilbert--Schmidt ranks diverge.  Thus the replica decoder supplies no
compactness from which one could extract one bounded-complexity detector.
For every fixed replica count, the R-188 Sidon-star construction realizes
the entire relative-iid noisy-parity star exactly inside a primitive mixing
Markov shift.  The unresolved clause is again coherence as the replica
count tends to infinity in the same fixed system.

The Hellinger argument therefore produces a genuine inverse-limit
classifier and a sharp double-exponential rate, but no bounded-order
detector with the fixed-observable quantifiers required by twofold mixing.
