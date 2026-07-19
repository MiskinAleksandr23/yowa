# R-848: hostile audit of the graph-origin adjacent coarse phase attack

## 0. Verdict

**ACCEPTED UNCHANGED / PHASE ALGEBRA, TWO CLOSURE CRITERIA, AND ALL THREE
FIREWALLS PASS / JOINING-EQUIVARIANT ODD PHASE REMAINS OPEN.**

R-845 is mathematically sound at its stated scope.  The rank-two rotation
and centering identities are exact.  A fixed or strongly recurrent Koopman
translate cannot implement the odd phase.  A correctly typed finite
diagonal cyclic-module identity would strongly attain it, while the stated
contractive Laurent compiler is impossible.  The fourfold-product
centralizer construction really is mixing and zero entropy and really has a
free order-four phase symmetry.  The joining-equivariant theorem has the
right orientation and supplies all hypotheses needed by R-823.  The
conditional response formula and both finite absence firewalls also check
exactly.

No primary repair is required.  The accepted boundary is

```text
fixed/strongly recurrent Koopman phase                 -> impossible;

typed diagonal cyclic-module identity                  -> adjacent decoder;

contractive Laurent compiler                           -> impossible;

static or centralizer phase symmetry                   -/-> graph decoder;

joining-equivariant phase or rho=1                     -> forbidden rank one;

literal scalar-power graph origin -> either condition  OPEN.
```

R-845/R-848 do not close the attained rank-two branch, prove the multiple
mixing theorem, or construct a graph-origin counterexample.

---

## 1. Frozen provenance

The audited primary bundle is frozen by
`graph_origin_adjacent_coarse_phase_r845.sha256`.  Its manifest has SHA-256

```text
dbf0bb53bbc1d80881d273fc061688f022dbec98351b0863a8e9d562a1c4414a.
```

The two primary artifacts are

```text
3c044811ec43901400ed0cdefee467f91885568ce887661851ca49dce0b806fa
  r845_graph_origin_adjacent_coarse_phase_attack.md

e400472b7fb85e574b0b7629ccbab0051ce91713dbebcf96187873cb5a42bc60
  verify_r845_graph_origin_adjacent_coarse_phase_attack.py
```

The frozen manifest also pins the audited R-823, R-834, R-838, and R-839
dependencies.  `sha256sum -c graph_origin_adjacent_coarse_phase_r845.sha256`
passes.  R-848 did not edit either primary artifact.

---

## 2. Rank-two rotation, normalization, and centering

For

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1),
R=[[0,-1],[1,0]],
```

direct multiplication gives

```text
R^2=-I,       G_(i+1)=RG_i,       H_(j+1)=RH_j.          (2.1)
```

Consequently

```text
v_0(i,j)=G_i^T H_j=s(j-i),
v_1(i,j)=G_i^T R^T H_j=s(j-i-1),                         (2.2)
```

with `s=(1,1,-1,-1)`.  Uniform independent selectors give

```text
||v_0||_2=||v_1||_2=1,       <v_0,v_1>=0.               (2.3)
```

The product table is

```text
v_0(i,j)v_1(i,j)=-(-1)^i(-1)^j.                         (2.4)
```

Each one-coordinate parity is fair, centered, and nonzero.  Thus (2.4) is
a bounded remote top tensor of real Schmidt rank one, not merely a
rank-one matrix before centering.

The coefficient covariances are

```text
E[G G^T]=(1/2)I_2,              E[H H^T]=I_2.            (2.5)
```

After Schmidt normalization both squared singular weights are `1/2`, so
the R-838 cycle is exactly `Theta=(1/2)I_2`.  Enumeration of invertible
linear maps preserving either four-point coefficient support gives the
eight-element dihedral group.  Requiring the ordered increment
`G_i -> G_(i+1)` leaves the single matrix `R`.  These claims use the uniform
circulant selector branch fixed in R-839; R-845 does not silently extend
them to arbitrary rank-two coefficient laws.

---

## 3. Koopman implementation and strong multiplication

Let `E_G` be the span of the two centered coordinate functions of `G`.
If `U^qG=RG` for `q!=0`, then `U^qE_G=E_G`, a nonconstant finite-dimensional
invariant subspace.  A nonzero power of a weakly mixing transformation has
no such subspace.  For `q=0`, invertibility of `R-I` would give `G=0`.
The same argument applies to `H`.

If `U^(q_l)G -> RG` strongly, a bounded integer subsequence reduces to the
fixed case.  An unbounded subsequence can be thinned so that
`|q_l| -> infinity`; mixing then gives weak limit zero for each centered
coordinate, contradicting the nonzero strong limit.  Hence both the fixed
and recurrent Koopman assertions in R-845 are exact.

The later appeal to R-823 is also correctly typed.  Suppose both sign
tensors are strongly attained on the same separated rows:

```text
F_(0,j) -> f,                F_(1,j) -> h                (3.1)
```

in `L2`.  Strong limits of sign-valued functions are sign-valued.  Therefore

```text
||F_(0,j)F_(1,j)-fh||_2
 <=||F_(0,j)-f||_2+||F_(1,j)-h||_2 ->0.                 (3.2)
```

By (2.4), the remote tensor is the bounded algebraic tensor
`-p tensor p`, with both factors centered.  Its root limit is nonzero.
Its mean is zero either by row separation and twofold mixing or, in the
joining-equivariant case, directly from the product `(y,z)` marginal.
Thus every boundedness, top-centering, nonzero-output, separated-row, and
zero-entropy hypothesis of the audited R-823 rank-one theorem is present.

---

## 4. Diagonal cyclic modules and Laurent rigidity

For a separated graph row define the bounded algebraic pullback

```text
P_j(g tensor h)(x)=g(T^(a_j)x)h(T^(b_j)x).              (4.1)
```

This is well defined on equivalence classes and extends to the bounded
projective tensor completion.  If `W=U tensor U`, then exactly

```text
P_j(W^t v_0)=U^t P_j(v_0).                              (4.2)
```

Hence a finite, correctly typed identity

```text
v_1=sum_t c_t W^t v_0                                  (4.3)
```

gives

```text
P_j(v_1) -> sum_t c_t U^t f                            (4.4)
```

strongly.  Since `P_j(v_1)` is sign-valued, its limit has norm one, and
Section 3 applies.  R-845 explicitly excludes a bare arbitrary
`L2(mu^2)` representative from this pullback; there is no singular-graph
typing error.

The contractive obstruction is complete.  Let
`p(z)=sum_t c_tz^t`, with `sum|c_t|<=1`, and assume
`v_1=p(W)v_0` in `L2(mu^2)`.  The vector `v_0` is centered and nonzero.
Because `T times T` is weakly mixing, its spectral measure `sigma` is
continuous and has infinite support.  Norm equality and `|p|<=1` give

```text
1=int |p|^2 dsigma=int 1 dsigma,
```

so `|p|=1` on the support.  The Laurent polynomial `|p|^2-1` has infinitely
many circle zeros and is therefore identically zero.  A finite Laurent
polynomial of constant unit modulus is `omega z^q`.

Minimal Schmidt-presentation uniqueness then forces

```text
U^q E_G=E_G,             U^q E_H=E_H.                   (4.5)
```

For `q!=0` this contradicts weak mixing; for `q=0`, scalar equality of
`v_0` and `v_1` contradicts (2.3).  This proves exactly the finite
contractive Laurent compiler no-go.  It says nothing about a
noncontractive scalar polynomial, a matrix-valued higher-multiplicity
compiler, or a nonlinear graph-origin identity, all of which R-845 leaves
open.

---

## 5. The fourfold-product centralizer firewall

Take a nonatomic mixing zero-entropy system `(Y,nu,S_0)` and put

```text
X=Y^4,              T=S_0 times S_0 times S_0 times S_0. (5.1)
```

Finite products preserve mixing, and entropy additivity gives `h(T)=0`.
Let `S` cyclically permute the four coordinates.  Then `S^4=Id` and
`ST=TS`.  A point with an `S`-orbit shorter than four satisfies either all
four coordinate equalities or, already, `y_0=y_2` and `y_1=y_3`.  These
diagonals have product measure zero because `nu` is nonatomic.  Thus the
finite action is free almost everywhere.

On a standard probability space a free finite Borel action admits a
measurable fundamental domain modulo null sets.  Labelling its four
translates gives a uniform `alpha:X->Z/4Z` with

```text
alpha(Sx)=alpha(x)+1.                                   (5.2)
```

Therefore `G(x)=G_(alpha(x))` obeys `G(Sx)=RG(x)`.  The time process of
`alpha` is a factor of `T`, hence is itself mixing and zero entropy.  This
does not create a compact time factor: the order-four operation is a
centralizer symmetry, not a power of `T`.

The construction supplies neither complete coarse privacy nor invariance
of the limiting three-role joining.  It proves exactly the claimed
firewall: mixing plus zero entropy does not forbid a measurable commuting
phase symmetry.

---

## 6. Joining-equivariant phase: the positive theorem

Assume the extra R-845 hypothesis

```text
(S_x,S_y,Id)_*lambda=lambda,        G(S_y y)=RG(y).       (6.1)
```

The original attained identity is `v_0(y,z)=f(x)` on `lambda`.  Applying
it at `(S_xx,S_yy,z)`, which is legal by (6.1), yields

```text
v_0(S_y y,z)=f(S_xx).
```

The left side is `(RG(y))^T H(z)=G(y)^T R^T H(z)=v_1(y,z)`.
Thus the orientation in R-845 is correct:

```text
v_1(y,z)=f(S_xx).                                       (6.2)
```

Convergence of the graph joinings tests the fixed bounded tensor `v_1`, so
its literal graph pullbacks converge weakly to `f o S_x`.  Their norms are
one, as is `||f o S_x||_2`; Hilbert-space weak convergence plus norm
convergence gives strong convergence.  Moreover

```text
int f(x)f(S_xx)dmu
 =int v_0(y,z)v_1(y,z)dlambda
 =int v_0v_1 d(mu times mu)=0.                           (6.3)
```

Section 3 then produces the forbidden attained centered rank-one tensor.
The theorem is valid.  Pairwise product marginals, selector privacy, and a
centralizer map do not imply (6.1), and R-845 never claims that they do.

---

## 7. Conditional response and strict-channel formula

Let

```text
g(x)=E_lambda[v_1(y,z)|x],             rho=||g||_2.       (7.1)
```

Fixed bounded graph tests give `F_(1,j) -> g` weakly.  The sign norms are
one, and ordinary twofold mixing applied to (2.4) gives

```text
<F_(0,j),F_(1,j)> ->0.                                  (7.2)
```

Since `F_(0,j)->f` strongly, `<f,g>=0`.  Conditional expectation is an
orthogonal projection, hence `0<=rho<=1` and

```text
||v_1-g(x)||^2_(L2(lambda))=1-rho^2.                    (7.3)
```

If `rho=1`, equality in the projection norm makes `v_1` root-measurable;
the graph weak convergence has matching norms and becomes strong.  R-823
then closes the branch.  No such conclusion follows for `rho<1`.

The finite strict-channel firewall realizes exactly that gap.  Let
`D=J-I mod 4` for independent uniform selectors, set `K=s(D)`, pass
`E=D mod 2` through independent binary noise `Z` of crossover `delta`, and
put `N=E+Z mod 2`, `X=(K,N)`.  The difference `D` is independent of each
input, so `X` is independent of `I` and separately of `J`.  From (2.4),

```text
E[v_1|X]=-K(1-2delta)(-1)^N,
rho=|1-2delta|.                                         (7.4)
```

This gives every `rho in [0,1]`.  Independent time copies preserve complete
process pairwise independence.  They are positive-entropy abstract
joinings and do not have literal same-one-`T` scalar-power graph origin.

---

## 8. Period-eight phase claim and the isotropic reroot ledger

For the R-834 words

```text
u=(1,1,0,2,3,3,2,0),
w=(3,0,2,1,1,2,0,3),                                   (8.1)
```

independent enumeration of all `8 times 8` phase pairs gives six complete
decoded paths `K=s(J-I)`.  Conditional on each such path, exactly two
adjacent paths `K'=s(J-I-1)` occur.  They are pointwise negatives and have
equal multiplicity.  The two constant `K` paths have conditional counts
`8+8`; each of the other four has counts `4+4`.  Therefore

```text
E[K'|K]=0                                               (8.2)
```

as a complete-path identity.  This verifies the R-834 phase claim used by
R-845.  The selector shifts are finite period-eight systems, so they have
entropy zero but are not mixing and are not graph-origin counterexamples.

For the balanced law, `Theta=(1/2)I_2` commutes with `R`.  Rotating an
entire coefficient packet is an orthogonal change of Schmidt coordinates;
it commutes with every common time shift.  Hence the R-838 Gram matrices,
exterior powers, and time-window polarization statements are conjugated by
a fixed orthogonal matrix and retain all invariant data.  This is only an
isotropy/no-selection statement.  It does not make the unproved adjacent
tensor attained.  Mixed original/rotated graph identities would themselves
be the missing odd-phase release.

The same-sequence paragraph also has the correct scope.  After lacunary
thinning, both coordinate differences escape; on the product carrier,
mixing makes fixed centered coefficient packets asymptotically orthogonal.
An identity retained on the moving graph carrier cannot be transferred by
twofold mixing alone.  R-845 records rather than solves that release.

---

## 9. Hostile audit ledger

```text
rank-two rotation algebra and D4 support classification:       PASS

uniform centering and hidden rank-one parity product:           PASS

fixed/recurrent Koopman rotation exclusion:                     PASS

typed cyclic-module identity -> strong adjacent attainment:     PASS

contractive Laurent compiler exclusion and minimal uniqueness:  PASS

fourfold centralizer freeness, mixing, and entropy zero:         PASS

joining-equivariant phase -> R-823 contradiction:                PASS

conditional response rho=1 closure and residual norm:            PASS

finite strict-channel formula for every rho:                     PASS

R-834 period-eight opposite-phase claim:                         PASS

Theta=(1/2)I isotropic reroot no-selection scope:                 PASS

literal graph origin -> joining equivariance/compiler/rho=1:     OPEN

fully lacunary rank-two attained decoder:                         OPEN

multiple mixing theorem:                                         OPEN

graph-origin counterexample:                                     NONE.
```

The exact surviving gate is therefore unchanged:
`G_graph-origin-joining-equivariant-odd-phase`.  One must use the literal
scalar-power origin to expose a fixed odd phase; none of the verified
finite, spectral, centralizer, conditional-channel, or isotropic Gram
arguments does so by itself.
