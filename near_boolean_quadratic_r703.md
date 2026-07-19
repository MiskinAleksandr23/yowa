# R-703: near-Boolean homogeneous quadratic Walsh polynomials

## 0. Verdict and exact scope

Let `x_1,...,x_n` be independent fair signs and let

```text
Q(x)=sum_(1<=i<j<=n) c_ij x_i x_j,       sum_(i<j)c_ij^2=1.       (0.1)
```

Put

```text
eta(Q)=|||Q|-1||_2^2=2(1-E|Q|).                              (0.2)
```

This round proves the following dimension-free terminal theorem.

**Theorem A (exact classification).**  If `|Q|=1` everywhere, then exactly
one of the following holds.

1. `Q=sigma x_i x_j` for one edge and `sigma in {+-1}`.
2. On four distinct vertices, the support is a simple four-cycle `C` and

   ```text
   Q=(1/2) sum_(e in C) sigma_e chi_e,
   sigma_e in {+-1},       product_(e in C) sigma_e=-1.        (0.3)
   ```

Conversely, every polynomial in these two classes is `{+-1}`-valued.  On a
fixed set of four variables there are `12` signed monomials and `24` signed
four-cycles.  In `n` variables the whole exact class has size

```text
2 binom(n,2)+24 binom(n,4).                                  (0.4)
```

**Theorem B (dimension-free stability).**  There is a universal `c>0`
from the unbiased Kindler--Safra theorem such that, whenever

```text
eta(Q)<eta_0:=min(4c^2,1/128),                                (0.5)
```

there is an exact polynomial `H` from Theorem A satisfying

```text
||Q-H||_2^2 <= 2 eta(Q).                                     (0.6)
```

The number of variables does not occur in either the threshold or the
constant.  Using the asymptotically optimal Keller--Klein refinement of
Kindler--Safra improves (0.6) to

```text
||Q-H||_2^2 <= eta(Q)+o(eta(Q))                              (0.7)
```

(indeed to `eta+tilde O(eta^(3/2))` in the quoted formulation).  The leading
constant `1` in (0.7) is sharp.

The exact classification below is self-contained.  The only background
theorem imported in (0.6) is stated with its precise squared-`L2`
normalization in Section 3.  The stronger asymptotic statement (0.7) is
explicitly separated from the core bound.

This theorem does **not** by itself finish the R-701 soft branch.  The
numerical assertion `L=1` in R-701 has not been shown to expose a normalized
quadratic `Q` satisfying `E|Q| -> 1`.  Section 6 gives an exact positive
proper-face stress showing why positivity, deletion faces, and even
saturation of a normalized linear functional are insufficient in the
abstract.  No honest R-701 counterexample is claimed.

---

## 1. Two exact identities

Walsh orthogonality gives the normalization in (0.1).  It also gives

```text
eta(Q)
 = E(Q^2-2|Q|+1)
 = 2(1-E|Q|).                                                (1.1)
```

Define `f=sgn(Q)`, choosing either sign at a zero of `Q`.  Pointwise,

```text
(f-Q)^2=(1-|Q|)^2,
```

including at `Q=0`.  Hence

```text
||f-Q||_2^2=eta(Q).                                          (1.2)
```

Let `P_<=2` be orthogonal projection onto Walsh levels zero, one, and two,
and put

```text
epsilon=||f^>2||_2^2.
```

Since `Q` is on level two, (1.2) splits orthogonally as

```text
eta=epsilon+||P_<=2 f-Q||_2^2.                               (1.3)
```

The sign rounding is the key bridge to a Boolean low-degree theorem.  No
fourth-moment estimate and no pointwise bound on `Q` is required.

---

## 2. Self-contained exact classification

### 2.1 Every Boolean degree-two function uses at most four variables

For a Boolean function `F:{+-1}^n->{+-1}` of degree at most two, define

```text
D_i F(x_-i)=[F(x_i=1)-F(x_i=-1)]/2.                           (2.1)
```

Then `D_iF` is affine linear and takes values in `{0,+-1}`.  If coordinate
`i` is relevant, this affine function is nonzero.  Every nonzero affine
linear function on a cube is nonzero on at least half the cube: if a
nonconstant coefficient is nonzero, pair points across that coordinate;
the two values in a pair cannot both vanish.  If only the constant
coefficient is nonzero, the support is the whole cube.  Therefore

```text
Inf_i(F)=E(D_iF)^2 >= 1/2                                   (2.2)
```

for every relevant coordinate.  On the other hand, Parseval gives

```text
sum_i Inf_i(F)=sum_S |S| hat F(S)^2 <= 2||F||_2^2=2.         (2.3)
```

Thus `F` has at most four relevant variables.  This is the degree-two case
of the Nisan--Szegedy junta theorem, but (2.1)--(2.3) prove exactly the
special case needed here.

### 2.2 Quotienting the global sign

Apply the preceding lemma to a Boolean homogeneous quadratic `Q`.  Pad by
irrelevant coordinates if necessary and place all relevant coordinates
among `x_0,x_1,x_2,x_3`.  Set

```text
y_1=x_0x_1,       y_2=x_0x_2,       y_3=x_0x_3.              (2.4)
```

The map from `x` to `(x_0,y_1,y_2,y_3)` is a bijection.  Moreover,

```text
x_0x_i=y_i,       x_ix_j=y_iy_j.                             (2.5)
```

Consequently `Q` descends to a Boolean function

```text
q(y)=sum_i a_i y_i+sum_(i<j)b_ij y_i y_j                    (2.6)
```

with neither a constant nor a cubic coefficient.

Let `p=y_1y_2y_3` and `A={y:q(y)=1}`.  The missing constant coefficient says
`|A|=4`.  The missing cubic coefficient says

```text
0=sum_y q(y)p(y)=2 sum_(y in A)p(y),                          (2.7)
```

so `A` contains two vertices of parity `p=1` and two of parity `p=-1`.

Inside either four-point parity class, every pair fixes a unique coordinate.
It follows that, for some `k,l in {1,2,3}` and `s,t in {+-1}`,

```text
A={p=1,y_k=s} union {p=-1,y_l=t}.                            (2.8)
```

Expanding the two disjoint indicators in (2.8) gives the complete table in
one formula:

```text
q=2 1_A-1
 =(1/2)[s y_k+t y_l+s p y_k-t p y_l].                        (2.9)
```

If `k=l`, then (2.9) is either `s y_k` (when `s=t`) or `s p y_k`
(when `s=-t`).  Both are single characters, and (2.5) turns them into a
single quadratic Walsh monomial.

If `k!=l`, let `m` be the third index.  The four characters in (2.9) are

```text
y_k,       y_l,       y_l y_m,       y_k y_m,                (2.10)
```

with signs `s,t,s,-t`.  Under (2.5), their edges are

```text
{0,k}, {0,l}, {l,m}, {k,m},                                 (2.11)
```

which form a simple four-cycle, and their sign product is `-1`.

This proves necessity without a computer search.  For sufficiency, vertex
sign changes preserve Booleanity and preserve the product of edge signs
around a cycle.  Every sign pattern of product `-1` can be gauged to

```text
C=(1/2)(x_1x_2+x_2x_3+x_3x_4-x_4x_1).                       (2.12)
```

But

```text
C=(1/2)[x_2(x_1+x_3)+x_4(x_3-x_1)].                         (2.13)
```

Exactly one bracket in (2.13) is nonzero, and it equals `+-2`.  Hence
`C in {+-1}`.  Theorem A follows.

For counting, a fixed four-set has three unoriented four-cycle supports and
each support has `2^3=8` admissible sign patterns.  This yields (0.4).

### 2.3 Separation inside the exact class

Distinct coefficient vectors in the exact class satisfy

```text
||H-H'||_2^2 >= 1.                                          (2.14)
```

Indeed, a monomial and a cycle have inner product at most `1/2`.  Two
distinct cycle supports share at most two edges, again giving inner product
at most `1/2`.  On one fixed support, two distinct admissible sign patterns
differ on an even positive number of edges, so their inner product is at
most zero.  Since every member has norm one, (2.14) follows.  Equality is
attained by a monomial and a cycle containing it with the same sign.

---

## 3. The precise Kindler--Safra input

The background theorem used here is the following unbiased formulation.

> There is a universal constant `c>0` such that, for every `d`, if a
> Boolean function `h:({0,1}^n,mu_1/2)->{0,1}` satisfies
> `delta=||h^>d||_2^2<c^d`, then there is a `{0,1}`-valued function `k` of
> degree at most `d` with
> `Pr[h!=k]=||h-k||_2^2<=2 delta`.

This is Theorem 2.2 in Dinur--Filmus--Harsha,
[Sparse juntas on the biased hypercube, ECCC TR17-180, revision 2](https://eccc.weizmann.ac.il/report/2017/180/revision/2/download),
stated there in the formulation due to Keller--Klein.  The same source
explicitly records the stronger rate `delta+tilde O(delta^2)` from
Keller--Klein.  A direct source for that refinement is Keller--Klein,
[A structure theorem for almost low-degree functions on the slice](https://arxiv.org/abs/1901.08839).

Here is the normalization conversion, with no suppressed factor.  Given
our `f:{+-1}^n->{+-1}`, put `h=(f+1)/2`.  Then

```text
||h^>2||_2^2=epsilon/4.                                    (3.1)
```

If `epsilon/4<c^2`, the theorem supplies `k`, and `g=2k-1` is Boolean of
degree at most two with

```text
||f-g||_2^2
 =4 Pr[h!=k]
 <=4(2 epsilon/4)
 =2 epsilon.                                                (3.2)
```

Thus the constant `2` in the next section is a squared-`L2` constant, not
an unsquared norm or a disagreement probability.

---

## 4. Proof of dimension-free stability

Because `g` has degree at most two, orthogonality and (3.2) give

```text
||P_<=2 f-g||_2^2
 =||f-g||_2^2-epsilon
 <=epsilon.                                                 (4.1)
```

Combine (1.3), (4.1), and the triangle inequality:

```text
||Q-g||_2
 <=sqrt(eta-epsilon)+sqrt(epsilon),

||Q-g||_2^2
 <=2[(eta-epsilon)+epsilon]
 =2eta.                                                     (4.2)
```

It remains to show that, for sufficiently small `eta`, the approximant `g`
is not merely degree at most two but is purely homogeneous of degree two.
The derivative argument in Section 2.1 says that `g` depends on at most
four variables.  On an `m`-cube with `m<=4`, every Fourier coefficient of
a Boolean function is

```text
2^(-m) sum_(2^m terms) (+-1).                               (4.3)
```

For `m>=1`, a nonzero coefficient therefore has magnitude at least
`2^(1-m)>=1/8`; the constant case is even larger.  Hence, if `g` has any
constant or linear coefficient,

```text
||g^!=2||_2^2 >= 1/64.                                     (4.4)
```

Since `Q` is purely level two, (4.4) implies `||Q-g||_2^2>=1/64`.  Under
`eta<1/128`, this contradicts (4.2).  Under `eta<4c^2`, (3.2) is available
because `epsilon<=eta`.  Thus `g` is an exact homogeneous Boolean
quadratic, Theorem A applies to it, and (0.6) follows.

The checker finds the stronger exact four-cube gap

```text
min{||g^!=2||_2^2:g Boolean, deg(g)<=2, g^!=2 nonzero}=1/4, (4.5)
```

but the elementary coefficient lattice bound (4.4) is deliberately used
in the theorem so that its proof does not rely on enumeration.

### 4.1 Optimal asymptotic refinement

The Keller--Klein rate in the `{+-1}` normalization becomes

```text
||f-g||_2^2 <= epsilon+tilde O(epsilon^2).                    (4.6)
```

Therefore

```text
||P_<=2f-g||_2^2 <= tilde O(epsilon^2).                       (4.7)
```

Using (1.3) once more,

```text
||Q-g||_2^2
 <=[sqrt(eta-epsilon)+tilde O(epsilon)]^2
 <=eta+tilde O(eta^(3/2)).                                  (4.8)
```

For small `eta`, the same finite gap forces `g` into the exact class.  This
proves (0.7), conditional only on the explicitly cited sharper background
formulation.

---

## 5. The leading constant one is sharp

Take two disjoint edges and, for `0<t<1`, put

```text
Q_t=(x_1x_2+t x_3x_4)/sqrt(1+t^2).                           (5.1)
```

If `u=x_1x_2` and `v=x_3x_4`, then `u,v` are independent signs and

```text
E|u+tv|=1.                                                   (5.2)
```

Consequently

```text
eta(Q_t)=2-2/sqrt(1+t^2).                                   (5.3)
```

The squared distance to `H=x_1x_2` is exactly

```text
||Q_t-H||_2^2
 =2-2/sqrt(1+t^2)
 =eta(Q_t).                                                  (5.4)
```

This monomial is the nearest member of the exact class.  A different
monomial has correlation at most `t/sqrt(1+t^2)`.  A signed four-cycle can
contain both disjoint edges only as opposite edges, so its correlation is
at most

```text
(1+t)/(2sqrt(1+t^2)) < 1/sqrt(1+t^2).                        (5.5)
```

Thus (5.4) is the exact distance to the whole class for every `0<t<1`.
As `t` tends to zero, `eta(Q_t)` tends to zero.  No universal asymptotic
bound with leading coefficient smaller than one can hold.

---

## 6. Exact positive proper-face stress

This section tests the proposed bridge from a scalar value one to
near-Booleanity.  It gives a finite-dimensional abstract obstruction, not
an honest R-701 construction.

Fix an odd `m>=3`.  Let

```text
X=(X_1,...,X_m),   Y=(Y_1,...,Y_m),   Z in {+-1}             (6.1)
```

be fair independent roles under `beta`, and define

```text
Q_m(X,Y)=m^(-1/2) sum_(i=1)^m X_iY_i,
S_m(X,Y)=sgn(sum_i X_iY_i).                                 (6.2)
```

There are no ties because `m` is odd.  Define a law `lambda_m` by the
density

```text
p_m=1+Z S_m(X,Y).                                           (6.3)
```

This density takes only the values zero and two.  It is nonnegative and
has mean one.  Every proper role marginal is exactly fair product:

* averaging over `Z` kills the interaction;
* for fixed `Y`, the involution `X -> -X` negates `S_m`, so averaging over
  `X` kills it;
* the same argument holds after deleting `Y`.

Thus the `XY`, `XZ`, and `YZ` faces, and hence every smaller face, equal
their product marginals.

Let

```text
a_m=E_beta|Q_m|,
Lambda_m(lambda)=E_lambda[ZQ_m]/a_m.                         (6.4)
```

This is a fixed linear functional of the law.  It has norm at most one on
the class of laws with fair `XY` marginal.  Indeed, with
`h(X,Y)=E[Z|X,Y]`, positivity gives `|h|<=1`, and hence

```text
|E_lambda ZQ_m|=|E_beta hQ_m|<=E_beta|Q_m|=a_m.              (6.5)
```

Under (6.3), `Z=S_m` conditionally, so equality holds:

```text
Lambda_m(lambda_m)=1.                                       (6.6)
```

Nevertheless, the exposed normalized quadratic is diffuse and is not
near the exact class.  It satisfies

```text
||Q_m||_2=1,
a_m=2^(-m)m^(-1/2) sum_(k=0)^m binom(m,k)|m-2k|,
a_m -> sqrt(2/pi)<1.                                        (6.7)
```

In particular, for `m=3`,

```text
a_3=sqrt(3)/2,       eta(Q_3)=2-sqrt(3).                     (6.8)
```

Moreover, the coefficient support of `Q_m` is a matching of `m` disjoint
edges.  A monomial exact solution meets at most one of these edges, and a
four-cycle meets at most two, each with coefficient magnitude `1/2`.
Therefore

```text
sup_(H exact) <Q_m,H> <=1/sqrt(m),
dist_2(Q_m, exact)^2 >=2-2/sqrt(m).                          (6.9)
```

So even all of the following facts together do not imply a near-Boolean
quadratic in an abstract face program:

```text
positivity + every proper role face product
+ a genuinely norm-one exposed linear functional of value one.           (6.10)
```

What fails is the calibration: (6.6) saturates the `L1` support functional
of `Q_m`; it does not assert that `E|Q_m|/||Q_m||_2` is near one.

---

## 7. Why this does not yet close R-701

The honest R-701 crossed functional is

```text
L(lambda)=r^(-2r) E_lambda W,                                (7.1)
```

where `W` is a sum of `h_r^2` distinct degree-`2r` address characters.  Its
known Parseval estimate is

```text
|L|<=h_r r^(-2r) sqrt(chi^2(lambda|beta)).                   (7.2)
```

At the high densities left open by R-701, the right side of (7.2) can
exceed one.  Hence `L=1` is not presently an equality case of a contraction
or an `L2` Cauchy--Schwarz inequality.  Nor does the even-flip quotient
`p=a+gb` canonically produce a level-two polynomial; its all-odd `b` sector
remains arbitrarily diffuse.

To invoke Theorem B, one still needs a **quadratic exposure lemma** of the
following physical kind:

```text
honest feasible lambda_d with L(lambda_d)->1
  => a fixed oldest-role physical cochannel and homogeneous Q_d
     with ||Q_d||_2=1 and E|Q_d|->1,                         (7.3)
```

with the payload, face provenance, and one-source typing retained.  No such
lemma is proved in R-701 or here.  The stress in Section 6 shows that a proof
of (7.3) must use more than positivity, proper deletion faces, and scalar
functional saturation.

Even after (7.3), Theorem A leaves two branches.  The monomial branch is the
literal fixed-pair Walsh line to which the R-700 face sandwich applies.  The
four-cycle branch is a nonlinear multiplexer.  For the canonical cycle
(2.12),

```text
x_1=x_3  => C=x_1x_2,
x_1=-x_3 => C=-x_1x_4.                                     (7.4)
```

It has no single fixed pair incidence.  Therefore R-700 does not cover it
without a new face argument or a proof that physical typing excludes it.

The honest implication `R-701 L=1 => near-Boolean physical quadratic`
remains open, and no exact honest R-701 `L=1` stress is known.  The present
round supplies the complete terminal classification once that missing
exposure step is established.

---

## 8. Reproducible finite audit

Run

```text
python3 math/rokhlin/verify_r703_near_boolean_quadratic.py
```

The checker uses exact integer/Fraction arithmetic and verifies:

1. all `2^16` Boolean truth tables on the four-cube;
2. exactly `222` have degree at most two;
3. exactly `36` are purely homogeneous: `12` monomials and `24` signed
   four-cycles, with every cycle sign product equal to `-1`;
4. the complete off-level energy distribution

   ```text
   0:36,  1/4:32,  1/2:96,  3/4:48,  1:10;
   ```

5. every exact signed cycle is Boolean and the minimum squared separation
   of the exact class is one;
6. the exact algebra behind the sharp family (5.1);
7. positivity, all proper role marginals, exposed equality, and distance
   data for the finite `m=3` stress.

No numerical optimizer and no floating-point tolerance is used.
