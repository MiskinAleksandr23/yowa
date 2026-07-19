# R-493: proper-face clipping at the disjoint endpoint and a Gaussian smoothing stress

## 0. Scope and outcome

Fix the physical one-row ordered hierarchy of R-457 and R-478 at

```text
r>=5,                 N=r^d,
S_d=A_dh,             q_d=S_d^2-sigma^2,
sigma^2=||h||_2^2,    h bounded, real, centered.     (0.1)
```

R-478 reduces the first unknown quadratic coefficient to the sector of
`r` pairwise vertex-disjoint role edges, or `2r` distinct source
addresses.  This note gives a positive endpoint estimate and then tests
exactly what it does not prove.

1. The missing product is **uniformly integrable without a `2r`-th
   moment**.  If `p=r-1` and

   ```text
   alpha=p(r-1)/r=(r-1)^2/r,                         (0.2)
   ```

   then, on the `r` role blocks of `eta_(d+1)`,

   ```text
   sup_d E product_(i<r)|q_d(x_i)|^alpha < infinity. (0.3)
   ```

   This uses the product law of each omitted-role face and the already
   certified even moment `2r-2`, not the unknown moment `2r`.

2. If `c_B(x)=max(-B,min(x,B))` and

   ```text
   q_(d,B)^circ=c_B(q_d)-E c_B(q_d),                 (0.4)
   gamma=r-2-1/(r-1),                               (0.5)
   ```

   then the complete quadratic top coefficient satisfies

   ```text
   |E product_iq_d(x_i)
       -E product_iq_(d,B)^circ(x_i)|
    <=C_(r,h)B^(-gamma)+C_(r,h)B^(-r(r-2)).         (0.6)
   ```

   Thus the endpoint is a uniformly bounded moving core plus an explicit
   tail.  Taking `B=N^kappa` makes the first error
   `O(N^(-kappa gamma))`, an actual depth-decaying estimate.  A global
   product cutoff has the sharper ledger

   ```text
   E[Z_d 1_(Z_d>L)]
    <=C_(r,h)L^(-(r-3+1/r)),
   Z_d=product_i|q_d(x_i)|.                          (0.7)
   ```

3. Consequently every subsequential endpoint defect passes to a genuine
   weak-limit coupling: all proper faces are product, and the product
   observable passes to the limit.  There is no hidden loss of mass at
   infinity and no moving-observable gap in this passage.

4. Even adding Gaussian marginals and the natural smoothing identity is
   not enough.  A symmetric probability density on `R^r` is constructed
   which has

   ```text
   every proper marginal = standard Gaussian product,
   r^(-1/2)sum_iX_i   = standard Gaussian in law,    (0.8)
   E product_i(X_i^2-1) !=0,                         (0.9)
   ```

   while **every polynomial moment of total degree at most `2r-1`** is
   exactly the iid Gaussian moment.  It also obeys the scalar zero-face
   regression

   ```text
   E[(r^(-1/2)sum_iX_i)^2-1 | X_j]
      =r^(-1)(X_j^2-1).                              (0.10)
   ```

   Centered bounded Lipschitz clips of `X^2-1` retain the nonzero top
   coefficient.  Thus truncation, proper faces, marginal Gaussianization,
   one-step Gaussian smoothing, all `2r-1` moment data, and scalar
   quadratic regression still do not force the bounded core to decay.

The Gaussian construction is an implication stress, not a claimed
one-`T` hierarchy.  An abstract recursive block realization is recorded
and then explicitly rejected as a physical counterexample: it does not
establish the R-151 forward/adjoint cochannel identities or R-172's
arbitrary-function off-axis theorem.  The remaining input must retain
chronological one-generator origin.

---

## 1. A complement-face Holder lemma

The following lemma is independent of the hierarchy.

### Lemma 1.1 (proper-face product integrability)

Let `rho` be a probability law on

```text
Omega_0 times ... times Omega_(r-1)                  (1.1)
```

such that, for every `j`, the marginal omitting coordinate `j` is the
product of its `r-1` one-coordinate marginals.  Let

```text
p>r/(r-1),
alpha=p(r-1)/r>1,
X_i in L^p(rho_i),
Q=max_i||X_i||_p.                                   (1.2)
```

For `Z=product_i|X_i|`,

```text
E_rho Z^alpha
 <=(1/r)sum_(j<r)product_(i!=j)||X_i||_p^p
 <=Q^(p(r-1)).                                      (1.3)
```

Consequently

```text
E[Z 1_(Z>L)]<=Q^(p(r-1))L^(-(alpha-1)).             (1.4)
```

#### Proof

For

```text
Y_j=product_(i!=j)|X_i|^p,
```

one has the pointwise identity

```text
product_(j<r)Y_j^(1/r)=Z^(p(r-1)/r)=Z^alpha.        (1.5)
```

Arithmetic--geometric mean gives `Z^alpha<=(1/r)sum_jY_j`.
The expectation of `Y_j` factors because it uses the proper face omitting
`j`.  This proves (1.3).  On `{Z>L}`, `Z<=L^(1-alpha)Z^alpha`, which proves
(1.4).  QED.

No coordinate is fixed while another moves in this proof.  The `X_i` may
depend arbitrarily on a depth, a row parameter, or an address, provided
their `L^p` bounds are uniform and the displayed proper-face law is the
actual law at that parameter.

### Lemma 1.2 (centered coordinate clipping)

In Lemma 1.1 suppose additionally that `EX_i=0`.  Put

```text
c_B(x)=sgn(x)min(|x|,B),
m_(i,B)=E c_B(X_i),
X_(i,B)^circ=c_B(X_i)-m_(i,B),                       (1.6)
gamma=p-r/(r-1)>0.                                  (1.7)
```

Then

```text
|E product_iX_i-E product_iX_(i,B)^circ|
 <=Q^r(rQ^p)^((alpha-1)/alpha)B^(-gamma)
   +Q^(pr)B^(-r(p-1)).                              (1.8)
```

#### Proof

Because clipping preserves signs and decreases absolute values,

```text
|product_iX_i-product_ic_B(X_i)|
 <=Z 1_(max_i|X_i|>B).                              (1.9)
```

Holder with exponents `alpha` and `alpha/(alpha-1)`, (1.3), the union
bound, and Markov give

```text
E[Z 1_(max_i|X_i|>B)]
 <=Q^r [sum_iP(|X_i|>B)]^((alpha-1)/alpha)
 <=Q^r(rQ^p)^((alpha-1)/alpha)
       B^(-p(alpha-1)/alpha).                       (1.10)
```

Since `p(alpha-1)/alpha=p-r/(r-1)=gamma`, this is the first term in
(1.8).  Centering costs

```text
|m_(i,B)|
 =|E(c_B(X_i)-X_i)|
 <=E|X_i|1_(|X_i|>B)
 <=Q^pB^(-(p-1)).                                   (1.11)
```

Finally proper-face productness gives the exact cancellation

```text
E product_i(c_B(X_i)-m_(i,B))
 =E product_ic_B(X_i)-product_im_(i,B).              (1.12)
```

Indeed every other term in the expansion contains a nonempty proper
family of centered coordinate functions, whose expectation factors to
zero.  Equations (1.10)--(1.12) prove (1.8).  QED.

The two decay exponents should not be confused.  For the physical choice
`p=r-1`,

```text
alpha-1=r-3+1/r,
gamma=r-2-1/(r-1).                                  (1.13)
```

The first is the global product-tail exponent; the second is the
coordinate-clipping exponent.

---

## 2. Application to the physical quadratic endpoint

Every proper family of the `r` blocks of `eta_(d+1)` has law equal to the
corresponding product of copies of `eta_d`.  R-446 gives the Gaussian
moment limit, hence a uniform bound, at the even degree `2r-2`.  Therefore

```text
H_(r,h):=sup_d||S_d||_(2r-2)<infinity.               (2.1)
```

With `p=r-1`,

```text
Q_(r,h):=sup_d||q_d||_p
 <=H_(r,h)^2+sigma^2<infinity.                       (2.2)
```

Lemmas 1.1--1.2 now prove (0.3), (0.6), and (0.7), with completely
explicit constants obtained by replacing `Q` with `Q_(r,h)` in
(1.3), (1.4), and (1.8).

This does not invoke the signed `2r-1` moment as an absolute moment.  The
even `2r-2` moment is enough.  It also does not infer a `2r` moment of
`S_d`; only the special all-role product is controlled, using its proper
faces.

R-457 writes

```text
q_d=q_d^(1)+q_d^(2),
||q_d^(1)||_2=O_(h)(N^(-1/2)),                       (2.3)
```

where `q_d^(2)` is the flat unordered-pair sector.  Contractivity of the
top form gives

```text
K_d
 =Delta_(eta_(d+1))(q_d^(2),...,q_d^(2))
   +O_(r,h)(N^(-1/2)).                              (2.4)
```

R-478 makes every repeated-address sector in (2.4) tend to zero.  Since

```text
(2/N)^r M^(r/2)
 =[2(1-N^(-1))]^(r/2),                              (2.5)
```

the sole `v=2r` coefficient differs from `K_d` only by the bounded
nonzero scalar in (2.5) and certified `o(1)` remainders.  Thus (0.6)
really is a truncation of the sole R-478 endpoint, not of an unrelated
`2r`-th moment.

For any `kappa>0`, choosing `B=N^kappa` in (1.8) yields

```text
K_d
 =E product_iq_(d,N^kappa)^circ(x_i)
  +O_(r,h)(N^(-kappa gamma))
  +O_(r,h)(N^(-kappa r(r-2)))                       (2.6)
```

before the already certified `o(1)` incidence remainder is restored.
The clipped observables in (2.6) are moving and their deterministic bound
grows as `N^kappa`; (2.6) does not license applying qualitative mixing
uniformly to them.

### Proposition 2.1 (weak-limit passage has no tail gap)

Let `rho_d` be the law of `(q_d(x_0),...,q_d(x_(r-1)))` under
`eta_(d+1)`.  Every subsequence has a further weakly convergent subsequence
`rho_(d_n)->rho`, after also passing the one-coordinate marginal to a law
`tau`.  Then

```text
rho_I=tau^(tensor |I|)             for every I proper [r],   (2.7)
```

and

```text
lim_n int product_ix_i d rho_(d_n)
 =int product_ix_i d rho.                             (2.8)
```

#### Proof

The uniform `L^p`, `p>1`, marginal bound gives tightness.  Proper-face
identities pass to weak limits first on bounded continuous rectangles and
then by a monotone class argument, proving (2.7).  Lemma 1.1 gives a
uniform `L^alpha`, `alpha>1`, bound for the product.  Hence the products
are uniformly integrable, so bounded continuous clipping followed by
`B->infinity` proves (2.8).  QED.

If an independent argument made the marginal law of `S_d` Gaussian, then
`tau` in Proposition 2.1 would be the law of `G^2-sigma^2`.  Section 3
shows that even this stronger conclusion would not, by itself, make
(2.8) zero.

---

## 3. A compact Gaussian perturbation preserving the smoothing law

Let

```text
varphi_r(x)=product_(i<r)(2pi)^(-1/2)exp(-x_i^2/2)             (3.1)
```

be the iid standard Gaussian density.  On smooth functions put

```text
D=partial_0...partial_(r-1),
L=sum_i partial_i^2-(1/r)(sum_i partial_i)^2.         (3.2)
```

The operator `L` is the Euclidean Laplacian tangent to the hyperplanes
`sum_ix_i=constant`; both `D` and `L` commute with coordinate
permutations.

Let

```text
Q(x)=product_i(x_i^2-1),
H(x)=LDQ(x)
 =-(2^(r+1)/r)sum_(i<j)product_(k!=i,j)x_k.          (3.3)
```

Thus `H` is a nonzero symmetric homogeneous polynomial of degree `r-2`.
Choose a nonnegative permutation-invariant
`chi in C_c^infinity(R^r)` which is positive on an open ball.  In
`L2(chi dx)`, let `V` be the finite-dimensional space of polynomials of
total degree at most `r-3`, and let `P_V` be orthogonal projection onto
`V`.  Set

```text
R=H-P_VH,                 Phi=chi R,
g=LD Phi.                                             (3.4)
```

Permutation invariance makes `R,Phi,g` symmetric.  Since a nonzero
homogeneous polynomial of degree `r-2` cannot agree on an open set with a
polynomial of degree at most `r-3`,

```text
int Phi(x)A(x)dx=0       (deg A<=r-3),
int Phi(x)H(x)dx=||R||_(L2(chi dx))^2>0.             (3.5)
```

### Proposition 3.1 (Gaussian proper faces, smoothing, and first defect)

There is `epsilon_0>0` such that, for every
`0<|epsilon|<=epsilon_0`, with either sign chosen, the density

```text
f_epsilon(x)=varphi_r(x)+epsilon g(x)                (3.6)
```

is a symmetric probability density.  Its law `rho_epsilon` has the
following properties.

```text
(a) every proper coordinate marginal is iid Gaussian;
(b) Y=r^(-1/2)sum_iX_i is standard Gaussian;
(c) every joint polynomial moment of total degree <=2r-1
    is the iid Gaussian moment;
(d) E_rho product_i(X_i^2-1)
    =epsilon(-1)^r||R||_(L2(chi dx))^2 !=0.          (3.7)
```

#### Proof

The function `g` has compact support.  On that compact set `varphi_r` has
a positive minimum.  Hence

```text
epsilon_0=(1/2)min_(supp g)varphi_r/||g||_infinity  (3.8)
```

(with the trivial zero denominator excluded by (3.5)) makes (3.6)
nonnegative; outside `supp g` it equals `varphi_r`.  Since `D` contains
`partial_j` for every `j`, integrating `g` in any one coordinate gives
zero.  This proves total mass one and every proper-marginal assertion.

For a smooth compactly supported `F` of one variable,

```text
int F(r^(-1/2)sum_ix_i)g(x)dx
 =int L[F(r^(-1/2)sum_ix_i)] D Phi(x)dx=0,           (3.9)
```

because `L` kills every function of the normal coordinate `sum_ix_i`.
Approximation proves equality of the whole pushforward law, giving (b).

For a polynomial `P` of degree at most `2r-1`, integration by parts gives

```text
int P g dx=(-1)^r int Phi LDP dx.                   (3.10)
```

If `P` omits a coordinate, `DP=0`; otherwise `LDP` has degree at most
`(2r-1)-r-2=r-3`.  Equation (3.5) proves (c).  Taking `P=Q`, (3.3),
(3.5), and (3.10) prove (d).  QED.

### Proposition 3.2 (exact quadratic regression)

For every `j<r`, under `rho_epsilon`,

```text
E[Y^2-1 | X_j]=r^(-1)(X_j^2-1).                    (3.11)
```

#### Proof

Expand `Y^2`.  Every marginal involving `X_j` and at most two other
coordinates is iid Gaussian, because it is proper (`r>=5`).  Therefore,
conditionally on `X_j`,

```text
E X_i=0,
E X_i^2=1,
E X_iX_k=0                 (i,k distinct from j).   (3.12)
```

Substitution into the expansion gives

```text
E[Y^2|X_j]=r^(-1)(X_j^2+r-1),                       (3.13)
```

which is (3.11).  QED.

### Proposition 3.3 (the bounded Lipschitz core survives)

Let

```text
a_B(x)=c_B(x^2-1)-int c_B(t^2-1)d gamma(t).          (3.14)
```

For every sufficiently large finite `B`, `a_B` is bounded and is a
Lipschitz function of `x^2-1`, while

```text
E_(rho_epsilon)product_ia_B(X_i)
 =epsilon(-1)^r||R||_(L2(chi dx))^2 !=0.            (3.15)
```

#### Proof

Choose `B` larger than `max_(x in supp g,i)|x_i^2-1|`.  On `supp g`,
`c_B(x_i^2-1)=x_i^2-1`.  Subtracting the scalar mean in (3.14) only adds
terms which omit at least one coordinate.  Every such term integrates
against `g` to zero.  The product-Gaussian part of (3.15) is zero because
each `a_B` is centered.  The perturbation part is therefore exactly the
quantity in Proposition 3.1(d).  QED.

This proposition is the promised audit of the moving core.  Even a fixed
finite clipping level, Gaussian marginals, exact Gaussian smoothing, and
the complete lower-moment ledger permit a nonzero quadratic endpoint.

---

## 4. Recursive block realization and the origin identities it misses

The stress can be made recursively self-similar as a probability
hierarchy, which clarifies both its strength and its limitation.  Disintegrate
`rho_epsilon` over

```text
Y=r^(-1/2)sum_iX_i:
rho_epsilon(dx)=int gamma(dy)rho_y(dx),               (4.1)
```

where `rho_y` is supported on `sum_ix_i=sqrt(r)y`.  Starting with
`eta_0=gamma`, suppose `eta_d` on `r^d` leaves has normalized leaf sum
`R_d` of law `gamma`, and disintegrate it as

```text
eta_d(dz)=int gamma(dx)kappa_(d,x)(dz),
R_d(z)=x.                                            (4.2)
```

Define `eta_(d+1)` by sampling `y`, then child sums
`(x_i)` from `rho_y`, and, conditionally on `(x_i)`, sampling the `r`
depth-`d` child blocks independently from `kappa_(d,x_i)`.

This construction has the exact properties

```text
each block marginal is eta_d;
every proper family of newest blocks is product;
R_(d+1)=r^(-1/2)sum_iR_d(block i)=y ~gamma;
every family of fewer than r leaves is iid Gaussian.           (4.3)
```

The last assertion follows by induction, grouping the selected leaves by
their newest block.  Algebraically,

```text
R_d^2-1
 =N^(-1)sum_u(Z_u^2-1)+(2/N)sum_(u<v)Z_uZ_v,         (4.4)
```

and pairwise independence gives the exact one-cell norm `sqrt(2/N)` and
pair-flat norm `sqrt(2(1-N^(-1)))`.  At every newest block row,

```text
E product_i(R_d(block i)^2-1)
 =E_(rho_epsilon)product_i(X_i^2-1) !=0.             (4.5)
```

Moreover Proposition 3.2 gives the scalar old-block regression

```text
E[R_(d+1)^2-1 | complete block j]
 =r^(-1)(R_d(block j)^2-1).                         (4.6)
```

Thus Gaussian marginal laws, proper newest slabs, pair diffuseness, and
the complete scalar R-468 covariance/regression ledger can coexist with a
constant quadratic endpoint in an abstract recursive hierarchy.

This is **not** a physical counterexample.  The recursive kernel has not
been shown to obey either R-151 identity

```text
C_(d+1)J=J^(tensor(r-1))C_d,
J^*(tensor(r-1))C_(d+1)=C_dJ^*,                    (4.7)
```

on arbitrary observables.  In the tree, conditioning a zero subblock of
the target against the complete remote blocks first passes through the
parent-sum kernel `rho_y`; embedding the lower cochannel on the right of
(4.7) instead observes zero subblocks in every remote block.  These are
different Markov compositions absent a new medial/commuting identity.

Nor does (4.3) prove R-172's arbitrary-function statement that an
`r`-leaf set with two nonconstant address letters has product law.  At
depth two, one leaf from each newest block has correlation

```text
E_(rho_epsilon)product_i A_i(X_i),
A_i(x)=E[f_i(leaf)|R_1=x],                           (4.8)
```

and proper newest-block marginals do not kill this full top form.  The
moment matching in Proposition 3.1 controls one-level polynomial tests;
it does not imply that the conditional responses `A_i` in (4.8) are
polynomials, and it gives no arbitrary-bounded-function product law.
Declaring (4.8) zero would assume precisely the missing axis/origin
theorem.

Finally there is no distinguished mixing automorphism, graph row, or
chronological ordered limit in (4.1)--(4.2).  The construction is therefore
an exact stress for all the explicitly listed distributional and scalar
identities, and no more.

---

## 5. Randomization, leave-one-out, and uniformity audit

1. **Uniformity actually obtained.**  Lemmas 1.1--1.2 are uniform over
   every moving family with a common `L^p` bound.  No row test is frozen,
   and no qualitative mixing theorem is invoked.  Proposition 2.1 uses
   this uniformity to pass the endpoint product through a joint weak
   limit.

2. **Uniformity not obtained.**  With `B=N^kappa`, the clipped tests have
   `L-infinity` norm growing as `N^kappa`.  Twofold mixing is never uniform
   on such moving balls; even a fixed `L-infinity` ball permits the second
   test to track a translate of the first.  Thus (2.6) cannot be followed
   by an unquantified mixing step.

3. **Leave-one-out posterior.**  Conditioning the product of `r-1`
   quadratic roles on the omitted role gives a moving posterior with a
   uniform `L^p` bound, because the remote proper face is a product and
   conditional expectation is an `L^p` contraction.  The Gaussian stress
   has a nonzero such posterior while satisfying (0.10); scalar
   leave-one-out regression therefore does not annihilate the full
   posterior.

4. **Random role permutations.**  The law `rho_epsilon` and the integrand
   in (0.9) are permutation invariant.  Randomizing roles leaves the
   defect unchanged.  Address-sign or matching averages control
   nontrivial Walsh/isotypic components, but the flat all-plus coefficient
   is the trivial component isolated in R-483/R-479.  The present symmetric
   stress lives in that same surviving component.

5. **Moment audit.**  Odd raw moment bounds are not treated as absolute
   moments.  Physical uniform integrability uses only the certified even
   moment `2r-2`.  Conversely Proposition 3.1 matches every polynomial
   moment through total degree `2r-1` exactly, so its defect is genuinely
   first visible at degree `2r`.

6. **Chronology audit.**  All physical conclusions in Sections 1--2 are
   statements inside the already constructed finite-depth joining; no two
   row limits are exchanged.  Sections 3--4 are explicitly abstract
   probability stresses and are not inserted into a use of mixing or a
   physical graph limit.

## 6. Registered verdict

The sole R-478 endpoint has no tail or weak-limit compactness obstruction:
it is uniformly approximable by centered bounded clips with the quantified
errors (0.6)--(0.7).  What remains is a bounded, uniformly integrable,
pure-`r` moving coupling.

The compact Gaussian perturbation proves that proper faces, all lower
moments, Gaussian marginalization, preservation of the normalized-sum
law, scalar quadratic regression, clipping, and permutation symmetry do
not force this core to vanish.  A closing estimate must use an additional
one-`T` chronological identity on the complete top coupling--for example
a genuine pair-sector analogue of R-151/R-172--not merely stronger
truncation or uniform `2r-1` moment bookkeeping.
