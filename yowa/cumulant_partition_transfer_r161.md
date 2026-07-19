# R-161: cumulant partition transfer, the sharp coefficient gap, and the collision sectors

## 0. Scope and verdict

Fix a least failed order `r>=3`.  Thus `T` mixes at every order smaller
than `r`, and after the homogeneous reduction of R-141 there are one fixed
centered balanced sign `f`, a separated marked row

```text
p(m)=(p_0(m),...,p_(r-1)(m)),
```

and a nonzero cluster coefficient

```text
Phi=lim_m kappa_r(U^(p_0(m))f,...,U^(p_(r-1)(m))f).
```

This note audits the proposed cumulant amplification obtained from

```text
B_m=sum_i c_i U^(p_i(m)).
```

There are three conclusions.

1. At one scale the exact formula is

   ```text
   kappa_r(B_m f) -> a K+b Phi,
   a=sum_i c_i^r,             b=r! product_i c_i,
   K=kappa_r(f,...,f).
   ```

   The variance multiplier is `v=sum_i c_i^2`.
2. After variance normalization, the two coefficients obey the sharp
   gap estimate

   ```text
   |beta| <= C_r(1-|alpha|),
   alpha=a/v^(r/2),   beta=b/v^(r/2),
   C_r=r!/(r^(r/2)-r).                              (0.1)
   ```

   In particular a two-sector Jordan recurrence cannot create an
   unbounded standardized cumulant at spectral radius one.
3. Before the dynamic origin is used, the exact alphabet consists of all
   maps `[r]->[r]`, not only constants and permutations.  The R-109
   proper-product **innermost** slabs first give the triangular transfer

   ```text
   L_c=alpha I+H_c+beta M,                           (0.2)
   ```

   where `H_c` contains intermediate-image maps and `M` averages
   permutations.  R-172 then combines the same-source outer recursion with
   R-151's face reduction.  After constant coordinates are deleted, every
   word with more than one nonconstant letter vanishes.  Thus the only
   sectors are the all-constant sector `K` and the axis sectors with one
   permutation, of value `Phi`.  Consequently the exact depth-`d` formula
   is

   ```text
   K_d=(product_q alpha_q)K
       +Phi sum_q beta_q product_(ell!=q)alpha_ell.   (0.2a)
   ```

The all-depth tensor parity code supplies a mandatory static audit.  At
`r=3` its exact standardized depth-`d` cumulant is

```text
rho sum_(q=1)^d beta_q product_(ell!=q) alpha_ell,   (0.3)
```

and hence is uniformly bounded by (0.1).  The dynamic sector theorem shows
that the actual ordered hierarchy has the same axis-only scalar ledger,
although the tensor code still does not realize the same-source graph
recursion as a probability system.  Thus the exact dynamic information
closes the collision ledger but still does not turn this bounded identity
into a contradiction.

---

## 1. Cumulant conventions and the least-order input

For bounded random variables, write

```text
kappa_r(X_0,...,X_(r-1))
 =sum_(pi in Pi_r)(-1)^(|pi|-1)(|pi|-1)!
       product_(A in pi) E product_(j in A)X_j.       (1.1)
```

It is symmetric and multilinear, invariant under a common Koopman
translate, and zero when its arguments split into two nonempty independent
families.  If `||X_j||_infinity<=L`, then

```text
|kappa_r(X_0,...,X_(r-1))| <= D_r L^r,
D_r=sum_(pi in Pi_r)(|pi|-1)!.                       (1.2)
```

At a least failed order, all proper separated subtuples converge to the
product law.  Consequently the top cumulant and the top centered moment
have the same limit.  After R-141 we may and do take the same balanced sign
in every role.  No sign or ordering assumption is made on the integers
`p_i(m)`.

---

## 2. The exact one-scale ledger

Put

```text
K=kappa_r(f,...,f),
B_m f=sum_(i=0)^(r-1)c_i U^(p_i(m))f.                (2.1)
```

Multilinearity gives a sum indexed by maps
`theta:[r]->[r]`:

```text
kappa_r(B_m f)
 =sum_theta product_(j in [r])c_(theta(j))
    kappa_r(U^(p_(theta(0))(m))f,...,
            U^(p_(theta(r-1))(m))f).                 (2.2)
```

Classify a map by `k=|im theta|`.

* If `k=1`, common-translate invariance gives `K`.  Summing the constant
  maps gives `a K`, where `a=sum_i c_i^r`.
* If `2<=k<=r-1`, the `k` distinct sites converge jointly to independent
  copies, because mixing is known at order `k`.  The arguments therefore
  split into independent nonempty site groups and their joint cumulant
  tends to zero.
* If `k=r`, `theta` is a permutation.  Symmetry of the cumulant makes every
  one of the `r!` limits equal to `Phi`; every coefficient is
  `product_i c_i`.

Thus

```text
lim_m kappa_r(B_m f)=aK+bPhi,
a=sum_i c_i^r,       b=r! product_i c_i.             (2.3)
```

Twofold mixing gives, independently,

```text
lim_m ||B_m f||_2^2=v||f||_2^2,
v=sum_i c_i^2.                                      (2.4)
```

Indeed all cross inner products have time difference tending to infinity.
For `v>0`, set

```text
d_i=c_i/sqrt(v),
alpha=sum_i d_i^r,
beta=r! product_i d_i.                              (2.5)
```

The variance-normalized one-step formula is `alpha K+beta Phi`.

---

## 3. A sharp power-gap inequality

The coefficient estimate rests on the following homogeneous inequality.

### Lemma 3.1 (sharp `l_2`--`l_r` product gap)

For every integer `r>=3` and all `x_0,...,x_(r-1)>=0`,

```text
(sum_i x_i^2)^(r/2)
 >=sum_i x_i^r+(r^(r/2)-r) product_i x_i.            (3.1)
```

The product coefficient is sharp.  Equality occurs when all `x_i` are
equal and, on the boundary, when at most one is nonzero.

#### Proof

Write `p=r/2` and `C=r^p-r`.  By homogeneity normalize
`sum_i x_i^2=1` and maximize

```text
F(x)=sum_i x_i^r+C product_i x_i                    (3.2)
```

on the nonnegative sphere.  On its boundary the product is zero and
`sum_i x_i^r<=1` by monotonicity of finite-dimensional norms.

At an interior critical point, with `P=product_i x_i`, Lagrange
multipliers give

```text
r x_i^r+CP=2 lambda x_i^2.                           (3.3)
```

In `y=x_i^2`, all coordinates are positive zeros of the strictly convex
function

```text
h(y)=r y^p-2 lambda y+CP.                            (3.4)
```

Hence there are at most two coordinate values.  It remains to prove, for
`1<=k<=r-1`, `ell=r-k`, and `t>=0`,

```text
k t^r+ell+C t^k <=(k t^2+ell)^p.                    (3.5)
```

This includes the one-value case `t=1`.  For `t>0`, define the logarithm
of the right/left ratio

```text
G_k(t)=log ((k t^2+ell)^p/(k t^r+ell+C t^k)).        (3.6)
```

A direct differentiation, with no estimate, yields

```text
sign G_k'(t)=sign(C-R_k(t))            for t>1,
R_k(t)=r t^(2-k)(t^(r-2)-1)/(t^2-1).                 (3.7)
```

The continuous value at one is

```text
R_k(1)=r(r-2)/2<C.                                   (3.8)
```

For `r>=4`, put `a=(r-2)/2>=1` and `u=log(t^2)`.  Apart from the constant
factor `r`,

```text
R_k(t)=exp((2-k)u/2)(exp(au)-1)/(exp(u)-1).           (3.9)
```

The derivative of its logarithmic derivative is

```text
(1/4)(csch^2(u/2)-a^2 csch^2(au/2))>=0,              (3.10)
```

because `sinh(az)>=a sinh(z)` for `a>=1`, `z>=0`.
Thus `R_k` is either monotone or first decreases and then increases.  Since
it starts strictly below `C`, the equation `R_k=C` has at most one solution
on `[1,infinity)`.  By (3.7), `G_k` is therefore either nondecreasing, or
first increases and then decreases.  Its minimum is attained at an
endpoint, and

```text
G_k(1)=0,
lim_(t->infinity)G_k(t)=(p-1)log k>=0.               (3.11)
```

For `r=3`, the two possibilities are explicit:

```text
R_1(t)=3t/(t+1),       R_2(t)=3/(t+1),               (3.12)
```

and the same endpoint argument applies.  Finally,

```text
G_k(t)=G_(r-k)(1/t),                                  (3.13)
```

so (3.5) also holds for `0<t<1`; the endpoints follow by continuity.
This proves (3.1).  Equality at the equal vector proves sharpness of `C`.
QED.

### Corollary 3.2 (sharp coefficient gap)

For the coefficients in (2.5),

```text
|beta| <= C_r(1-|alpha|),
C_r=r!/(r^(r/2)-r).                                  (3.14)
```

#### Proof

Apply (3.1) to `x_i=|c_i|`.  With `D=v^(r/2)`,

```text
D-sum_i |c_i|^r
 >=(r^(r/2)-r) product_i|c_i|.                       (3.15)
```

Also `|a|<=sum_i|c_i|^r`.  Divide (3.15) by `D` and multiply by `r!`.
Equality of the constant is attained when all `|c_i|` are equal and their
signs make `|a|=sum_i|c_i|^r`.  QED.

In particular, `|alpha|=1` forces `beta=0`; in fact then at most one
coefficient is nonzero.

---

## 4. Why the tempting two-by-two Jordan block is harmless

Suppose, only for this paragraph, that a proposed argument really produced
the closed triangular recursion

```text
phi_n=alpha_n phi_(n-1),
k_n=alpha_n k_(n-1)+beta_n phi_(n-1).                (4.1)
```

Put `a_n=|alpha_n|`.  Formula (3.14) gives

```text
|sum_(j=1)^d beta_j product_(ell!=j)alpha_ell|
 <=C_r sum_j(1-a_j)product_(ell!=j)a_ell
 <=C_r(1-product_j a_j).                             (4.2)
```

The middle sum is the probability of exactly one failure in independent
Bernoulli trials of success probabilities `a_j`, and the last expression
is the probability of at least one failure.  Thus even the false closed
Jordan model has no unbounded injection at its unit spectral boundary.

The real defect of (4.1), however, is closure, not the coefficient bound.

---

## 5. The full equality-pattern sector field

For every fixed `d`, form the sum grid

```text
Z_u^(m_1,...,m_d)
 =T^(sum_(q=1)^d p_(u_q)(m_q))x,
u=(u_1,...,u_d) in [r]^d.                            (5.1)
```

Take the legitimate ordered cluster limits and a projectively consistent
subsequence as in R-104/R-109; call the resulting law `eta_d`.  We order the
coordinates **outermost to innermost**, exactly as in R-109.  Thus in a word
`Theta=(theta_1,...,theta_d)`, `theta_d` is the innermost letter.  No two
weak limits are interchanged here.

Let

```text
E_r={theta: [r]->[r]}.                               (5.2)
```

For a word `Theta=(theta_1,...,theta_d) in E_r^d`, define the sector

```text
C(Theta)=kappa_(eta_d)(
 f(Z_(theta_1(j),...,theta_d(j))):j in [r]).          (5.3)
```

Repeated cells remain repeated cumulant arguments.  Bound (1.2) makes
`C` a bounded field on the rooted `r^r`-ary tree.

If `iota_i` is the constant map with value `i`, then invariance under the
common translate in the new coordinate and projective face consistency
give the exact identity

```text
C(Theta iota_i)=C(Theta)       for every i.           (5.4)
```

This is the only universal collapse of a letter.

There is one further universal zero rule, coming from R-109 rather than
from face projectivity.  If the innermost letter `theta_d` has image size
between `2` and `r-1`, then the selected arguments split among a proper
family of innermost slabs.  Those slabs are independent copies of
`eta_(d-1)`.  The cumulant therefore splits into at least two independent
nonempty argument families and

```text
C(Theta theta)=0
 whenever 2<=|im theta|<=r-1.                         (5.4a)
```

More generally, every constant coordinate can be removed by the
corresponding coordinate-face law.  Hence, after all constant letters have
been deleted, every nonzero word must end in a permutation.  Its earlier,
outer letters may still be arbitrary maps.

For a coefficient vector `c`, put

```text
w_c(theta)=product_(j in [r])c_(theta(j))/v^(r/2),
(S_theta C)(Theta)=C(Theta theta),
L_c=sum_(theta in E_r)w_c(theta)S_theta.              (5.5)
```

For coefficient vectors `c^(1),...,c^(d)`, expand the normalized iterated
polynomial

```text
F_(m_1,...,m_d)
 =product_(q=1)^d [v_q^(-1/2)B_(m_q)^(q)] f.         (5.6)
```

Multilinearity gives, at finite scale, one map `theta_q` for every scale.
Passing through the already selected ordered cluster limits is a finite
sum, so

```text
lim_ordered kappa_r(F_(m_1,...,m_d))
 =(L_(c^(1)) ... L_(c^(d)) C)(empty).                (5.7)
```

Equation (5.7) is the fully quantified renormalization.  It includes every
equality pattern and is valid for step-dependent coefficients.

---

## 6. Constant, collision, and permutation operators

Split `E_r` into

```text
E_const={theta: |im theta|=1},
E_mid  ={theta: 2<=|im theta|<=r-1},
S_r    ={theta: |im theta|=r}.                       (6.1)
```

Using (5.4), define

```text
H_c=sum_(theta in E_mid)w_c(theta)S_theta,
M=(1/r!)sum_(sigma in S_r)S_sigma.                   (6.2)
```

Every permutation has weight `product_i c_i/v^(r/2)=beta/r!`.  Therefore

```text
L_c=alpha I+H_c+beta M.                              (6.3)
```

At the root, lower-order mixing proves

```text
C(iota_i)=K,
C(theta)=0                    (theta in E_mid),
C(sigma)=Phi                  (sigma in S_r).         (6.4)
```

In fact the stronger innermost-slab identity (5.4a) says

```text
H_c C=0                                               (6.4a)
```

as a function on every word.  Static slab consistency alone does **not**
delete collision letters at outer scales.  For example the formal term

```text
(H_c M C)(empty)
```

averages words whose outer letter is intermediate and whose innermost
letter is a permutation; (5.4a) by itself does not apply to the outer
letter.  R-172 uses the additional dynamic face-reduction identity of
R-151, valid after normalizing at any outer face, and proves instead

```text
C(theta_1,...,theta_d)=0
```

whenever, after constant coordinates are removed, the word has at least
two nonconstant letters.  In particular every `HM`, `M^2`, `H^2M`, and
longer collision/permutation word vanishes.  This conclusion cannot be
obtained by an illicit direct application of lower-order mixing to a
moving block; its proof uses the exact same-source graph recursion.

If `n_i=|theta^(-1)(i)|`, the individual collision coefficient is

```text
w_c(theta)=product_i c_i^(n_i)/v^(r/2),              (6.5)
```

and there are `r!/product_i n_i!` maps with a fixed ordered multiplicity
vector.  These are the promised nonlinear, step-dependent coefficients.
The right-shift operators do not commute in general, so neither do
`H_(c^(q))` and `M` on an arbitrary sector field.

---

## 7. The complete order-three calculation

For `r=3`, `E_3` consists of

```text
3 constant maps,
18 maps of multiplicity type (2,1,0),
6 permutations.                                    (7.1)
```

For distinct output roles `a,b` and an argument `u`, let
`theta_(a,b,u)` send `u` to `b` and the other two arguments to `a`.  Then

```text
H_c C(Theta)
 =v^(-3/2) sum_(a!=b)c_a^2 c_b sum_(u=0)^2
      C(Theta theta_(a,b,u)).                         (7.2)
```

For one fixed coefficient vector, (6.3)--(6.4) give

```text
K_1=alpha K+beta Phi.                                (7.3)
```

Before the dynamic face identity is inserted, the complete algebraic
depth-two expansion is

```text
K_2=alpha^2 K+2 alpha beta Phi
    +beta(H_c M C)(empty)
    +beta^2(M^2 C)(empty).                           (7.4)
```

Here the operator convention is outer-to-inner:
`(H_c M C)(empty)` has an outer `(2,1,0)` letter and an inner permutation.
The terms `H_c^2 C` and `M H_c C` vanish because their innermost
nonconstant letter is intermediate, by (6.4a).  The displayed collision
term is not killed by the innermost proper-slab law alone.  The pure permutation term
already contains six synchronized sectors.  Indeed,

```text
(M^2 C)(empty)
 =1/36 sum_(sigma,tau in S_3)C(sigma,tau)
 =1/6 sum_(pi in S_3)psi_pi,
psi_pi=C(id,pi).                                     (7.5)
```

The second equality relabels the three cumulant arguments and uses the
relative permutation `pi=tau sigma^(-1)`.  R-172's dynamic arbitrary-face
reduction gives

```text
(H_cMC)(empty)=0,            (M^2C)(empty)=0.          (7.6)
```

Therefore (7.4) reduces exactly to

```text
K_2=alpha^2K+2alpha beta Phi.                          (7.7)
```

For general `r`, the same argument gives (0.2a).  Equivalently, among `r`
distinct cells of `[r]^d`, a nonproduct top sector can occur only when the
cells form one coordinate-axis line.  The full map alphabet remains
necessary for the finite expansion, but the dynamic identities annihilate
every non-axis word after that expansion has been formed.

---

## 8. Triangular spectrum and the norm-one boundary

The proper-product law at the innermost scale makes the realizable sector
space triangular.  After constant faces have been deleted, a nonzero word
must end in a permutation.  Thus arbitrary words in the nonconstant
alphabet are not admissible sector fields: in operator notation one has

```text
H_c C(Theta)=0                                      (8.1)
```

for every prefix `Theta`.  The static innermost-slab rule leaves
`H_cMC(Theta)` undetermined, but R-172's dynamic face identity forces it,
and every other word with at least two nonconstant letters, to vanish as
well.  In particular, the tempting radial field

```text
C_z(Theta)=z^(number of nonconstant letters in Theta)
```

on the unrestricted rooted tree is inadmissible whenever `z!=0`, because
it assigns nonzero values to words whose innermost letter is an
intermediate-image map.  Its formal eigenvalue

```text
alpha+z gamma,
gamma=sum_(theta nonconstant)w_c(theta)
      =((sum_i c_i)^r-sum_i c_i^r)/v^(r/2),          (8.2)
```

therefore gives no realizable soft peripheral vector.  The bare
partition-transfer spectrum supplies none of the dynamic arbitrary-face
compatibility which reduces the actual sector field to constants and one
permutation letter.

At the genuine scalar boundary `|alpha|=1`, Corollary 3.2 forces
`beta=0`, and the equality case of Lemma 3.1 leaves only one nonzero
coefficient, so all collision weights vanish as well.  There is no
constant/permutation Jordan block at that endpoint.

Variance normalization also supplies no a priori bound on the `r`th
cumulant.  Centered two-point laws with probability `epsilon` at a value of
order `epsilon^(-1/2)` have variance one and `r`th moments of order
`epsilon^(1-r/2)`.  In the dynamical polynomial, the elementary bound is

```text
||F_(m_1,...,m_d)||_infinity
 <=||f||_infinity product_q
       (sum_i|c_i^(q)|/sqrt(v_q)),                    (8.3)
```

which itself grows with depth.  An unbounded standardized cumulant would
therefore not be a contradiction without an additional uniform-integrability
or norm-one mechanism.

---

## 9. Mandatory tensor-code audit at order three

Take `r=3` and the R-104 tensor code

```text
W={x in F_2^3:sum_i x_i=0},
K_d=W^(tensor d).                                    (9.1)
```

Let `H` be Haar on the corresponding sign code and multiply it by the iid
biased cell field as in R-104, obtaining signs `X_v` such that

* every axis line has noisy-parity law with coefficient `rho`;
* every set of fewer than three cells is iid fair;
* all proper-slab and projective identities hold at every depth.

For centered fair signs, `kappa_3(X,Y,Z)=E XYZ`.  If the selected multiset
contains fewer than three distinct cells, independence of the distinct
cell signs (or oddness for one cell) makes this cumulant zero.  If it has
three distinct cells, its expectation is the Fourier character of that
three-cell incidence vector.

The dual of `W^(tensor d)` is generated by the axis-line incidence vectors,
and its weight-three words are exactly the axis lines.  Here is a short
classification proof.  On the two-dimensional space `W`, let
`ell_0,ell_1,ell_2` be the three coordinate functionals.  They are nonzero,
pairwise distinct, and

```text
ell_0+ell_1+ell_2=0.                                 (9.2a)
```

Evaluation at a cell `u` of `W^(tensor d)` is the nonzero decomposable
functional `ell_(u_1) tensor ... tensor ell_(u_d)`.  A three-cell incidence
word is dual exactly when the three corresponding decomposable functionals
sum to zero.  The sum of two nonzero decomposable tensors is decomposable
only if the two tensors are proportional in every factor but at most one
(flatten in any two factors in which both pairs are independent to obtain
a rank-two matrix).  Over `F_2` proportional nonzero factors are equal.
Thus the first two cells differ in exactly one coordinate, and (9.2a)
forces the third cell to have the remaining label in that coordinate and
the same labels elsewhere.  The cells are precisely one axis line.

Consequently

```text
C(theta_1,...,theta_d)=rho                           (9.2)
```

exactly when the three selected cells form one axis line.  In word
language, exactly one `theta_q` is a permutation and all other letters are
constant.  Every other sector is zero.  Hence, for step-dependent
coefficient vectors,

```text
K_d=rho sum_(q=1)^d beta_q product_(ell!=q)alpha_ell. (9.3)
```

For constant coefficients this is

```text
K_d=d rho beta alpha^(d-1).                          (9.4)
```

Using Corollary 3.2 as in (4.2),

```text
|K_d|<=|rho| C_3(1-product_q|alpha_q|)<=C_3.         (9.5)
```

Thus the exact all-depth static code realizes the purported Jordan signal
without any divergence.  It is also an explicit check that permutation
transversals at depth at least two need not reproduce the original top
coefficient.

This model fails one precise hypothesis of the cyclic problem.  Its iid
time lift has a Bernoulli diagonal system; separated graph clusters of that
system are product laws, not the nonproduct next tensor-code level.  It
therefore does **not** satisfy R-109's dynamic equality saying that
`eta_(d+1)` is the same marked off-diagonal graph cluster of
`(Omega_d,eta_d,S_d)`.  Any successful cumulant amplification must use that
dynamic tag in a way not encoded by (5.4)--(6.4).

---

## 10. Arbitrary order, signs, indicators, and signed times

The transfer formula (5.7), the multiplicity ledger (6.5), and the sharp
gap (3.14) hold for every integer `r>=3`.  Nothing in their proofs assumes
positive or ordered times.  A common time shift normalizes one marked time
to zero; invertibility allows negative exponents, and every use of mixing
depends only on pairwise differences.

If the original failure is stated for measurable sets, center their
indicators.  At a least failed order every proper centered term vanishes,
so one obtains a nonzero bounded multilinear top cumulant.  R-141 then
passes, on a mixing cyclic root and an independent Bernoulli sign lift, to
one fixed balanced sign without changing the ordinary separated
coefficient.  Thus the homogeneous sign setup used above loses no generality
for a contradiction argument.

Conversely, any eventual vanishing theorem for bounded observables extends
to all measurable sets by

```text
|mu(intersection_i T^(-n_i)A_i)
 -mu(intersection_i T^(-n_i)A_i')|
 <=sum_i mu(A_i triangle A_i'),                       (10.1)
```

uniformly in every moving tuple.  No rate of mixing or special generating
algebra is hidden here.

---

## 11. Exact frontier

The strongest surviving statements are the one-step formula (2.3), the
sharp gap (3.14), the complete partition transfer (5.7)/(6.3), and R-172's
dynamic one-axis sector theorem.  The latter annihilates every collision
or multi-permutation descendant, including the entire former `HM`
frontier.

R-169 first regrouped the descendants by their rightmost permutation and
obtained

```text
(product_q alpha_q)K
 +sum_q beta_q(product_(ell>q)alpha_ell)Psi_q,
|Psi_q|<=1.
```

R-172 sharpens this to

```text
Psi_q=Phi product_(ell<q)alpha_ell,
```

which is precisely (0.2a).  The sharp coefficient gap still telescopes to
a depth-uniform bound.  Thus even the fully dynamic collision elimination
does not make cumulant growth possible.

A new proof route must use information beyond all finite `r`-cell sectors
of the ordered grids.  The same-source recursion forces those sectors to
be product off coordinate-axis lines, while preserving `Phi` on every
axis.  This axis-only ledger is compatible with the soft tensor code and
the sharp coefficient bound.  What remains uncontrolled is higher-cell or
tail structure capable of coupling the orthogonal axis targets; merely
iterating Laurent rows cannot see it.
