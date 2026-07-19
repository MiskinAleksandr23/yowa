# R-172: collision sunflowers in ordered sum grids and the single certified spine

## 0. Scope and outcome

Fix a least failed order `r>=3`, use the homogeneous fair-sign reduction,
and write `Phi!=0` for the selected top correlation.  This note compares
the collision sectors of R-161/R-169 with the common-target sunflower
criterion of R-163.

There is a surprisingly strong exact positive statement at the level of
cell geometry.  At depth `d+1`, after fixing one target cell, there are

```text
|[r]^d|^(r-1)=r^(d(r-1))
```

mutually orthonormal remote coalition predictors.  Inside this catalogue
one can choose a genuine high-core sunflower of any prescribed finite
size.  A dominance diagonal through the ordered limits makes every cell a
distinct integer time, so these are honest pairwise-separated time rows,
not merely a diagram in a formal cube.

This does not replicate the defect.  The original coefficient `Phi`
occupies one diagonal entry of each fixed-target response row.  Bessel gives

```text
|Phi|^2 + sum_(all transverse entries)|c|^2 <= 1,
```

but supplies no lower bound on even one transverse entry.  In fact the
same-source recursion of R-151 supplies a stronger conclusion missed in
the initial R-161/R-169 collision audit: **every transverse cell response
entry is zero**.  After constants are deleted, the only nonzero sector
words are one permutation (one axis line) and no other nonconstant letter.

The explicit coefficient-preserving copies furnished by a new constant
outer face are common translates of the same old row.  Keeping them
separate gives different orthogonal targets; translating them to one
target makes the whole rows, hence their predictors, identical.  The
dynamic recursion does not branch this spine: its arbitrary-face
zero-face reduction sends the old response entirely into the tensor power
of the same face.

At order three an `HM` entry has the exact same-sequence formula

```text
C(theta_(a,b,u),id)
 = lim_m <A_u,S_1^(p_b(m)-p_a(m))B_u>_(eta_1).          (0.1)
```

The value at `b=a` is `Phi`.  For `b!=a`, arbitrary-face normalization in
R-151 proves that the escaping cross coefficient in (0.1) is exactly zero.
Thus `HM`, `M^2`, `H^2M`, `MHM`, and every word with two nonconstant
letters vanish.

The result is therefore twofold:

1. arbitrary large high-core sunflowers already exist in the ordered sum
   grid, quantitatively and at honest integer times;
2. the missing assertion is coefficient replication, not overlap
   geometry.  The same-sequence identity does not identify collision
   entries with `Phi`; it annihilates them and preserves only one
   translation-duplicate axis spine.

The response-tensor estimates below also independently audit R-169.  One
orientation correction is essential: the conditional expectation used for
the Bessel bound is between the **innermost proper-product slabs**.  The
R-109 dynamic off-diagonal recursion adjoins the **outermost** coordinate.
Those two slab decompositions must not be identified.  The R-169
regrouping remains valid because it uses only the former product law.  The
outer dynamic recursion and the arbitrary-face reduction sharpen it to an
exact axis-only classification.

---

## 1. Every proper cell family is product

Let `eta_d` be the ordered grid law on

```text
V_d=[r]^d,
```

with coordinates ordered outermost to innermost.  Put

```text
e_u=f o pi_u in L^2(eta_d),       u in V_d.             (1.1)
```

The fair sign `f` has mean zero and norm one.

### Lemma 1.1 (subcritical cell independence)

For every `d>=1`, every set of fewer than `r` distinct cells of `V_d` has
product law under `eta_d`.  In particular `(e_u)_(u in V_d)` is an
orthonormal family.

#### Proof

For `d=1` this is the proper-marginal law of the least-order cluster
joining.  Assume the assertion at depth `d-1`.  Given fewer than `r`
distinct cells at depth `d`, group them by their innermost label.  The set
of used innermost slabs is proper, so R-109 gives the product of the
corresponding copies of `eta_(d-1)`.  Inside each slab there are still fewer
than `r` distinct projected cells, whose law is product by induction.
Taking the product over the used slabs proves the claim.  QED.

Consequently, for finite cell sets `E,F subset V_d`,

```text
0<|E triangle F|<r
   implies   <product_(u in E)e_u, product_(v in F)e_v>=0.  (1.2)
```

This is a static consequence of the ordered proper-slab theorem.  No
exchange of scale limits is involved.

---

## 2. The complete fixed-target response catalogue

Decompose `eta_(d+1)` into its innermost slabs

```text
z_0,...,z_(r-1),        z_i in (Omega_d,eta_d).         (2.1)
```

Every proper family of these slabs has product law.  For outer cell
addresses `u_i in V_d`, define

```text
c_d(u_0,...,u_(r-1))
 =int product_(i=0)^(r-1)e_(u_i)(z_i)d eta_(d+1).       (2.2)
```

Fix a target address `u_0` and put

```text
H_(u_1,...,u_(r-1))
 =product_(i=1)^(r-1)e_(u_i)(z_i).                     (2.3)
```

Because the remote `r-1` slabs have law
`eta_d^(tensor(r-1))`, Lemma 1.1 gives the exact identity

```text
<H_u,H_v>=product_(i=1)^(r-1)1_(u_i=v_i).             (2.4)
```

Thus all `r^(d(r-1))` remote predictors in (2.3) are orthonormal.  Bessel
gives

```text
sum_((u_1,...,u_(r-1)) in V_d^(r-1))
 |c_d(u_0,u_1,...,u_(r-1))|^2 <=1.                    (2.5)
```

Distinguishing any other slab as target gives the analogous bound in every
flattening of the tensor.

Every innermost axis line has the original row law.  Hence

```text
c_d(u,u,...,u)=Phi                                    (2.6)
```

for every `u in V_d`, and (2.5) sharpens to

```text
sum_((u_1,...,u_(r-1))!=(u_0,...,u_0))
 |c_d(u_0,u_1,...,u_(r-1))|^2 <=1-|Phi|^2.            (2.7)
```

For a sector word

```text
(theta_1,...,theta_d,sigma),       sigma in S_r,       (2.8)
```

put `u_j=(theta_1(j),...,theta_d(j))`.  Role `j` lies in
innermost slab `sigma(j)`, so, with no slab-exchange symmetry assumed,

```text
C(theta_1,...,theta_d,sigma)
 =c_d(u_(sigma^(-1)(0)),...,u_(sigma^(-1)(r-1))).      (2.9)
```

Therefore (2.5) controls exactly the surviving words whose rightmost
nonconstant letter is a permutation.  It includes every `HM`, `H^2M`,
`MHM`, and longer collision word.

---

## 3. Arbitrarily large literal high-core sunflowers

Let

```text
q=floor(r/2),       P={q+1,...,r-1}.                   (3.1)
```

Fix `u_* in V_d`.  Use slab zero as target and the next `q` slabs as the
remote core.  Choose distinct addresses

```text
v_0=u_*,v_1,...,v_(N-1) in V_d,                       (3.2)
```

which is possible whenever `N<=r^d`.  Define the `r`-cell transversal

```text
E_t={(u_*,i):0<=i<=q}
    union {(v_t,i):i in P},       0<=t<N.              (3.3)
```

For `t!=s`,

```text
E_t intersect E_s={(u_*,i):0<=i<=q}.                  (3.4)
```

Thus `(E_t)` is a genuine sunflower.  Its full-row core has `q+1` cells:
one common target and exactly the `q=floor(r/2)` common remote anchors
required by R-163.  Its petals have size `r-1-q`, so

```text
|E_t triangle E_s|=2(r-1-q)<r.                        (3.5)
```

Let

```text
z_t=c_d(u_*,...,u_*,v_t,...,v_t).                     (3.6)
```

The corresponding remote coalition signs are a subfamily of (2.3), hence
are orthonormal.  Equivalently, (3.5) and Lemma 1.1 give their
orthogonality directly.  Therefore

```text
sum_(t=0)^(N-1)|z_t|^2<=1.                            (3.7)
```

But only `t=0` is the diagonal axis row, so the certified information is

```text
z_0=Phi,
sum_(t=1)^(N-1)|z_t|^2<=1-|Phi|^2.                   (3.8)
```

Taking `d` large makes `N` arbitrary.  This proves that the missing input
in Corollary 3.2 of R-163 is not construction of the high-core cell sets.
It is the assertion that many of their coefficients equal, or are bounded
below in terms of, `Phi`.  Equations (2.7) and (3.8) instead allow all the
transverse coefficients to be zero.

There is also a larger non-sunflower catalogue.  Fix any core role set
`J` with `|J|=k>r/2` and fix one cell in each role of `J`.  Let every one
of the other `r-k` roles range independently over `V_d`.  This gives

```text
r^(d(r-k))                                             (3.9)
```

orthonormal common-target predictors.  Pairwise petals can overlap, but
their nonempty symmetric differences have at most `2(r-k)<r` cells.  The
full response bound (2.5) is stronger still.

---

## 4. Honest integer-time realization

The preceding statements are not artifacts of formal cell labels.  Write

```text
g(m)=min_(i!=j)|p_i(m)-p_j(m)|,
D(m)=max_i p_i(m)-min_i p_i(m).                        (4.1)
```

Then `g(m)->infinity`, while `D(m)` is finite at each stage.

### Lemma 4.1 (dominance diagonal)

For every fixed depth `h` there is a diagonal choice of the ordered scale
indices `m_1(k),...,m_h(k)` such that all required finite cylinder moments
converge to their nested limits and

```text
min_(u!=v in [r]^h)
 |sum_(a=1)^h p_(u_a)(m_a(k))
  -sum_(a=1)^h p_(v_a)(m_a(k))| ->infinity.           (4.2)
```

#### Proof

For stage `k`, choose the indices in the licensed diagonal order:
outermost first and then progressively inward.  Choose `m_1(k)` far
enough for the outer limit of the already formed inner limiting function.
Having chosen `m_1,...,m_(a-1)`, choose `m_a` far enough both to realize
the next inner approximation for those fixed outer indices and so that

```text
g(m_a)>k+sum_(ell=1)^(a-1) D(m_ell).                  (4.3)
```

This is possible because `g(m)->infinity`.  Diagonalize over a countable
determining algebra if the whole law is desired.

For distinct cells `u,v`, let `a` be their **last** differing coordinate
in outer-to-inner order.  All later, still more inner terms cancel, and
the `a`th gap dominates all earlier outer terms.  Thus (4.3) gives

```text
|tau_k(u)-tau_k(v)|
 >=g(m_a)-sum_(ell<a)D(m_ell)>k.                      (4.4)
```

This proves (4.2).  QED.

Apply Lemma 4.1 with `h=d+1`.  The time attached to a cell `(u,i)` is

```text
tau_k(u,i)=sum_(a=1)^d p_(u_a)(m_a(k))+p_i(m_(d+1)(k)). (4.5)
```

Equation (4.2) makes the time map injective and preserves all intersections
in (3.4); it also makes each displayed `r`-row pairwise separated.  For
every fixed `N`, the finitely many row correlations converge to the
numbers `z_t` in (3.6).  Thus the sunflower is an honest family of integer
time tuples.

This does **not** make the transverse rows certified in the terminology of
R-163.  A certified row there is a translate of the original bad row and
therefore has coefficient `Phi`.  Only `E_0` in (3.3) is such an axis row;
the other `E_t` are new sum-grid shapes with coefficients `z_t`.

---

## 5. Why the known diagonal copies collapse under target alignment

For `u in V_d`, the diagonal row in (2.6) has finite-stage time set

```text
R_u={b_u+p_i(m_(d+1)):i in [r]},
b_u=sum_(a=1)^d p_(u_a)(m_a).                          (5.1)
```

Every `R_u` has coefficient `Phi`, but its target is the cell at
`b_u+p_0`.  Translating each row so that this target is zero gives

```text
R_u-(b_u+p_0)
 ={p_i(m_(d+1))-p_0(m_(d+1)):i in [r]},               (5.2)
```

independent of `u`.  Hence all the known equal-coefficient rows become the
same complete row, and all remote predictors become identical.  If the
rows are left in their distinct grid locations, the targets are different
orthogonal cell signs.  This is the exact alternatives

```text
many equal coefficients + orthogonal targets,
or one common target + one duplicated predictor.       (5.3)
```

It is the cell-grid form of the target--overlap tradeoff in R-163.

The same observation applies recursively.  Prepending a constant outer
map to a sector word preserves its value by the coordinate-face identity.
At finite stage this merely adds the common translate `p_i(m_new)` to
every selected time.  The `r` constant children therefore have equal
coefficients but are translation copies; after target normalization they
coincide.  A nonconstant outer map produces a genuinely new row.  Face
projectivity alone does not evaluate it; the arbitrary-face dynamic
reduction in Section 7 proves its cell-sector coefficient is zero.

---

## 6. The exact `r=3` `HM` provenance formula and its vanishing

At depth one let `eta_1=lambda`, let `S_1=T^(times 3)`, and write its three
cell signs as `e_0,e_1,e_2`.  For a role `u`, put

```text
A_u=product_(j!=u)e_j,             B_u=e_u.            (6.1)
```

Let `theta_(a,b,u)` be the `(2,1,0)` map which sends the two roles other
than `u` to `a` and sends `u` to `b`.  Take the inner permutation to be the
identity; a general permutation only relabels the roles.  The R-109
**outermost** dynamic recursion gives

```text
C(theta_(a,b,u),id)
 =lim_(m->omega) int
    A_u(S_1^(p_a(m))z) B_u(S_1^(p_b(m))z)d eta_1(z)
 =lim_(m->omega)<A_u,S_1^(p_b(m)-p_a(m))B_u>.          (6.2)
```

For `b=a`, invariance gives

```text
C(theta_(a,a,u),id)=<A_u,B_u>=Phi;                    (6.3)
```

the outer map is then constant and the word reduces to the original inner
axis line.  For `b!=a`, the exponent in (6.2) escapes because the original
row is pairwise separated.  Mixing of `S_1` is neither known nor needed:
the arbitrary-face reduction proved in the next section gives

```text
C(theta_(a,b,u),id)=0                    (b!=a).       (6.4)
```

Consequently the innermost-slab response Bessel row is exactly

```text
sum_(b in [3])|C(theta_(a,b,u),id)|^2=|Phi|^2,
sum_(b!=a)|C(theta_(a,b,u),id)|^2=0.                  (6.5)
```

Thus the dynamic tag represents an `HM` sector by a precise escaping
cross coefficient and then forces that marked coefficient to vanish.  It
does not create copies of the zero-lag coefficient.

---

## 7. Arbitrary-face reduction and the axis-only sector theorem

For an outer label `a`, normalize the marked row by

```text
q_i^a(m)=p_i(m)-p_a(m).                                (7.1)
```

If `Gamma_p^(d)` is the R-109 graph map on `(Omega_d,eta_d,S_d)`, then

```text
Gamma_(q^a)^(d)(z)=Gamma_p^(d)(S_d^(-p_a(m))z).        (7.2)
```

Since `eta_d` is `S_d`-invariant, the two graph pushforward laws in (7.2)
are exactly equal at every finite `m`.  Using the same normalized row at
every recursive level therefore produces the same indexed ordered
hierarchy.  Its outer face `a` is now literal.  Repeating the R-151 proof
gives, for every outer face `a` and every choice of innermost target slab,

```text
C_d J_(d,a)=J_(d,a)^(tensor(r-1)) C_(d-1).            (7.3)
```

Here `J_(d,a):L^2_0(eta_(d-1))->L^2_0(eta_d)` is pullback
from outer face `a`; the tensor factors on the right correspond to the
remote innermost slabs.  No uniformity in `a` or moving-limit exchange is
used: there are only finitely many labels, and (7.2) is an exact
finite-stage identity.

There is a second exact ingredient.  If `a!=b`, `v in V_(d-1)`, and
`h in L^2_0(eta_(d-1))`, then

```text
<J_(d,a)h,J_(d,b)e_v>_(eta_d)
 =lim_(m->omega)<h,U_(S_(d-1))^(p_b(m)-p_a(m))e_v>
 =0.                                                   (7.4)
```

Indeed `e_v` is measurable in the coordinate factor
`pi_v:(Omega_(d-1),eta_(d-1),S_(d-1))->(X,mu,T)`.  Thus the last
matrix coefficient equals

```text
<E(h|pi_v),U_T^(p_b(m)-p_a(m))f>_(L^2(mu)),            (7.5)
```

which tends to zero by twofold mixing of `T`.  Notice that no mixing of
the full joining system `S_(d-1)` is asserted.

For cell functions, (7.3)--(7.4) give the transparent response recursion

```text
c_d((a_0,v_0),...,(a_(r-1),v_(r-1)))
 ={ c_(d-1)(v_0,...,v_(r-1)),  if all a_i are equal,
    0,                          otherwise. }           (7.5a)
```

The first case uses the common face isometry in (7.3); in the second case
one remote cell is in a face different from the target.  Iterating (7.5a)
gives the diagonal response formula below.

### Theorem 7.1 (axis-only sector classification)

Delete every constant coordinate from a sector word.  Then its cumulant
is nonzero only in the following two cases:

```text
empty word:                         value K;
one permutation and no other map:  value Phi.         (7.6)
```

Every word containing an intermediate map or at least two nonconstant
maps has value zero.

#### Proof

The innermost-slab rule already kills a word whose innermost nonconstant
letter is intermediate.  Hence a potentially nonzero nonempty word ends
in a permutation.  Suppose that, after constant-face deletion, it has at
least two letters.  Let `theta` be its outermost letter; it is
nonconstant.

Choose one argument role as the target innermost slab and put
`a=theta(j_0)`.  Since `theta` is nonconstant, some remote role `j_1` has
`b=theta(j_1)!=a`.  In the lower-grid notation, the target cell function
has the form `J_(d,a)e_v`.  By (7.3), its complete response lies in the
tensor product of the face-`a` subspaces.  The remote simple tensor
contains the factor `J_(d,b)e_w`, which is orthogonal to the whole face-`a`
subspace by (7.4).  The sector moment, and hence its top cumulant, is zero.

If exactly one nonconstant letter remains, an intermediate letter is zero
by the first paragraph, while a permutation is an axis line and has value
`Phi`.  The empty word is the repeated-cell cumulant `K`.  QED.

Equivalently, the response tensor of Section 2 is exactly diagonal:

```text
c_d(u_0,...,u_(r-1))
 =Phi 1_(u_0=u_1=...=u_(r-1)).                        (7.7)
```

Thus every high-core sunflower in Section 3 has coefficient vector
`(Phi,0,...,0)` when its first member is the diagonal row.

---

## 8. Orientation audit for the R-169 regrouping

There are two transverse decompositions which must remain distinct.

1. `eta_(d+1)` is obtained dynamically by adjoining a new **outermost**
   coordinate as an off-diagonal cluster of `(Omega_d,eta_d,S_d)` along
   the marked row.
2. Its **innermost** slabs have the proper-product marginal used in
   (2.1)--(2.5).

The conditional operator whose matrix is `c_d` belongs to item 2.  Calling
it the dynamic off-diagonal channel of item 1 would exchange the ordered
limits.  Equation (2.6) follows from the axis-line law, not from identifying
the two channels.

After this wording correction, the R-169 formula is exact.  If `K_h` is
the normalized depth-`h` cumulant and the innermost coefficient vector has
constant and permutation sums `alpha_h,beta_h`, splitting the `r` copies
according to their innermost slab labels gives directly

```text
K_h=alpha_h K_(h-1)+beta_h Psi_h,      |Psi_h|<=1.     (8.1)
```

Intermediate-image maps split the cumulant between independent nonempty
slab families and vanish.  Constant maps give `K_(h-1)`.  Permutations put
one centered variance-one statistic in every slab, and conditional
expectation against the product of the remote slabs gives `|Psi_h|<=1`.
Iterating (8.1) is precisely the rightmost-nonconstant-letter formula of
R-169.  Theorem 7.1 now evaluates the previously grouped prefix exactly:

```text
Psi_h=Phi product_(ell<h)alpha_ell.                    (8.2)
```

Indeed every nonconstant prefix map would create a second nonconstant
letter before the innermost permutation and hence vanish.  Therefore

```text
K_d=(product_(q=1)^d alpha_q)K
    +Phi sum_(q=1)^d beta_q product_(ell!=q)alpha_ell. (8.3)
```

This is the axis-line formula which R-161 had previously verified only in
the static order-three tensor code.  The same-sequence R-151 reduction
proves it for the actual ordered hierarchy, every `r>=3`, and arbitrary
step-dependent homogeneous filters.

---

## 9. Static stress model and provenance boundary

At one fixed response level there is an exact probability model saturating
the single-spine alternative.  For every outer address `u in V_d`, take an
independent fair-sign `r`-tuple with density

```text
2^(-r)(1+Phi product_(i=0)^(r-1)x_(u,i)).              (9.1)
```

Make the tuples independent over `u`.  Every proper family of slab arrays
is product, and

```text
E product_i x_(u_i,i)
 =Phi 1_(u_0=u_1=...=u_(r-1)).                        (9.2)
```

Thus the response tensor is exactly diagonal: it has the required
coefficient in every axis entry and zero in every collision/sunflower
entry.  It satisfies (2.5)--(2.7) sharply and now matches the dynamic
conclusion (7.7).  Hence even the sharpened axis-only response leaves the
original coefficient unconstrained.

Model (9.1) is only a one-level static audit; its outer axis lines are
product.  The all-depth tensor/simplex code of R-104 supplies the stronger
static projective/proper-slab stress, and at `r=3` R-161 proves explicitly
that its only nonzero three-cell sectors are axis lines.  These models are
not off-diagonal clusters of their iid time lifts.  They therefore do not
invalidate a future theorem exploiting further consequences of one fixed
source; they do invalidate every inference based only on the
innermost-slab response tensor and its Bessel bounds.

### 9.1 Exact soft square showing where R-151 enters

The ordinary row/column and commutativity identities of R-099 do **not**
kill an `HM` entry.  On signs `x_(ij)`, `i,j in [r]`, put

```text
R_i=product_j x_(ij),       Q_j=product_i x_(ij).      (9.3)
```

Choose an intermediate map `theta:[r]->[r]` and the transversal

```text
E=product_(j=0)^(r-1)x_(theta(j),j).                   (9.4)
```

Relative to the uniform sign law, define

```text
D(x)=product_(j=0)^(r-1)(1+rho Q_j)
     +rho sum_(i=0)^(r-1)R_i+delta E.                 (9.5)
```

This is a probability density whenever

```text
r|rho|+|delta| <=(1-|rho|)^r.                         (9.6)
```

Indeed the product in (9.5) is at least `(1-|rho|)^r`,
while the remaining summands have total absolute value at most the left
side of (9.6).  Fourier orthogonality gives exactly:

* every row and every column has noisy-parity coefficient `rho`;
* every proper family of columns has the product of its noisy-parity line
  laws;
* every set of fewer than `r` cells is iid fair;
* the `HM` transversal moment in (9.4) is `delta`;
* the product of all row syndromes equals the product of all column
  syndromes pointwise, as it does for every sign array.

The marginal calculation is direct.  Integrating out one omitted column
kills every row character and `E`, leaving the corresponding factors
`1+rho Q_j`.  Integrating to one row kills every nonempty column union and
`E` because `theta` is nonconstant, leaving `1+rho R_i`.

Taking independent copies of (9.5) at every time gives a stationary
Bernoulli process square with a nonzero same-time `HM` coefficient but
zero nonconstant outer descendants: its diagonal system is mixing of all
orders, and every proper block produced by a nonconstant outer map is
centered.  This process square satisfies the process versions of the
listed row/column, proper-column, and pointwise interchange identities.
It is **not** the R-109 graph cluster of one of its coordinate factors;
that fixed-source clause is exactly what R-151 uses to force (7.3) and
annihilate `delta`.

### 9.2 Commutativity records unequal iterated limits

For maps `theta,sigma:[r]->[r]`, let the finite two-scale sector be

```text
F_(theta,sigma)(m,n)
 =int product_(j=0)^(r-1)
   T^(p_(theta(j))(m)+p_(sigma(j))(n))f dmu.           (9.7)
```

Integer addition gives the exact finite identity

```text
F_(theta,sigma)(m,n)=F_(sigma,theta)(n,m).             (9.8)
```

If `theta` is intermediate and `sigma` is a permutation, the ordered
limit with `sigma` innermost is the `HM` sector, while the reverse ordered
limit has an innermost intermediate map and is zero before Theorem 7.1 is
used.  Thus commutativity presents the issue as two opposite iterated
limits of one bounded double array.  It does not identify them.  R-151
proves, by the literal-face graph recursion, that the first limit is zero
as well.  Invoking a generic double-limit/WAP interchange here would be
circular: the multilinear diagonal correlation in (9.7) is not known to
be a Hilbert matrix coefficient with the required weak almost periodicity.

---

## 10. Quantifier and convergence audit

1. In the sunflower construction, `N` is fixed first.  Then choose
   `d` with `r^d>=N`, and only then take the ordered scale limits.  There is
   no interchange of `N` and a weak limit.
2. Lemma 4.1 produces an ordinary diagonal realizing any fixed finite set
   of cylinder tests.  It is a subsequence used to represent the already
   selected ordered cluster, not a claim of uniform convergence over all
   depths.
3. Every row in (3.3) is pairwise separated, including for signed and
   interlaced original times.  The proof uses absolute differences,
   diameter, and a common translation only.
4. The transverse correlations `z_t` are legitimate ordinary limits along
   the constructed finite-depth diagonal.  Theorem 7.1 proves that they
   are zero; calling them certified copies of the bad row would be the
   exact logical error under audit.
5. Orthogonality in (2.4) may correspond at a simultaneous finite stage to
   products involving `2(r-1)` cells.  It is licensed by the already
   proved ordered proper-product slab law; it is not a direct illicit use
   of mixing of order `2(r-1)`.
6. Formula (6.2) keeps the order of limits: `eta_1` is formed first, then
   the outer marked powers cluster.  R-151 proves its marked limit zero
   without replacing it by the same-index diagonal `m=n` or by a
   common-scale grid.
7. Constant outer children preserve a coefficient only by common
   translation.  Translation to a common target is an exact finite-stage
   operation and proves their duplication, not a weak-limit assertion.
8. The normalization `p_i-p_a` is used at every recursive level.  Equation
   (7.2) shows equality of the finite graph pushforward laws, so no
   uniformity in a moving translate is assumed.

---

## 11. Exact frontier

The ordered sum grids already contain the arbitrary-size common-target,
high-core sunflower geometry requested by R-163, and the full remote
coalition catalogue is orthonormal.  What they do not contain
automatically is more than one certified nonzero response in a fixed
target row.

The outermost same-sequence graph recursion answers the natural branching
question negatively and exactly: arbitrary-face reduction forces every
transverse cell response to vanish, while the diagonal axis entry remains
`Phi`.  Hence the high-core sunflower catalogue has one nonzero member and
arbitrarily many orthogonal zero members.

This is a genuine extra identity beyond the R-099 row/column square, as
the full-support density (9.5) demonstrates.  It still does not contradict
`Phi!=0`: the diagonal response tensor (7.7), the exact transfer formula
(8.3), every proper cell marginal, and all ordinary Bessel bounds are
mutually compatible.  Any further route must use information outside the
top moments of finite ordered cell transversals—for example a fixed
non-cell component of the R-151 response channel or another same-source
identity that cannot remain on the single translated axis spine.

---

## 12. Full-`L^2` frontier: cross-face Gram conservation

Theorem 7.1 concerns single-cell functions.  The full face subspaces need
not be orthogonal, and the cochannel is not known to be a direct sum on
their closed span.  This distinction is exact.

### 12.1 Explicit `d=2`, `r=3` operator stress

Let `H_0=L^2_0(mu)`, `H_1=L^2_0(eta_1)`, and let

```text
C_0:H_0->H_0 tensor H_0,
C_1:H_1->H_1 tensor H_1                              (12.1)
```

be the cochannels obtained by distinguishing innermost slab zero.  For an
outer label `a`, let `J_a:H_0->H_1` be its face embedding.  Arbitrary-face
normalization gives

```text
C_1J_a=(J_a tensor J_a)C_0.                           (12.2)
```

For a word `(theta,id)`, put `a=theta(0)`,
`b=theta(1)`, and `c=theta(2)`.  Then

```text
C(theta,id)
 =<C_1J_af,J_bf tensor J_cf>
 =<C_0f,(J_a^*J_bf) tensor (J_a^*J_cf)>.              (12.3)
```

The `(a,b)` role-process marginal of `eta_1=lambda` is product, so

```text
J_a^*J_bf={f, b=a; 0, b!=a}.                          (12.4)
```

Thus (12.3) is `Phi` only for a constant `theta` and is zero for all
eighteen `HM` maps and all six outer permutations.  An inner permutation
only changes which role is called the target.  This verifies the
orientation and arbitrary-face argument without word notation.

### 12.2 Cross operators on the synergy layers

At general depth put

```text
R_(ab)=J_(d,a)^*J_(d,b):H_(d-1)->H_(d-1).             (12.5)
```

Then `R_(aa)=I`, `R_(ba)=R_(ab)^*`, and for `a!=b` it is the weak operator
limit of the marked powers

```text
R_(ab)=weak-lim_m U_(S_(d-1))^(p_b(m)-p_a(m)).        (12.6)
```

It annihilates the whole centered one-coordinate factor subspace, not
only the chosen sign: condition to that coordinate and apply mixing of
`T`.  It need not vanish on the full `H_(d-1)`, whose top-synergy part can
carry invariant or nonmixing functions.

Write `C=C_(d-1)`, `A=C^*`, and `P=AC`.  Applying the arbitrary-face
identities from both sides gives

```text
R_(ab)A=A R_(ab)^(tensor(r-1)),
C R_(ab)=R_(ab)^(tensor(r-1)) C,
P R_(ab)=R_(ab)P.                                     (12.7)
```

For every old target `h` and remote tensor `w` with
`rho=<Ch,w>`, every face supplies a certified copy

```text
x_a=J_(d,a)h,
y_a=J_(d,a)^(tensor(r-1))w,
<C_dx_a,y_a>=rho.                                     (12.8)
```

These copies are not generally orthogonal.  Their exact Gram matrices are

```text
<x_a,x_b>=<h,R_(ab)h>,
<C_dx_a,C_dx_b>
 =<Ch,R_(ab)^(tensor(r-1))Ch>
 =<h,R_(ab)Ph>.                                       (12.9)
```

In particular, if `Ph=lambda h`, `lambda>0`, then the normalized complete
responses

```text
z_a=lambda^(-1/2)C_dx_a                              (12.10)
```

have exactly the same Gram matrix as the targets:

```text
<z_a,z_b>=<x_a,x_b>.                                  (12.11)
```

Thus replication of an eigenchannel is isometric, not a source of Bessel
growth.  More generally contractivity gives the quantitative alignment
bound

```text
||C_dx_a-C_dx_b||_2<=||x_a-x_b||_2.                  (12.12)
```

### 12.3 A target--response transport inequality

The intertwining in (12.7) gives, for unit `h,w`,

```text
|<Ch,w>|
 <=||h-R_(ab)h||_2
   +||(R_(ab)^*)^(tensor(r-1))w||_2.                  (12.13)
```

Indeed

```text
Ch=C(h-R_(ab)h)+R_(ab)^(tensor(r-1))Ch                (12.14)
```

and one takes the inner product with `w`.  Since `R_(ab)` is a
contraction,

```text
||h-R_(ab)h||_2<=||J_(d,a)h-J_(d,b)h||_2.            (12.15)
```

If `w` is an elementary remote tensor with at least one centered
single-coordinate factor, the second term of (12.13) is zero by (12.6).
Hence

```text
|rho|<=||x_a-x_b||_2.                                 (12.16)
```

So a non-cell target cannot become common across two faces while retaining
a nonzero response to a cell-type remote coalition.  If target copies do
align, any surviving response must travel in the same non-cell synergy
sector through `R_(ab)^*`; the response copies then align according to
(12.9)--(12.12), rather than becoming orthogonal handles.

The extreme possibility is an invariant synergy `h`.  Then all face
targets coincide.  Equivariance makes `Ch` invariant as well, and all
complete face responses coincide.  Proper-product joining models with a
time-invariant hidden parity and Bernoulli pads realize this algebraic
possibility, although they are not asserted to have the required graph
origin.

Therefore the **face copies** of the centered one-coordinate factor layer
are mutually orthogonal.  No invariant/direct-sum assertion for the full
cochannel follows from this.  On the full `L^2` closure the exact conclusion
is the cross-operator/Gram conservation (12.7)--(12.16), not a diagonal
decomposition.

R-179 continues this full-`L^2` ledger across consecutive outer levels.  It
proves that every composite-face Gram is a product of the one-level
`R_(ab)`, but that the finite cocycle does not pass to
`R_(ab)R_(bc)=R_(ac)`: the product is an ordered double limit and the direct
cross operator is a same-index diagonal limit.  The exact residual is
`J_a^*(I-J_bJ_b^*)J_c`.
