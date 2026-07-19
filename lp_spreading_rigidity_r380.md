# R-380 — `L^p` spreading rigidity and the unbounded reanchoring defect

## 0. Outcome

This branch starts from the ordered boundary state isolated in R-377 and
asks whether Banach-lattice structure can force a fixed lower-order
component.  The answer is negative, but there is a sharp positive
classification.

Fix `p>2`.  At a least failed order, after the exact sign lift and interval
centering, one obtains functions `z_m` such that

```text
z_m weakly ->0 in L^p,
||z_m||_2->1,
sup_m ||z_m||_infinity<infinity,
<f,U^(g_m)z_m>->c!=0.                                 (0.1)
```

In fact `z_m` is uniformly close to a raw sign product.  Consequently its
Kadec--Pelczynski disjoint part is zero: a uniformly bounded function
restricted to pairwise disjoint sets has `L^p` norm tending to zero.  More
quantitatively, every such sequence has a subsequence `z_(m_k)` and an
increasing sequence of finite sigma-algebras `A_k` for which

```text
d_k in L^p(A_k),             E(d_k|A_(k-1))=0,
||d_k||_infinity<=2M,
(sum_k ||z_(m_k)-d_k||_p^2)^(1/2)<delta.              (0.2)
```

If `inf ||z_m||_2>=a>0`, then for every finitely supported scalar sequence
`u=(u_k)`,

```text
(a-2delta)||u||_2
 <=||sum_k u_k z_(m_k)||_p
 <=(2 B_p M+delta)||u||_2,                            (0.3)
```

where `B_p` is a martingale square-function constant.  Thus every boundary
sequence has an `ell2` subsequence, and every Brunel--Sucheston spreading
model generated after that thinning is equivalent to the `ell2` basis.
There is no compact or lattice-disjoint alternative to select.

The classification can be strengthened from Banach norms to complete
finite sign laws.  The raw boundary signs can be thinned so that every
fixed increasing `k`-tuple converges, uniformly in the tail, to `k`
independent fair signs.  Pairwise weak orthogonality and de Finetti force
the directing mean to be zero.  Hence the strongest scalar lattice
spreading limit really is independent.

This still does not touch the defect.  Put

```text
w_k=U^(g_(m_k))z_(m_k).                               (0.4)
```

The rule `z_(m_k) -> w_k` cannot extend to a bounded operator from the
`ell2` spreading space to `L^p`.  Indeed its fixed matrix coefficient is

```text
<f,w_k>->c,
```

and a nonzero constant sequence is not in `ell2`.  Quantitatively, on the
first `N` basis vectors the reanchoring norm is at least a constant times
`sqrt(N)`.  Each individual `U^(g_(m_k))` is an isometry, but choosing a
different isometry on each spreading basis vector is not one operator.
Brunel--Sucheston limits retain every fixed bounded operator and fixed
lattice polynomial; they do not retain this triangular, index-dependent
operation.

Keeping the nonlinear row factorization does not repair the loss.  A full
lattice-law spreading extraction of the role vectors gives conditionally
iid rows, and conditionally iid noisy-parity rows have exactly the same
`ell2`, martingale, uniform-integrability, and lattice-spreading data while
their full row products carry a common anchor.  They are realizable inside
one Bernoulli transformation, but use replica-dependent tracks (centralizer
copies), not one fixed list of observables moved only by powers of `T`.

Two stronger stresses locate the boundary precisely.

* In a Bernoulli shift, `z_k=U^(-g_k)f` is an actual iid Rademacher
  spreading sequence and `U^(g_k)z_k=f` exactly.  Thus even one fixed
  observable and literal cyclic powers do not make reanchoring bounded;
  this stress lacks the `r-1`-factor boundary construction.
* In the restricted-growth mixing rank-one zero-entropy system used in
  R-075, remote finite-window decoders of one fixed generator give bounded
  weakly-null normalized templates `z_k` with
  `U^(g_k)z_k->f` strongly.  They fall in the same equiintegrable `ell2`
  branch.  This stress has one fixed system, one fixed generator, and
  nonlinear same-name finite-window origin, but its decoder length grows;
  it is not a product of a fixed number of fixed role observables.

Accordingly the exact remaining assertion would have to say that the
special fixed-role multiplication recursion in R-377 forbids an unbounded
diagonal reanchoring which is allowed for actual translates and growing
same-name decoders.  At `r=3` this says exactly that

```text
<f_0,U^g Q(f_1U^h f_2)>->0
```

for `g,h->infinity`, hence it is exactly threefold mixing.  No
least-order descent is obtained.

This note does not repeat R-094's Banach--Saks empirical kernel or R-271's
tensor-multiplication nonclosability.  Its new exact objects are the raw
`L^p` martingale/`ell2` classification, the iid scalar lattice-spreading
classification, and the unbounded **reanchoring** map before any tensor
multiplication or Cesaro limit.

---

## 1. Boundary input and the asymptotic-sign lemma

Use the ordinary least-failure normalization from R-377.  After ordering
and translating an arbitrary signed bad row,

```text
0=t_0(m)<...<t_(r-1)(m),
g_j(m)=t_j(m)-t_(j-1)(m),
D_m=min_j g_j(m)->infinity.                           (1.1)
```

The exact Bernoulli lift permits centered signs `f_0,...,f_(r-1)`.  Write
`Qh=h-int h dmu`.  Starting at the future end, put

```text
z_(r-1,m)=f_(r-1),
b_(j,m)=int f_j U^(g_(j+1)(m))z_(j+1,m)dmu,
z_(j,m)=Q(f_j U^(g_(j+1)(m))z_(j+1,m)).               (1.2)
```

The scalar `b_(0,m)` is the top interval-connected coefficient.  All
proper suffix coefficients vanish by lower-order mixing, while

```text
b_(j,m)->0                         (1<=j<=r-2),
z_(1,m) weakly ->0 in L2,
liminf_m |<f_0,U^(g_1(m))z_(1,m)>|>0.                 (1.3)
```

Pass once more to a subsequence so that the last scalar converges to
`c!=0`.  This does not weaken a contradiction to ordinary convergence.

Define the raw suffix signs, anchored at role `j`, by

```text
R_(r-1,m)=f_(r-1),
R_(j,m)=f_j U^(g_(j+1)(m))R_(j+1,m)
       =product_(i=j)^(r-1)U^(t_i(m)-t_j(m))f_i.      (1.4)
```

### Lemma 1.1 (the centered boundary is uniformly a raw sign)

For every `1<=j<=r-1`,

```text
||z_(j,m)-R_(j,m)||_infinity
 <=sum_(q=j)^(r-2)|b_(q,m)| ->0.                      (1.5)
```

Consequently, for every fixed `1<=p<infinity`,

```text
||z_(1,m)||_p->1,
|| |z_(1,m)|-1 ||_infinity->0.                        (1.6)
```

#### Proof

Subtract the two recursions:

```text
z_(j,m)-R_(j,m)
 =f_jU^(g_(j+1))(z_(j+1,m)-R_(j+1,m))-b_(j,m).       (1.7)
```

Multiplication by a sign and a Koopman shift preserve the `L^infinity`
norm.  Iterate (1.7) from the zero terminal difference.  Equations
(1.3) then give (1.5), and (1.6) follows because every `R_(j,m)` is a sign.
QED.

The weak convergence also holds in every finite `L^p`.  For `p>=2`, test
first against bounded functions, use the `L2` weak convergence, and
approximate an arbitrary `L^q` dual test by bounded ones.  For `1<p<2`,
the same bounded-test argument works because the sequence is uniformly
`L^infinity`; `p=1` gives the corresponding weak convergence against
`L^infinity` tests already covered by `L2`.  We use `p>2` below because it
gives an immediate `L2` lower estimate and the clean martingale square
function bound.

Write from now on

```text
x_m=z_(1,m),             n_m=g_1(m),
M=sup_m||x_m||_infinity<infinity.                     (1.8)
```

After deleting finitely many terms we may assume `||x_m||_2>=a`, with any
fixed `a<1`, and

```text
<f_0,U^(n_m)x_m>->c!=0.                               (1.9)
```

The same thinning may cross-separate all physical remote times
`t_i(m_k)`, `i>=1`, belonging to distinct rows: once finitely many rows are
fixed, every new remote time and every within-row difference escapes the
finite old set.  This does not cross-separate the normalized copies of the
role-`1` letter inside `x_(m_k)`, which all sit at time zero.  Nor does it
evaluate products of two complete remote rows, which contain `2r-2` roles.

---

## 2. Quantitative martingale-difference extraction in `L^p`

The following lemma is a direct gliding-hump form of the equiintegrable
branch of the Kadec--Pelczynski dichotomy.  It records the constants needed
for the present application.

### Theorem 2.1 (bounded weak-null sequences have an `ell2` martingale subsequence)

Let `(X,B,mu)` be a standard probability space, let `2<p<infinity`, and
suppose

```text
x_m weakly ->0 in L^p,
||x_m||_infinity<=M,
||x_m||_2>=a>0.                                        (2.1)
```

For every `0<delta<a/3`, there are a subsequence `(x_(m_k))`, increasing
finite sigma-algebras

```text
A_0 subset A_1 subset A_2 subset ...,
```

and martingale differences `d_k` such that

```text
d_k in L^p(A_k),
E(d_k|A_(k-1))=0,
||d_k||_infinity<=2M,
(sum_k||x_(m_k)-d_k||_p^2)^(1/2)<=delta,              (2.2)

||d_k||_2>=a-delta.                                   (2.3)
```

If `B_p` is any constant in the martingale square-function inequality

```text
||sum_k h_k||_p
 <=B_p||(sum_k|h_k|^2)^(1/2)||_p                     (2.4)
```

for finite martingale-difference sequences, then every finitely supported
scalar sequence `u` satisfies

```text
(a-2delta)||u||_2
 <=||sum_k u_kx_(m_k)||_p
 <=(2B_pM+delta)||u||_2.                              (2.5)
```

#### Proof

Choose positive `eta_k` so small that

```text
(sum_k(2eta_k)^2)^(1/2)<=delta,
2 sup_k eta_k<=delta.                                 (2.6)
```

Suppose the finite algebra `A_(k-1)` has been chosen.  Its conditional
expectation has finite-dimensional range.  Weak convergence in `L^p`
therefore becomes norm convergence after applying that projection, so a
late `m_k` can be chosen with

```text
||E(x_(m_k)|A_(k-1))||_p<=eta_k.                      (2.7)
```

Approximate `x_(m_k)` in `L^p` by a simple function on a finite algebra
extending `A_(k-1)`.  Equivalently choose a finite `A_k` containing
`A_(k-1)` such that

```text
||x_(m_k)-E(x_(m_k)|A_k)||_p<=eta_k.                  (2.8)
```

Set

```text
d_k=E(x_(m_k)|A_k)-E(x_(m_k)|A_(k-1)).                (2.9)
```

Then (2.2) follows from (2.7)--(2.8), and conditional expectations give
`||d_k||_infinity<=2M`.  Since `p>2` on a probability space,
`||h||_2<=||h||_p`, so (2.3) follows from (2.1), (2.2), and (2.6).

Martingale differences are orthogonal in `L2`.  Hence

```text
||sum_k u_kd_k||_2^2=sum_k|u_k|^2||d_k||_2^2,
||(sum_k|u_kd_k|^2)^(1/2)||_p<=2M||u||_2.             (2.10)
```

The first formula, `||.||_p>=||.||_2`, and (2.3) give the lower bound for
the `d_k` sum; (2.4) and the second formula give its upper bound.  Finally,

```text
||sum_k u_k(x_(m_k)-d_k)||_p
 <=||u||_2(sum_k||x_(m_k)-d_k||_p^2)^(1/2)            (2.11)
```

and (2.5) follows.  QED.

### 2.2 Precise Kadec--Pelczynski consequence

The `L^p` Kadec--Pelczynski decomposition separates, after a subsequence, a
`p`-equiintegrable part from a part supported on pairwise disjoint sets.
Here the whole sequence is uniformly `p`-equiintegrable because

```text
sup_m int_(|x_m|>K)|x_m|^p dmu=0                     (K>M).              (2.12)
```

More quantitatively, if `E_k` are pairwise disjoint, then

```text
||x_(m_k)1_(E_k)||_p<=M mu(E_k)^(1/p)->0.             (2.13)
```

Thus no seminormalized disjoint component survives.  Lemma 1.1 gives the
stronger lattice statement

```text
|||x_m| wedge |x_n|||_p->1                            (m,n->infinity),  (2.14)
```

so the boundary states are maximally overlapping as lattice functions.
Probability independence and lattice disjointness are entirely different:
independent Rademacher signs also satisfy (2.14).

### Corollary 2.2 (Brunel--Sucheston model)

Every boundary sequence has a subsequence generating a spreading model
equivalent to the unit vector basis of `ell2`.  On the subsequence in
Theorem 2.1, every further Brunel--Sucheston extraction remains between the
two constants in (2.5).

No compactness follows.  A normalized `ell2` basis is weakly null and has
no norm-convergent subsequence.  The result is strictly a linear-norm
classification.

---

## 3. The complete scalar lattice-spreading limit is iid

Because the boundary functions are asymptotic to the raw signs `R_(1,m)`,
one can retain all scalar lattice polynomials, not only norms of linear
combinations.

### Theorem 3.1 (iid Rademacher spreading classification)

There is a subsequence `(m_k)` and functions `epsilon_s(N)->0`, one for each
fixed `s`, such that

```text
sup_(N<=k_1<...<k_s)
 TV(Law(R_(1,m_(k_1)),...,R_(1,m_(k_s))),
    Unif({+-1}^s))
 <=epsilon_s(N).                                      (3.1)
```

The same subsequence may be required to satisfy Theorem 2.1.

#### Proof

The raw signs are weakly null in `L2` by Lemma 1.1 and (1.3).  A gliding
hump first gives a subsequence for which

```text
sup_(N<=j<k)|int R_(1,m_j)R_(1,m_k)dmu|->0.           (3.2)
```

Apply the standard finite-color Ramsey diagonal to the laws of every fixed
increasing `s`-tuple.  After a further subsequence they converge uniformly
in the tail to a consistent spreadable sign law `lambda`.  Infinite
spreadability on a sequence is exchangeability, so de Finetti writes
`lambda` as a mixture of iid sign laws with directing mean `Theta`.

The one-coordinate mean is zero, and (3.2) gives

```text
0=E_lambda X_1X_2=E Theta^2.                         (3.3)
```

Therefore `Theta=0` almost surely.  A sign law is determined by its mean,
so the mixture is the iid fair law.  Convergence on the finite sign simplex
is equivalent to total-variation convergence, giving (3.1).  Interleave
the finite-algebra choices from Theorem 2.1 during the diagonal thinning.
QED.

Since (1.5) is uniform, every fixed bounded Lipschitz lattice polynomial in
the centered states `x_(m_k)` has the same limit as the corresponding
polynomial in iid Rademachers.  Thus the strongest scalar spreading limit
available from the unanchored boundary states is genuinely independent.

This conclusion is subsequential.  A bad ordinary row permits arbitrary
further thinning, so it would be strong enough for a contradiction if the
top coefficient were encoded in this spreading law.  It is not.

In particular, de Finetti is applied only to the newly constructed
spreadable limit `lambda`.  It makes no exchangeability or iid assertion
about the original ordinary sequence `(R_(1,m))` before thinning.

---

## 4. The marked reanchoring does not descend to the spreading space

Keep a common subsequence from Sections 2--3 and set

```text
w_k=U^(n_(m_k))x_(m_k),
c_k=<f_0,w_k>->c!=0.                                  (4.1)
```

Because `(x_(m_k))` is an `ell2` basic sequence, the prescription

```text
R x_(m_k)=w_k                                         (4.2)
```

defines a linear map on its algebraic span.  It is necessarily unbounded.

### Theorem 4.1 (quantitative unbounded reanchoring)

Let `C_p=2B_pM+delta` be the upper constant in (2.5), and take `N_0` so that
`|c_k|>=|c|/2` for `k>=N_0`, after a fixed real sign or complex phase
normalization.  On any `N` indices after `N_0`, choose coefficients
`u_k=N^(-1/2)sign(c_k)`.  Then

```text
||sum_k u_kx_(m_k)||_p<=C_p,
||sum_k u_kw_k||_p
 >= |c|sqrt(N)/(2||f_0||_q).                         (4.3)
```

Consequently the norm of `R` on the span of those `N` vectors is at least

```text
|c|sqrt(N)/(2C_p||f_0||_q).                          (4.4)
```

#### Proof

The first estimate is (2.5).  For the second, Holder and (4.1) give

```text
||sum_k u_kw_k||_p ||f_0||_q
 >=|sum_k u_k<f_0,w_k>>=
   N^(-1/2)sum_k|c_k|>=|c|sqrt(N)/2.                  (4.5)
```

QED.

Equivalently, if `R` extended boundedly from the `ell2` spreading space,
then `R^*f_0` would be an `ell2` coefficient sequence.  Formula (4.1) says
that its coefficients do not even tend to zero.

This failure occurs before pointwise multiplication, tensor lifting, or
Cesaro averaging.  It differs from R-271's nonclosable tensor
multiplication: the operation lost here is the selector-dependent family
of Koopman isometries itself.  For every **fixed** integer `n`, `U^n` is an
isometry and can be retained in a marked spreading extraction.  The
diagonal choice `n=n_m` is not a fixed language operation and is exactly
what (4.4) excludes.

The maximal stress is already present in a Bernoulli shift.  If `f` is a
fair coordinate sign and `n_k` are distinct, put

```text
x_k=U^(-n_k)f.                                        (4.6)
```

Then `(x_k)` is an exact iid Rademacher sequence, its `L^p` spreading model
is `ell2` by Khintchine, and

```text
U^(n_k)x_k=f                                           (4.7)
```

pointwise.  This uses one fixed mixing transformation, one fixed
observable, and literal powers of its cyclic generator.  It lacks only the
specific representation of `x_k` as a centered product of `r-1` fixed role
observables at mutually escaping internal gaps.  Hence no theorem about
marked translates alone can replace that representation.

---

## 5. Retaining the nonlinear row law still permits a soft common core

A Banach spreading model treats each raw product `R_(1,m)` as one vector and
forgets its factorization.  One can retain the factorization by extracting
the complete finite laws of the role vector

```text
Y_m=(U^(t_i(m)-t_1(m))f_i)_(i=1)^(r-1).              (5.1)
```

All fixed continuous lattice polynomials in finitely many rows can be put
in one Ramsey diagonal.  The resulting row-index law is exchangeable and
hence conditionally iid.  Lower-order mixing identifies every proper
within-row marginal as product.  It does not force the conditional law of
the full row product to be constant.

The following fixed-system model is exact.  It is used only to test the
stronger lattice-law invariant, not to repeat the empirical-kernel or
Cesaro arguments of R-094/R-271.

Fix `s=r-1` and `0<|rho|<=1`.  In one countable-track Bernoulli shift, at
each time `t` take mutually independent variables

```text
A_t                         a fair sign,
E_(m,t)                     a sign of mean rho,
R_(m,i,t)                   fair signs, 1<=i<s.       (5.2)
```

Set

```text
Y_(m,i,t)=R_(m,i,t)                                  (i<s),
Y_(m,s,t)=A_tE_(m,t)product_(i<s)R_(m,i,t),
H_(m,t)=product_(i=1)^sY_(m,i,t)=A_tE_(m,t).          (5.3)
```

Every proper subrow is fair product.  Conditional on `A_t`, the complete
rows are iid, and

```text
E(A_0H_(m,0))=rho.                                    (5.4)
```

Choose distinct integers `n_m` and put

```text
x_m=U^(-n_m)H_(m,0),
w_m=U^(n_m)x_m=H_(m,0).                               (5.5)
```

The `x_m` are iid fair signs: their time coordinates are distinct and all
track variables are independent.  Hence they have exactly the iid lattice
spreading law, the `ell2` Banach model, maximal uniform integrability, and
the martingale-difference model.  Nevertheless (5.4)--(5.5) give the fixed
nonzero reanchored pairing, and (5.3) retains the nonlinear product of all
roles exactly.

This transformation is Bernoulli and mixing of all orders.  It is not a
counterexample because `Y_(m,i,0)` depends on the replica label `m`.
Equivalently, the row prototypes are moved by commuting track permutations,
not obtained from one fixed list `f_1,...,f_s` using only powers of the
cyclic time shift.  The model proves that conditional iid, full lattice-law
spreading, martingale differences, and top multiplication do not force a
compact or lower-role core once that provenance is forgotten.

At the hard endpoint `rho=1`, the simpler pair stress (4.6)--(4.7) already
has `w_m=A_0` for every `m`.  Adding the parity shares in (5.3) shows why a
hard common product is compatible with proper row marginals in the
multi-track language.

---

## 6. Requested system stresses

### 6.1 Rademacher and XOR arrays

Independent Rademachers are the canonical equiintegrable `ell2` branch in
every finite `L^p`; their lattice moduli are all one, not disjoint.  The hard
XOR law makes the product of a full row a common sign while every proper
subrow is product.  Independent rows conditional on that sign therefore
have the same Banach spreading geometry as iid rows.  Section 5 realizes
the noisy and hard forms in one all-orders-mixing Bernoulli system, but on
replica-labelled tracks.

Conversely, take fixed cylinder signs `f_1,...,f_s` in an ordinary Bernoulli
shift and choose physical rows whose coordinate supports are disjoint
across rows and within each proper row.  Their raw products are exact iid
Rademachers and satisfy every conclusion of Sections 2--3.  Their
reanchored top pairing with a fixed endpoint is zero once all cylinder
supports separate.  The good case and the origin-free bad stress have the
same `L^p` and scalar spreading invariants.

### 6.2 Restricted-growth mixing rank one at zero entropy

R-075 uses a restricted-growth staircase rank-one automorphism with spacer
vector `(0,1,...,r_j-1)`, `r_j->infinity`, and

```text
r_j^2/h_j->0.                                         (6.1)
```

It is mixing and has entropy zero.  Choose its fair binary generator `G`.
For every remote cutoff `N`, the future half-line generates `G`; hence one
can choose a finite interval `[N,L_N]` and a centered conditional-expectation
decoder `D_N`, `|D_N|<=1`, such that

```text
||D_N-G||_2->0.                                       (6.2)
```

The cutoffs can be chosen recursively so that these physical decoding
windows are pairwise disjoint.  Normalize their left endpoints:

```text
x_N=U^(-N)D_N.                                        (6.3)
```

Then

```text
||x_N-U^(-N)G||_2->0,
x_N weakly ->0,
||x_N||_2->1,
U^N x_N=D_N->G strongly.                              (6.4)
```

Thus this actual one-system, one-generator, zero-entropy rank-one model has
the complete weak-null/`ell2`/unbounded-reanchoring pattern.  By Theorem 2.1
it has a martingale-difference `ell2` subsequence; rank one and uniform
integrability do not create a compact branch.  The normalized decoder
length `L_N-N` diverges and its finite sigma-algebra changes with `N`.
Nothing in (6.1) bounds that complexity in terms of the arbitrary bad-row
gaps.

This is not a multiple-mixing counterexample.  Its decoders are growing
finite-window functions of the fixed name, not products of the fixed
number `r-1` of one-site role observables in (1.2).  It exactly refutes a
promotion from equiintegrability, martingale differences, zero entropy, or
rank-one tower origin to compact-template reanchoring.

### 6.3 Slowly mixing Gaussian systems

Let `(X_n)` be a mixing stationary Gaussian process with covariance
`gamma(n)->0`, as slowly as desired, and take the bounded coordinate sign
`G=sign(X_0)`.  For a sufficiently sparse subsequence `n_k`, every fixed
joint Gaussian block at the times `n_(k_1),...,n_(k_s)` approaches the
independent Gaussian law.  Therefore `(U^(n_k)G)` has the iid Rademacher
lattice-spreading limit and the `ell2` Banach model.  The raw translate
stress

```text
x_k=U^(-n_k)G,
U^(n_k)x_k=G                                           (6.5)
```

again gives exact unbounded reanchoring with one fixed observable.

The covariance may be chosen with no useful rate, for example from a
positive density

```text
w(theta)=1+2sum_j a_j cos(N_j theta),
2sum_j a_j<1,
```

where `N_j` grows so rapidly that `N_j a_j->infinity`.  Spreading thinning
simply moves farther out and forgets this rate.  Products of a fixed finite
number of separated Gaussian sign blocks also have independent spreading
limits and zero top defect because Gaussian mixing is mixing of all orders.
Thus slow mixing changes neither branch of the `L^p` classification.

### 6.4 Actual Bernoulli translates versus actual boundary products

There are two distinct Bernoulli tests.

1. `x_k=U^(-n_k)G` has exact cyclic origin and exact top reanchoring, but no
   internal `r-1`-factor boundary word.
2. Products of a fixed list of cylinder observables over cross-separated
   rows have the exact internal boundary word and iid `ell2` spreading, but
   their top reanchoring coefficient is zero by disjoint-coordinate
   independence.

Any proposed lattice invariant shared by these two sequences cannot decide
the missing implication.  It must retain simultaneously the fixed role
factorization and the index-dependent reanchoring, which ordinary spreading
models separate.

---

## 7. Why changing `p`, type/cotype, or lattice language does not help

For `p>2`, `L^p` has type `2` and cotype `p`.  The boundary subsequence is
an `ell2` sequence, so it lies in the optimal type branch and violates no
type/cotype inequality.  The square-function proof of Theorem 2.1 already
uses all the martingale type available from the lattice.

For `1<p<2`, Rademacher sequences still have `ell2` spreading by
Khintchine, while the disjoint `ellp` branch again requires shrinking
supports and is incompatible with the uniform `L^infinity` bound plus
norm-one modulus.  At `p=1`, uniform integrability gives weak compactness
by Dunford--Pettis but not norm compactness; Rademachers remain the exact
counterexample.  At `p=infinity`, mixing supplies only the natural
`sigma(L^infinity,L^1)` weak-star convergence, not weak convergence against
the full dual, and neither Kadec--Pelczynski nor reflexive spreading
compactness applies.

Taking larger and larger finite `p` is not a diagonal remedy.  The
martingale/Khintchine constants grow with `p`, and the limits are taken for
each fixed number of spreading vectors before `p` changes.  For
Rademachers, fixed-`p` sums grow like `sqrt(N)`, while the `L^infinity` norm
of the same sum is `N`; exchanging `p->infinity` with `N->infinity` is
exactly an unlicensed moving-norm limit.

Finally, enriching a spreading model by all lattice polynomials records the
exchangeable law of the unanchored variables.  Section 3 shows that this law
may even be iid.  Enriching it by complete row polynomials gives the
conditionally iid noisy-parity law of Section 5.  Neither language contains
the varying unary operation `U^(n_m)` unless that operation is added on the
diagonal, where Theorem 4.1 says it is unbounded.

---

## 8. Quantifier and provenance audit

1. **Subsequence versus ordinary convergence.**  A failure of ordinary
   order-`r` mixing gives one bad subsequence.  Further Kadec--Pelczynski,
   martingale, and Ramsey thinnings are legitimate because the nonzero top
   coefficient has first been made convergent.  The results do not assert
   convergence along the discarded rows.
2. **Spreading quantifiers.**  The Brunel--Sucheston and law-spreading
   limits control every fixed arity and fixed finite list of coefficients
   as the first retained index tends to infinity.  They do not control an
   arity growing with the index or a time operation selected after the
   index.  The target has fixed arity `r`, but its reanchoring exponent is
   precisely the moving label `n_m`.
3. **Fixed versus moving observables.**  The finite-role functions in (1.2)
   are fixed.  The multi-track parity stress changes role tracks with `m`;
   the rank-one stress changes the finite decoder window and rule with `N`;
   the translate stress keeps one fixed observable but has no finite-role
   product.  None is called a counterexample to the conjecture.
4. **Signed and unequal times.**  Ordering uses one finite-permutation
   subsequence and a common shift.  All internal adjacent gaps may grow at
   unrelated rates.  Cross-row thinning avoids finitely many previously
   chosen signed times and requires no positive-cone assumption beyond the
   normalized first gap used in reanchoring.
5. **No rate or averaging.**  The martingale extraction uses weak
   convergence and finite-dimensional projections.  The iid law extraction
   is Ramsey/de Finetti and subsequential.  No Cesaro conclusion, mixing
   rate, or uniform mixing coefficient for moving joins is invoked.

---

## 9. Comparison with R-071, R-094, and R-271

R-071 proves a general finite-law spreading extraction and then tests
Laurent endpoint certificates.  The new boundary-specific observation here
is that asymptotic sign structure plus weak orthogonality forces the scalar
spreading law all the way to iid Rademachers, yet the bad reanchored
coefficient survives outside that law.

R-094 averages complete rows to an equivariant empirical kernel and finds a
noncompact autonomous soft core.  No empirical measure or Banach--Saks
average is used here.  Theorem 2.1 classifies the **raw** boundary sequence
as an equiintegrable martingale/`ell2` sequence, and Theorem 4.1 identifies
the marked operation lost before any averaging.

R-271 shows that tensor lifts average to zero while diagonal pointwise
multiplication is nonclosable.  Theorem 4.1 concerns a different map:
`x_m ->U^(n_m)x_m` is already unbounded on the `ell2` spreading span before
the role factors are tensorized or multiplied.  The noisy-parity model is
reused only as an adversarial law for the stronger lattice invariant, not
as another tensor/Cesaro argument.

---

## 10. Exact frontier and theorem strength

The strongest unconditional conclusions are now:

```text
boundary states
 -> uniformly p-equiintegrable, no disjoint branch
 -> bounded martingale-difference approximation
 -> ell2 Brunel--Sucheston spreading model
 -> iid fair scalar lattice-spreading law.            (10.1)
```

All four conclusions coexist with a fixed nonzero reanchored coefficient.
The coefficient forces the reanchoring rule to be unbounded on the
spreading space by (4.4); it does not force a compact component of the raw
sequence.

A successful Banach-lattice reopening would need a **factorization-marked
spreading theorem** saying that, for the particular recursion

```text
x_m=Q M_(f_1)U^(g_2(m))Q M_(f_2)...
                   U^(g_(r-1)(m))f_(r-1),             (10.2)
```

the diagonal family `U^(g_1(m))` acts boundedly, or has a fixed finite-role
component, on some spreading/lattice completion which still makes (10.2)
continuous.  Boundedness would contradict (4.4) and hence prove the desired
order step.

At `r=3`, however, the forbidden coefficient is exactly

```text
<f_0,U^g Q(f_1U^h f_2)>
 =int f_0 U^g f_1 U^(g+h)f_2 dmu.                    (10.3)
```

Showing that it vanishes for all `g,h->infinity` is precisely threefold
mixing.  The translate and rank-one decoder stresses prove that no theorem
about weak-null `L^p` geometry, martingale differences, lattice spreading,
or marked reanchoring alone can establish (10.3).  Requiring the fixed-role
factorization (10.2) restores exactly the unresolved one-orbit content.

Thus the `L^p` route gives an exact classification and an exact no-go, but
no least-failed-order descent.
