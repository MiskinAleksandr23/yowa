# R-579: operator diagonal factorization and the nonreflexive boundary

## 0. Verdict

There is an exact, gap-uniform tensor factorization of every multiple
correlation, but it lives in precisely the tensor geometries which retain
the singular diagonal.

For `A=L^infinity(X,mu)`, `H=L^2(X,mu)`, and Koopman operator `U`, an
`r`-point correlation is simultaneously:

* a coefficient of the external `Z^(r-1)` action on an `r`-fold
  projective tensor product of `L^r` spaces, with coefficient norm one;
* a coefficient of the external action on the Haagerup tensor product of
  `A`, where multiplication is completely contractive;
* the trace of one closed alternating word in `A crossed_product Z`.

These representations have zero approximation error and constants
independent of all moving gaps.  This is the positive result of the route.
It does **not** yield a reflexive or Hilbert `C_0` coefficient.  The natural
projective cyclic orbit contains an isometric `ell^1` sequence even when
all configurations indexing that sequence are pairwise separated.
Hilbert/fusion geometry makes the relevant diagonal averages tend to zero,
but raw multiplication is then unbounded and nonclosable.  Projective and
Haagerup geometry makes multiplication bounded, but keeps those averages
at norm one.

Finite measurable partitions approximate each fixed list of observables
with an error uniform over every time tuple.  The failure is not the usual
set-approximation step.  The finite diagonal densities have Hilbert and
`L^q`, `q>1`, norms diverging under refinement; a fixed matrix compression
also loses a word once its range exceeds the matrix window.  Even at one
fixed finite alphabet, the parity law has all proper marginals product and
a nonzero top moment.  Thus finite regularization leaves the same
compatibility question.

Neither inclusion theory nor generic weakly-almost-periodic/Hilbert
factorization closes the gap.  The Cartan inclusion `A subset A crossed_product
Z` is not mixing.  The group masa `L(Z)` is mixing when `T` is mixing, but
only for fixed outer coefficients.  The positive-definite function

```text
phi(n_1,...,n_k)=1_(n_1+...+n_k=0)                           (0.1)
```

is a Hilbert/WAP coefficient whose restriction to every coordinate line is
`C_0`, yet it equals one on an explicit pairwise-separated ray.  It is an
abstract stress, not a dynamical counterexample, and shows exactly why a
generic reflexive factor is weaker than an external product `C_0` factor.

The first missing assertion is an origin-sensitive, cone-uniform
regularization of the diagonal multiplication state through the external
product Koopman representation.  Such an assertion would already give the
required higher-order correlation limit; none of the norms audited here
proves it.

No order descent or multiple-mixing theorem is claimed.

---

## 1. Exact alternating-operator and crossed-product words

Let `alpha` be the automorphism of `A`, let `U` implement it on `H`, and
write `M_a` for multiplication by `a`.  Thus

```text
U M_a U^(-1)=M_(alpha(a)),          U1=1.                    (1.1)
```

Given arbitrary distinct times, pass to one of the finitely many orderings
and translate the smallest time to zero.  Write the ordered positions as

```text
0=t_0<t_1<...<t_(r-1),
g_j=t_j-t_(j-1).                                             (1.2)
```

Pairwise separation is exactly

```text
min_(1<=j<r) g_j -> infinity.                               (1.3)
```

For fixed bounded letters,

```text
C(t)=tau(a_0 alpha^(t_1)(a_1)...alpha^(t_(r-1))(a_(r-1)))
    =<1,M_(a_0)U^(g_1)M_(a_1)U^(g_2)...
             U^(g_(r-1))M_(a_(r-1))1>.                     (1.4)
```

No time is required to be positive before the common translation, and a
failed arbitrary signed sequence has a subsequence with one fixed ordering.

Let

```text
M=A crossed_product_alpha Z,
u a u^*=alpha(a),
tau_M(a u^n)=1_(n=0)tau_A(a).                               (1.5)
```

Closing the operator word gives

```text
W_t=a_0u^(g_1)a_1u^(g_2)...a_(r-1)u^(-sum_j g_j),
tau_M(W_t)=C(t).                                            (1.6)
```

For an arbitrary ordering `pi`, replace the gaps by
`d_j=t_(pi(j))-t_(pi(j-1))` and close with the negative total.  Equation
(1.6) remains exact.  Therefore a theorem saying that all such fixed-letter
closed words factor in the regime (1.3) is not an operator-algebraic
reduction of the problem: it is precisely mixing of order `r`.

---

## 2. The exact projective and Haagerup coefficients

### 2.1 Projective `L^r` factorization

Put `k=r-1` and

```text
E_r=L^r(mu) tensor_pi ... tensor_pi L^r(mu)       (r factors),
rho(n_1,...,n_k)=I tensor U^(n_1) tensor ... tensor U^(n_k),
xi=a_0 tensor ... tensor a_k.                              (2.1)
```

Define on elementary tensors

```text
Lambda(x_0 tensor ... tensor x_k)=int_X product_i x_i dmu. (2.2)
```

Holder's inequality gives

```text
|Lambda(x_0 tensor ... tensor x_k)|<=product_i||x_i||_r,
||Lambda||=1.                                               (2.3)
```

Each `rho(n)` is a positive surjective isometry and

```text
C(n)=Lambda(rho(n)xi),
|C(n)|<=product_i||a_i||_r.                                 (2.4)
```

The bound is exact and independent of every gap.  It is not a decay
estimate.  Although each `L^r` factor is reflexive, its projective tensor
product need not be reflexive.

### 2.2 Haagerup factorization

On the operator-space tensor product, iterated multiplication is completely
contractive:

```text
m:A tensor_h ... tensor_h A -> A,
m(x_0 tensor ... tensor x_k)=x_0...x_k.                     (2.5)
```

For two factors this follows from

```text
||sum_j x_jy_j||
 <=||sum_j x_jx_j^*||^(1/2)||sum_j y_j^*y_j||^(1/2),        (2.6)
```

and iteration handles all `r`.  Automorphisms are complete isometries on
each coordinate, so

```text
C(n)=(tau o m)(rho_h(n)(a_0 tensor ... tensor a_k)),
||tau o m||=1.                                              (2.7)
```

Again this is an exact external-group coefficient with a dimension-free,
gap-free bound.  Haagerup space is not the product Koopman Hilbert space,
and its bounded multiplication functional is exactly what retains the
diagonal.

### 2.3 Why this does not contradict the singularity diagnosis

The corrected distinction is:

```text
projective/Haagerup factorization: exact, uniform, nonreflexive;
product-Hilbert C_0 factorization: unavailable.              (2.8)
```

It would be wrong to say that no bounded tensor factorization exists.  The
failure occurs only when one tries to keep both Hilbert weak-nullity and
continuous multiplication.

---

## 3. The product Koopman representation and the unbounded diagonal

Let `H_0=L^2_0(mu)` and let `U_0=U|H_0`.  Twofold mixing is exactly

```text
<U_0^n f,g> ->0                 as |n|->infinity             (3.1)
```

for every fixed `f,g in H_0`.  Hence the external tensor representation

```text
pi_prod(n_1,...,n_k)
 =U_0^(n_1) tensor_2 ... tensor_2 U_0^(n_k)                  (3.2)
```

is a `C_0` representation of `Z^k`: coefficients of elementary vectors
are products of `C_0(Z)` coefficients, and finite tensor sums are dense.
Any fixed coefficient of (3.2) vanishes whenever the configuration-group
argument escapes, in particular on every pairwise-separated sequence.

The multiple correlation is not a coefficient of (3.2) by the natural
diagonal construction.  On `H=L^2(mu)`, the multilinear diagonal form

```text
D(x_0,...,x_k)=int_X product_i x_i dmu                       (3.3)
```

does not extend to a bounded functional on `H tensor_2 ... tensor_2 H` in
the nonatomic case.  To see the exact blow-up, partition `X` into `N`
equal sets `E_j` and put `e_j=sqrt(N)1_(E_j)`.  The tensors
`e_j tensor ... tensor e_j` are orthonormal.  For

```text
v_N=N^(-1/2)sum_(j=1)^N e_j tensor ... tensor e_j,
```

one has

```text
||v_N||_2=1,
D(v_N)=N^((r-1)/2).                                         (3.4)
```

Thus no partition-independent Hilbert vector represents the diagonal.
For `r=3` and one fixed nonzero bounded anchor `a_0`, the bilinear form
`(x,y)|->tau(a_0xy)` is represented by the multiplication operator
`M_(a_0)`.  On a nonatomic positive-measure region where
`|a_0|>=epsilon`, infinitely many orthogonal normalized indicators show
that `M_(a_0)` is not compact and belongs to no finite Schatten class.
Moving from trace-class/projective geometry to a reflexive Schatten class
therefore loses the coefficient functional.

For a nontrivial mixing standard probability system, nonatomicity costs no
extra assumption.  An invertible mixing system with an atom is ergodic on
a finite orbit of equal atoms; mixing forces that orbit to have one point.
The one-point case is trivial.

---

## 4. The natural cyclic orbit remains nonreflexive on the proper cone

The failure is not confined to coincident configurations.  In a two-sided
Bernoulli system let `(q_j)_(j in Z)` be the coordinate Rademacher signs.
In

```text
L^2 tensor_pi L^2 ~= S_1,
```

the orbit of `q_0 tensor q_0` under the external `Z^2` action contains

```text
q_n tensor q_m.                                             (4.1)
```

Under the trace-class identification these are rank-one matrix units.  The
sequence

```text
x_j=q_j tensor q_(-j),             j>=1,                    (4.2)
```

has distinct row and column indices, so for every finite scalar family

```text
||sum_j c_j x_j||_pi=sum_j|c_j|.                            (4.3)
```

Yet the indexing configurations `{0,j,-j}` have minimum pairwise distance
`j`.  Thus even the part of this natural cyclic orbit generated along a
fully pairwise-proper ray contains `ell^1` isometrically and is not
reflexive.

This is a norm stress, not a failure of Bernoulli multiple mixing.  For the
anchor `a_0=1`, the diagonal functional annihilates (4.2), since
`tau(q_jq_(-j))=0`.  A scalar WAP quotient may discard the offending
`ell^1`; what it does not retain is the external product and multiplication
structure needed for order descent.

The underlying obstruction is the same trace-class/nonclosability boundary
already present in the earlier operator rounds, not a new counterexample.
R-579 adds the observation that the natural `ell^1` orbit can be chosen
inside the pairwise-proper cone.

This is also consistent with R-123's sharper least-failed-order diagnosis:
there a surviving derivative row forces the relevant conditional/joining
operator to be noncompact, because it pairs two weakly-null tensor blocks
nontrivially.  R-579 does not upgrade that noncompactness into a
contradiction; the identity paired along an orthonormal sequence remains
the exact abstract model.

---

## 5. Diagonal states, graph joinings, and finite partitions

### 5.1 Singular graph origin

For a tuple `n=(0,n_1,...,n_k)`, the off-diagonal graph joining is

```text
gamma_n=(Id,T^(n_1),...,T^(n_k))_*mu.                       (5.1)
```

If `mu` is nonatomic, `gamma_n` is singular with respect to
`mu^r`: its graph has `gamma_n`-mass one and product mass zero.  This
remains true for every finite tuple, even though twofold mixing makes every
two-coordinate marginal converge weakly on fixed rectangles to product.
There is no convergence in total variation, predual norm, or any uniformly
absolutely-continuous density class.

The multiplication state is the coincident diagonal

```text
Delta_r(a_0 tensor ... tensor a_(r-1))=tau(a_0...a_(r-1)).  (5.2)
```

It is a norm-one state on the algebraic/projective/Haagerup product but is
singular as a state relative to the spatial product measure.

### 5.2 Exact finite-partition density

Let `P={E_1,...,E_N}` have atom probabilities `p_j>0`.  Relative to the
product trace on the finite algebra generated by `P`, the restriction of
`Delta_r` has density

```text
d_P=sum_(j=1)^N p_j^(1-r) 1_(E_j) tensor ... tensor 1_(E_j).
                                                                  (5.3)
```

Consequently

```text
||d_P||_1=1,
||d_P||_q^q=sum_j p_j^(r+q(1-r)),             1<q<infinity. (5.4)
```

For `N` equal atoms,

```text
||d_P||_q=N^((r-1)(1-1/q)),
||d_P||_2=N^((r-1)/2),
||d_P||_infinity=N^(r-1).                                  (5.5)
```

Thus `L^1`, projective, and Haagerup normalization remains one, while every
reflexive `L^q` regularization loses uniformity under refinement.

### 5.3 Fixed-observable approximation is uniform in the times

There is nevertheless a legitimate uniform approximation lemma.  If
`||a_i||_infinity,||b_i||_infinity<=1`, invariance and telescoping give

```text
sup_(n_0,...,n_(r-1))
 |tau(product_i alpha^(n_i)(a_i))
       -tau(product_i alpha^(n_i)(b_i))|
 <=sum_i||a_i-b_i||_1.                                    (5.6)
```

Hence a fixed finite partition may approximate the finitely many fixed
letters with an error uniform over all moving tuples.  No generating-
algebra error is hidden here.

What does not follow is a fixed finite-dimensional representation of all
translated partition algebras.  `alpha^n(P)` moves with `n`; the join of
the translated partitions and its diagonal vector depend on the current
tuple.  Pairwise mixing controls pair tables for fixed atoms, not the full
`r`-table.

### 5.4 Finite parity and singular XOR stresses

Let `X_1,...,X_(r-1)` be independent fair signs and put

```text
X_r=product_(i=1)^(r-1)X_i.                                (5.7)
```

Every proper marginal of `(X_1,...,X_r)` is product, while

```text
E product_(i=1)^r X_i=1.                                   (5.8)
```

So even one fixed finite alphabet and bounded finite-dimensional diagonal
norm do not turn proper-marginal convergence into a top-moment estimate.

There is a nonatomic joining version.  Let
`K={0,1}^Z` with Haar measure and Bernoulli shift, and take the law of

```text
(x,y,x+y).                                                  (5.9)
```

All three pair marginals are Haar product, the joining is invariant under
the diagonal shift, and the coordinate character satisfies a hard top XOR
relation.  The joining is supported on a product-null graph and is
singular.  On the partition by the first `N` bits, its density relative to
Haar product is `2^N` on a set of product measure `2^(-N)`, so

```text
||d_N||_1=1,             ||d_N||_2=2^(N/2).                (5.10)
```

This is an invariant pairwise-independent self-joining of a mixing
Bernoulli transformation.  It is not asserted to be an off-diagonal limit
of powers of that transformation.  It tests only arguments which forget
the narrower graph-limit origin.

---

## 6. Finite matrix and hyperfinite compression is tuple-dependent

Let the closed crossed-product word (1.6) have partial exponent sums

```text
p_0=0,
p_j=g_1+...+g_j                (1<=j<r),
p_r=0.                                                       (6.1)
```

Compress the regular crossed-product representation factor by factor to
`F_H={0,...,H-1}`.  A diagonal matrix path survives precisely at indices
in

```text
I_H=intersection_(j=0)^r(F_H+p_j).                           (6.2)
```

Writing `D=max_j p_j-min_j p_j`, exact path counting gives

```text
tr_H(W_(t,H))=(1-D/H)_+ tau_M(W_t).                          (6.3)
```

For a pairwise-separated moving tuple, `D` tends to infinity.  Every fixed
matrix window eventually records zero even if the uncompressed trace is
nonzero.  Recovering the trace requires choosing `H` after the tuple, with
`H>>D`.  Hyperfiniteness provides pointwise finite matrix models, not one
stage uniform in all moving gaps.

Equation (6.3) is separate from (5.6): finite partitions approximate the
fixed coefficient letters uniformly, whereas compression of the unbounded
implementing powers is not uniform.

---

## 7. Which crossed-product inclusion is mixing?

### 7.1 The Cartan inclusion `A subset M` is not mixing

For a nontrivial mixing system, `A` is diffuse.  Choose weakly-null
unitaries `v_j in A`.  Since the implementing unitary normalizes `A`,

```text
E_A(u v_j u^*)=alpha(v_j),
||E_A(u v_j u^*)||_2=1.                                    (7.1)
```

Thus the Cartan inclusion is regular and fails the standard mixing-
subalgebra condition.  No mixing-inclusion theorem for `A subset M` is
available.

### 7.2 The group masa has only fixed-coefficient mixing

Let `B=W^*(u)`.  For monomials `x=a u^p`, `y=c u^q`, and
`v=sum_k vhat(k)u^k in B`, direct multiplication gives

```text
E_B(xvy)-E_B(x)vE_B(y)
 =sum_k vhat(k)
   [tau_A(a alpha^(p+k)(c))-tau_A(a)tau_A(c)]u^(p+k+q),      (7.2)

||...||_2^2
 =sum_k|vhat(k)|^2
  |tau_A(a alpha^(p+k)(c))-tau_A(a)tau_A(c)|^2.             (7.3)
```

Twofold mixing therefore gives strong mixing/asymptotic homomorphism of
`B subset M` for **fixed** `x,y`.  It gives no unit-ball estimate.  If `w`
is a centered unitary and

```text
x_n=alpha^n(w^*),
```

then

```text
E_B(x_nu^n w)=u^n,
||E_B(x_nu^n w)||_2=1.                                     (7.4)
```

Grouping all but one part of a multiple word into an outer coefficient
makes that coefficient depend on the other moving gaps and invokes exactly
the false uniformity in (7.4).  The fixed letters in the original target
do not make those grouped blocks fixed.

---

## 8. Relative tensor products and the collision contraction

### 8.1 Graph correspondences fuse without decay

For `n in Z`, let `H_n=L^2(A)` with standard left action and right action

```text
xi . a=xi alpha^n(a).                                       (8.1)
```

The balanced map

```text
F_(n,m):H_n tensor_A H_m -> H_(n+m),
F_(n,m)(xi tensor eta)=xi alpha^n(eta)                      (8.2)
```

is well defined and unitary.  Indeed both representatives of the balancing
relation map to `xi alpha^n(a eta)`, and the right action becomes twisted by
`alpha^(n+m)`.  Consequently

```text
H_n tensor_A H_m ~=H_(n+m),
H_n tensor_A H_(-n) ~=H_0.                                 (8.3)
```

Fusion records exact exponent addition, including resonant cancellation;
it creates no small norm from mixing.  A closed word always fuses back to
the zero sector, where the trace contraction is evaluated.

### 8.2 Hilbert/fusion versus multiplication-continuous norms

In a Bernoulli crossed product, take independent signs `r_j` and

```text
q_n=r_0r_n.
```

Then for `B=W^*(u)`,

```text
E_B(q_n^*q_m)=delta_(n,m)1.                                 (8.4)
```

The vectors `t_n=q_n tensor_B q_n` are orthonormal in Connes fusion, but
algebraic multiplication sends every one to `1`.  Hence

```text
z_N=N^(-1)sum_(n=1)^N t_n,
||z_N||_(fusion)=N^(-1/2),
m(z_N)=1.                                                   (8.5)
```

Raw multiplication is nonclosable in fusion norm.  For the same algebraic
average in the projective or (relative normal) Haagerup product,

```text
||z_N||_pi=||z_N||_h=1.                                    (8.6)
```

The upper bounds follow respectively from the displayed average and the
row-column factorization `q_n/sqrt(N)`.  The lower bound follows because
multiplication is contractive and maps `z_N` to `1`.

Thus the topology with Hilbert weak-nullity loses multiplication, and the
topology with bounded multiplication loses Hilbert decay.  This is the
same exact nonclosability mechanism already isolated in the earlier
projective/Haagerup/fusion rounds; it is used here as an audit, not renamed
as new progress.

---

## 9. WAP, generic Hilbert coefficients, and the resonant kernel

A scalar WAP factorization, even when available, is weaker than the
external product representation (3.2).  WAP controls iterated limits; it
does not control a prescribed same-index diagonal.  Generic Hilbert
coefficients can also have nonproper kernels.

There is a legitimate positive statement at arity three: if `T` is
twofold mixing and `f_0,f_1,f_2` are fixed bounded functions, then

```text
c(n,m)=int f_0 alpha^n(f_1)alpha^m(f_2)dmu
```

belongs to `WAP(Z^2)`.  The verified proof uses Grothendieck's double-limit
criterion: after subsequences, the root differences in each indexing
sequence determine a partition of the three labels; mixing factors every
remote proper block, and the two possible iterated limits agree.  Its exact
conclusion is WAP membership, not `C_0`, Fourier--Stieltjes membership, or
decay on the pairwise-proper cone.  No unproved all-arity extension of this
statement is used below.

Indeed, even genuine all-orders-mixing Bernoulli triple correlations need
not belong to `B(Z^2)`; the previously verified regenerative example lies
in `c_0(Z^2) setminus B(Z^2)`.  Thus a universal Hilbert coefficient lift
is too strong even when the desired correlation limit happens to hold.

Let `G=Z^k`, `k>=2`, and let `S:G->Z` be coordinate summation.  On
`ell^2(Z)` define

```text
pi(g)=lambda(S(g)),
phi(g)=<pi(g)delta_0,delta_0>=1_(S(g)=0).                    (9.1)
```

This proves positive definiteness directly.  Equivalently,

```text
phi(h-g)=1_(S(h)=S(g)),                                    (9.2)
```

so every finite Gram matrix is a union of all-one blocks.  The restriction
of `phi` to any one coordinate with all other coordinates fixed is a point
mass and belongs to `C_0(Z)`.

Nevertheless put

```text
v_t=t(1,2,...,k-1,-k(k-1)/2).                              (9.3)
```

The `k+1` time labels `{0}` together with the coordinates of `v_t` are
pairwise separated with minimum distance at least `t`, while

```text
S(v_t)=0,                 phi(v_t)=1.                       (9.4)
```

Thus (9.1) is tested on the exact pairwise-proper cone, not merely on a
collision direction.  It shows:

```text
positive definite + WAP + coordinatewise C_0
    does not imply decay on pairwise-proper configurations. (9.5)
```

The kernel is an abstract representation stress.  It is not claimed to be
the multiple correlation of a mixing `Z`-automorphism.  The external
product representation (3.2) has no such summation kernel because its group
homomorphism is proper coordinatewise on the full product.  A successful
factorization must retain that external-product origin rather than merely
produce some reflexive or Hilbert representation.

---

## 10. Exact conditional compactness statements

The audit does leave useful special criteria.

For `r=3`, fix centered `f_1,f_2` and let `H_i` be their cyclic Koopman
subspaces.  The bilinear diagonal form with anchor `f_0` defines the
compressed multiplication operator

```text
K_(f_0):H_2 -> conjugate(H_1),
<x,K_(f_0)y>=tau(f_0xy).                                    (10.1)
```

If `K_(f_0)` is compact, then mixing gives
`U^m f_2 ->0` weakly, so

```text
||K_(f_0)U^m f_2||_2->0,
sup_n|tau(f_0 U^n f_1 U^m f_2)|->0.                         (10.2)
```

This is a rigorous uniform triple-mixing criterion for that fixed triple.
It is not automatic: with `f_0=1` and the same infinite-dimensional cyclic
space on both sides, (10.1) can be the identity.  Requiring compactness for
all anchors and cyclic subspaces is stronger than needed and false even in
all-orders-mixing Bernoulli systems because it also tries to kill collision
directions.

At a hypothetical least failed order, R-123 already shows in the relevant
groupings that a persistent defect produces a noncompact conditional
operator.  Therefore (10.2) is the positive side of an already exact
compact/noncompact boundary, not a new descent mechanism.

At general arity, a finite-type approximation of the diagonal form,
uniform on the relevant external orbit set, would similarly write the
correlation up to `epsilon` as a finite sum of products of fixed Koopman
coefficients.  Those products vanish on the separated cone by (3.1).
The projective and Haagerup norm bounds do not provide such a finite-type
approximation; the proper-cone `ell^1` sequence (4.2) shows why natural
reflexive compactness is unavailable before taking a scalar quotient.

The genuinely useful missing statement would have to be cone-restricted:
regularize the diagonal only on the off-diagonal orbit points, with fixed
factor vectors and a uniform error, while allowing collision directions to
remain singular.  Proving that statement for every fixed list of
observables is already a higher-order mixing mechanism, not a consequence
of the audited norms.

---

## 11. Quantifier and scope audit

1. Sorting uses only a finite-permutation subsequence; common translation
   preserves negative-time configurations and pairwise separation.
2. Projective and Haagerup constants are exactly uniform in the gaps, but
   contain no factor tending to zero.
3. Twofold mixing is applied only to fixed Koopman vectors.  The moving
   coefficient in (7.4) is explicitly excluded from any positive use.
4. Finite-partition approximation (5.6) is uniform in every tuple.  Matrix
   compression (6.3) is a different operation and is not uniform.
5. The proper-cone trace-class sequence (4.2), the collision average (8.5),
   the XOR joining (5.9), and the resonant kernel (9.1) are norm or abstract
   stresses.  None is described as a mixing `Z` counterexample.
6. No passage from pairwise-independent joinings to product joinings is
   assumed.
7. A generic WAP/reflexive representation is not confused with the
   external product `C_0` representation.
8. The compactness criterion (10.2) is stated as an additional special
   hypothesis, not inferred from twofold mixing.

## 12. Finite verification

`verify_r579_operator_diagonal.py` independently checks:

* finite-matrix versions of (1.4)--(1.6) for signed gaps;
* the exact interval-compression factor in (6.3);
* finite-partition diagonal densities and all `L^1/L^2` ledgers;
* every proper marginal of finite parity laws and the finite-bit XOR
  joining;
* positive definiteness and pairwise-proper resonance of (9.1);
* the proper-cone trace-class `ell^1` ledger and the collision
  Hilbert/projective/Haagerup norms;
* uniform `L^1` telescoping over all finite time tuples;
* the Cartan-normalizer identity and exact moving-coefficient obstruction.

The checker passes.

## 13. Approach registry entry

* **Mechanism:** factor the diagonal state through external Koopman tensor
  powers, crossed-product inclusions, or relative correspondences.
* **Strongest proved lemma:** exact norm-one projective and Haagerup
  coefficients, exact alternating word, uniform finite-observable
  approximation, and the conditional compact-slice criterion (10.2).
* **Exact unresolved step:** a cone-uniform finite-type/Hilbert
  regularization of diagonal multiplication which keeps one fixed external
  product representation and is allowed to remain singular on collisions.
* **Strength:** the unrestricted fixed-letter version yields the desired
  order-`r` limit; global `C_0` factorization is stronger because it also
  kills collision configurations.
* **Concrete tests:** Bernoulli proper-cone matrix units, collision
  nonclosability, finite parity, Haar XOR, resonant subgroup coefficients,
  and interval compressions.
* **Remaining objection:** all available multiplication-continuous norms
  retain the diagonal; all Hilbert/reflexive norms lose its bounded
  contraction.  No audited structure distinguishes off-diagonal graph
  clusters from the XOR stress strongly enough to close this step.

**Status:** completed/registered as an exact positive nonreflexive
factorization and negative uniform-regularization audit; no multiple-mixing
conclusion.
