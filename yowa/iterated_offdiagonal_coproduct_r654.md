# R-654: iterated off-diagonal coproducts and scalar-sum compatibility

## 0. Outcome

Let `r=s+1>=3` be the least failed mixing order of an invertible mixing
transformation `T`.  Normalize one genuinely bad signed row as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                (0.1)
```

where the minimum includes `p_0=0`, and pass to one ordinary graph-joining
subsequence

```text
lambda_m=(Id,T^(p_1(m)),...,T^(p_s(m)))_*mu ->lambda!=mu^r.   (0.2)
```

Every proper marginal of `lambda` is product.  This note gives the exact
coproduct and scalar-sum ledger of (0.2).

1. Disintegrating the marked coordinate from the remote block gives a
   Markov coproduct

   ```text
   calC:L2(mu)->L2(mu^s),
   (calC f)(y)=E_lambda[f(X_0)|Y=y],                  (0.3)
   ```

   with adjoint multilinear product

   ```text
   M(f_1,...,f_s)(x)
      =E_lambda[product_i f_i(X_i)|X_0=x].            (0.4)
   ```

   It obeys the exact diagonal intertwining and proper-face equations

   ```text
   calC U^k=(U^k)^(tensor s)calC,
   E_J calC f=(int f dmu)1       (J proper subset [s]),
   M(...,1,...)=product_(remaining i)int f_i dmu.     (0.5)
   ```

   Its centered part `calC_0:H_0->H_0^(tensor s)` is nonzero.  This is the
   complete static operator content of a least-order defect.

2. There is a genuine relative-product theorem, but only after the order of
   graph limits has been specified.  At `r=3`, form the actual five-point
   graph array at

   ```text
   0,
   a_m+a_l, a_m+b_l, b_m+a_l, b_m+b_l.                (0.6)
   ```

   Sending the outer/root scale first and the second scale afterwards gives
   the Markov tree `(calC tensor calC)calC`.  Reversing the two limits gives
   its leaf transpose.  In general arity,

   ```text
   lim_l lim_m Theta_(m,l) has coproduct
       D=(calC^(tensor s))calC,

   lim_m lim_l Theta_(m,l) has coproduct tau D,       (0.7)
   ```

   where `tau(i,j)=(j,i)`.  Both limits are proved from the finite graph
   arrays; no relative independence is inserted.  Integer addition gives
   only

   ```text
   Theta_(m,l)=tau_*Theta_(l,m),                      (0.8)
   ```

   and therefore does **not** give `D=tau D`.

3. Weak tensor convergence licenses the second limit in (0.7) only after
   the first graph scale has become the fixed contraction `M`.  At a finite
   graph stage, the putative linearization

   ```text
   H(y,z) |-> H(T^a x,T^b x)                          (0.9)
   ```

   is restriction to a null graph and is not a bounded map
   `L2(mu^2)->L2(mu)`.  On an `N`-point uniform space its norm is `sqrt(N)`.
   Thus the scalar tests have no supplied uniformly bounded
   Hilbert/reflexive factorization, and the Grothendieck double-limit
   criterion cannot exchange (0.7).

4. The synchronized diagonal is not either Fubini order.  In (0.6), `m=l`
   has the literal collision

   ```text
   a_m+b_m=b_m+a_m.                                   (0.10)
   ```

   The tree law in (0.7) has leaf marginal `mu^(s^2)`.  For a nontrivial
   mixing system `mu` is nonatomic, so the common diagonal and either tree
   law are mutually singular already on the leaves.  At depth `d`, a
   common-scale scalar sum depends only on the digit multiset and has at
   most `binom(d+s-1,s-1)` distinct times among `s^d` leaves.

5. A different matched projection has an exact square-zero law.  At times

   ```text
   0,p_1(m)+p_1(l),...,p_s(m)+p_s(l),                 (0.11)
   ```

   both independent iterated limits are `mu^r`.  In directional
   ultrafilter notation, if `lambda_p=E_p Delta`, then

   ```text
   E_p lambda_q=lambda_(p+q)=Pi                       (0.12)
   ```

   for all directional `p,q`.  Hence a bad directional cluster is not
   idempotent; every directional idempotent is product.  The synchronized
   pushforward `m |->(m,m)` and the Fubini product ultrafilter are different
   couplings of the indices.

6. None of cocommutativity, coassociativity, stochastic mediality, independent-tree
   extendibility, Kadison equality/inequality, or Gram idempotence closes
   the soft case.  Noisy parity has

   ```text
   calC chi=rho chi^(tensor s)                        (0.13)
   ```

   and is cocommutative, coassociative, and medial for every `rho`, while
   its depth-two coefficient is `rho^(s+1)` and its Kadison defect is
   `1-rho^2`.  Finite nonabelian group multiplication is associative and
   hard but nonmedial; `x*y=x+2y` on `F_3` is medial and Latin but
   nonassociative.

7. A strong classification survives only at a verified hard endpoint.  If
   `calC` is multiplicative, all parastrophes are Latin, and the one-orbit
   sum grid gives `D=tau D`, the operation is medial.  A finite full-support
   model is affine over a finite abelian group by the finite
   Belousov--Evans n-ary theorem (Toyoda--Bruck in arity two).  The same
   algebraic conclusion holds for an
   already strict quasigroup, but a merely conull Borel model is not silently
   promoted to a compact topological group.  If a compact metrizable affine
   realization with Haar measure has separately been obtained, diagonal
   equivariance makes `T` affine and the classical one-generator algebraic
   theorem (every mixing compact-abelian automorphism is mixing of all
   orders) kills the defect without connectedness or finite dimension.
   Almost-everywhere rectification/topologization remains an extra hypothesis
   in the nonatomic Latin case.
   The homogeneous norm-one sign endpoint is eliminated without that
   rectification, for every finite `r` and arbitrary signed rows.

8. Primitive finite-memory Markov completions and finite Freiman
   embeddings realize every one fixed finite set of scalar times as an
   isolated pure-top shape inside an all-orders-mixing `Z`-system.  No
   simultaneous grid-realization theorem is claimed.  The system, memory,
   observable, and embedding change with the shape.  Ledrappier gives the exact
   hard XOR hierarchy for a mixing `Z^2`-action.  These are finite-prefix
   and higher-rank stresses, not counterexamples for one fixed scalar
   `Z`-orbit.

The route therefore yields exact operator and joining equations, including
one licensed Markov-tree composition and one independent square-zero law.
It does not prove multiple mixing.  The first missing equality is the
identification of the two ordered laws in (0.7), or of a synchronized
diagonal with a Fubini composition.  Even the first equality is insufficient
in the soft sector because noisy parity satisfies it.

The finite formulas are checked by
`verify_r654_iterated_coproduct.py`.

---

## 1. Least-order normalization and the Markov coproduct

Put `U^n f=f o T^n`.  Starting from a failed `r`-fold correlation, subtract
one time from the whole row, pass to a subsequence on which the labels have
one fixed order if desired, and then take the joining cluster (0.2).  No
positivity of the `p_i(m)` is used.  Separation gives

```text
|p_i(m)|->infinity,
|p_i(m)-p_j(m)|->infinity.                            (1.1)
```

Minimality of `r` gives

```text
(pi_I)_*lambda=mu^I       for every proper I subset {0,...,s}. (1.2)
```

The Hilbert convention is `<f,g>=int conjugate(f)g dmu`.  Moment formulas
such as (1.6) are deliberately written as bilinear integrals, so no hidden
conjugation is assigned to a payload.  Whenever an inner product is used
to represent `int f_0 QH`, its first argument is `conjugate(f_0)`.

In particular the complete remote block has law `mu^s`.  Write

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)
             =mu^s(dy)K_y(dx),       y=(y_1,...,y_s). (1.3)
```

Define the two Bayes-adjoint Markov contractions

```text
Q:L2(mu^s)->L2(mu),
QH(x)=int H(y)kappa_x(dy),

calC=Q^*:L2(mu)->L2(mu^s),
calC f(y)=int f(x)K_y(dx).                            (1.4)
```

Thus `calC` is the coproduct orientation and `Q` is its product
orientation.  On simple tensors put

```text
M(f_1,...,f_s)=Q(f_1 tensor ... tensor f_s).          (1.5)
```

The defining equation is

```text
int h(x)M(f_1,...,f_s)(x)dmu(x)
 =int h(x_0)product_i f_i(x_i)dlambda.                (1.6)
```

Since the remote marginal is `mu^s`, `Q` is a contraction on the Hilbert
tensor product and

```text
||M(f_1,...,f_s)||_2<=product_i||f_i||_2.             (1.7)
```

Both maps are positive, unital, and integral preserving.

### Proposition 1.1 (intertwining and proper faces)

For every `k in Z`,

```text
calC U^k=(U^k)^(tensor s)calC,
Q(U^k)^(tensor s)=U^kQ.                               (1.8)
```

If `E_J` is conditional expectation in `L2(mu^s)` onto the child
coordinates in a proper `J subset [s]`, then

```text
E_J calC f=(int f dmu)1.                              (1.9)
```

Equivalently,

```text
calC(H_0) subset H_0^(tensor s),                      (1.10)
M(f_1,...,1,...,f_s)
   =product_(i other than omitted)int f_i dmu.        (1.11)
```

#### Proof

Diagonal invariance of `lambda` gives (1.8).  The marginal of
`(X_0,(X_j)_(j in J))` is product by (1.2), which gives (1.9) after testing
against arbitrary `J`-measurable functions.  The orthogonal complement of
all proper coordinate algebras in `L2(mu^s)` is exactly
`H_0^(tensor s)`, proving (1.10).  Taking adjoints gives (1.11).  `QED`

### Proposition 1.2 (the defect is exactly the centered coproduct)

Let `calC_0=calC|H_0`.  Then

```text
lambda!=mu^r iff calC_0!=0.                           (1.12)
```

Indeed every nonconstant term in the Hoeffding expansion of `lambda-mu^r`
is killed by (1.2) except the full top term, whose marked-coordinate
flattening is `calC_0`.  Thus the assertion `calC_0=0` for every least-order
cluster is exactly the order-`r` mixing conclusion, not an intermediate
operator lemma.

### 1.3 All orientations and the absence of cocommutativity

Every role can be marked.  Reanchoring the finite row at role `j` replaces
the exponents by

```text
p_i(m)-p_j(m).                                       (1.13)
```

It therefore produces the corresponding parastrophic coproduct of the
same multilinear form.  This does not make two orientations equal.  Even
for the fixed orientation (1.4),

```text
Sigma calC=calC                                      (1.14)
```

is equivalent to invariance of `lambda` under the relevant permutation of
the remote roles.  A scalar orbit supplies the permuted cluster as a typed
view; it supplies no exchangeability of the labels.

---

## 2. Finite graph products converge weakly to `M`

For bounded `f_1,...,f_s`, define the genuine finite graph product

```text
M_m(f_1,...,f_s)=product_i U^(p_i(m))f_i.             (2.1)
```

Graph joining convergence gives

```text
M_m(f_1,...,f_s) -> M(f_1,...,f_s)
weakly in L2(mu).                                    (2.2)
```

There are two ingredients.  Pairing (2.1) with a bounded `h` is exactly a
rectangle moment of `lambda_m`, so it converges to (1.6).  Moreover,

```text
||M_m(f_1,...,f_s)||_2^2
 =int product_i U^(p_i(m))|f_i|^2 dmu
 ->product_i||f_i||_2^2                              (2.3)
```

by mixing of order `s<r`.  Thus the sequence is bounded in `L2`, and
density extends the convergence from bounded tests to all `L2` tests.

The following elementary fact is the legal engine for iterating (2.2).

### Lemma 2.1 (weak tensors)

If `z_(i,n)->z_i` weakly in Hilbert spaces `H_i`, for `1<=i<=k`, then

```text
tensor_i z_(i,n) ->tensor_i z_i
weakly in tensor_i H_i.                              (2.4)
```

#### Proof

Weakly convergent sequences are norm bounded.  Equation (2.4) holds when
tested on an elementary tensor by factorization of the scalar pairing.
Finite sums of elementary tensors are dense, and the uniform tensor-norm
bound extends the convergence to every test vector.  `QED`

Since `Q` is a fixed bounded linear operator, Lemma 2.1 implies

```text
M(z_(1,n),...,z_(s,n))
 ->M(z_1,...,z_s) weakly                              (2.5)
```

for any bounded weakly convergent input sequences.  Notice carefully that
(2.5) is a property of the **limiting** `M=Q|simple tensors`.  No analogous
uniform statement has been proved for the moving finite maps `M_m`.

---

## 3. The two-scale scalar-sum theorem

For two row indices define the actual root/leaf graph joining

```text
Theta_(m,l)
 =Law_mu(x,(T^(p_i(m)+p_j(l))x)_(1<=i,j<=s)).        (3.1)
```

For a bounded leaf matrix `f=(f_ij)`, put

```text
F_(m,l)(f)
 =product_(i,j)U^(p_i(m)+p_j(l))f_ij.                (3.2)
```

Integer addition and multiplication of scalar functions give two exact
finite expansions:

```text
F_(m,l)
 =M_m(M_l(f_11,...,f_1s),...,
       M_l(f_s1,...,f_ss))                           (3.3)

 =M_l(M_m(f_11,...,f_s1),...,
       M_m(f_1s,...,f_ss)).                          (3.4)
```

At `s=2`, (3.2) is precisely the four-time list

```text
a_m+a_l, a_m+b_l, b_m+a_l, b_m+b_l.                  (3.5)
```

### Theorem 3.1 (the two licensed Markov-tree limits)

Both iterated limits of (3.1) exist on the chosen graph sequence.  Their
coproducts are

```text
lim_l lim_m Theta_(m,l):       D=(calC^(tensor s))calC,
lim_m lim_l Theta_(m,l):       tau D,                 (3.6)
```

where `tau` transposes the `s by s` leaf matrix.  Equivalently, for bounded
`h` and `f_ij`,

```text
lim_l lim_m int h F_(m,l)dmu
 =int h M(M(row 1),...,M(row s))dmu,                 (3.7)

lim_m lim_l int h F_(m,l)dmu
 =int h M(M(column 1),...,M(column s))dmu.           (3.8)
```

#### Proof

Fix `l` in (3.3) and send `m` to infinity using (2.2).  The inputs are
fixed bounded functions, so the inner limit is

```text
M(M_l(row 1),...,M_l(row s)).                        (3.9)
```

For every row, (2.2)--(2.3) make `M_l(row i)` weakly convergent and
`L2` bounded.  Apply (2.5) to send `l` to infinity.  This gives (3.7).
The first identity in (3.6) follows from adjointness and density of product
tests.

For the reverse order, use the exact column expansion (3.4) and repeat the
same argument.  This gives (3.8), which is the leaf transpose of (3.7).
`QED`

### 3.1 The relative-product statement that was actually proved

The theorem also identifies the intermediate nodes, not just the leaf
marginal.  With (1.3), define the forward Markov branching tree

```text
mu(dx_empty) kappa_(x_empty)(d(x_i)_(i<=s))
  product_(i=1)^s kappa_(x_i)(d(x_ij)_(j<=s)).       (3.10)
```

Add to (3.1) the intermediate variables `T^(p_i(m))x`.  Testing them by
`g_i` replaces the `i`th input in (3.3) by

```text
g_i M_l(f_i1,...,f_is).                              (3.11)
```

Multiplication by fixed bounded `g_i` preserves weak convergence, so the
proof of Theorem 3.1 gives exactly (3.10) in the order `m` first, then `l`.
Thus (3.10) is an honest consequence of graph limits.

This does **not** say that the entire `(s+1) by (s+1)` sum grid is a
relative product.  The complete grid also contains the opposite
intermediate axis `T^(p_j(l))x`.  In the same ordered limit one family of
branch completions is conditionally independent as in (3.10); the
opposite family retains a synchronized coupling.  Replacing that coupling
by the product of its one-line kernels is the unproved full stochastic
interchange.

### 3.2 Addition gives transpose covariance, not interchange

At every finite stage,

```text
Theta_(m,l)=tau_*Theta_(l,m).                         (3.12)
```

Taking the already licensed limits in (3.12) merely recovers that the two
laws in (3.6) are transposes.  The desired stochastic medial law is

```text
(calC^(tensor s))calC
 =tau(calC^(tensor s))calC.                          (3.13)
```

Equation (3.13) is exactly equality of the two oppositely ordered limits,
not a consequence of (3.12).

For `s=2`, the adjoint form is

```text
M(M(f_11,f_12),M(f_21,f_22))
 =M(M(f_11,f_21),M(f_12,f_22)).                      (3.14)
```

This is medial/interchange, not associativity.

---

## 4. Why WAP and a common diagonal do not repair the limit order

### 4.1 The finite graph multiplication map is singular

One might try to linearize

```text
(f,g) |->U^a f U^b g                                 (4.1)
```

as a uniformly bounded operator from the Hilbert tensor
`L2(mu) tensor_2 L2(mu)=L2(mu^2)` to `L2(mu)`.  It would have to be

```text
R_(a,b)H(x)=H(T^a x,T^b x),                          (4.2)
```

restriction to the graph of `T^(b-a)`.  On a nonatomic space that graph
has `mu^2` measure zero, so (4.2) is not even well-defined on `L2(mu^2)`
equivalence classes.

The finite atomic norm blow-up is exact.  Let `X_N` be uniform on `N`
points and let `S` be a permutation.  The graph indicator

```text
H(x,y)=1_(y=Sx)                                      (4.3)
```

has

```text
||H||_(L2(mu_N^2))=N^(-1/2),
||H(x,Sx)||_(L2(mu_N))=1.                            (4.4)
```

Hence the graph restriction norm is `sqrt(N)` (and the matching upper
bound follows by summing over the `N` graph atoms).

The fixed limiting `Q:L2(mu^s)->L2(mu)` is a contraction because the
remote marginal of `lambda` has become `mu^s`.  This is why Lemma 2.1 is
available **after** the first limit.  Before that limit, or with
`m=l->infinity`, the operator itself moves through singular graph
restrictions.  Weak tensor convergence supplies no bound for that problem.

### 4.2 No supplied Grothendieck double-limit hypothesis

Pair correlations are matrix coefficients of one unitary representation
and are weakly almost periodic.  The scalar in (3.2), paired with `h`,
contains a moving diagonal multiplication/restriction of the form (4.2).
The least-order hypotheses do not give a uniformly bounded factorization

```text
int h F_(m,l)dmu=<xi_m,eta_l>_H                      (4.5)
```

through bounded sets in one reflexive space.  Therefore Grothendieck's
double-limit theorem has no premise to apply to (3.7)--(3.8).

The scalar countertable

```text
e_(m,l)=1_(m<=l)                                     (4.6)
```

has

```text
lim_l lim_m e_(m,l)=0,
lim_m lim_l e_(m,l)=1.                               (4.7)
```

It also has the same order/transpose bookkeeping as a labeled two-axis
test after the payload is transposed.  Its different iterated limits show
directly that compactness alone cannot give (4.5) with uniformly bounded
reflexive vectors.  It is a quantifier countertable, not a multiple-mixing
counterexample.

### 4.3 The synchronized diagonal is singular

For `m=l`, (3.1) satisfies

```text
X_(ij)=X_(ji)             for every i!=j.             (4.8)
```

The leaf marginal of (3.10) is `mu^(s^2)`.  If

```text
q_mu=sum_(x an atom)mu({x})^2,                       (4.9)
```

then the product leaf law assigns probability

```text
q_mu^(s(s-1)/2)                                      (4.10)
```

to all the equalities in (4.8), while every common-scale graph law assigns
probability one.  Therefore

```text
d_TV(Law(common-scale leaves),mu^(s^2))
 >=1-q_mu^(s(s-1)/2).                                (4.11)
```

A nontrivial mixing probability-preserving transformation is nonatomic,
so the right side is one.  Thus a common diagonal is maximally far from
either independent tree law before any top coefficient is inspected.

For depth `d`, leaf words with the same count of each digit have equal
scalar sums when one common row scale is used.  There are only

```text
binom(d+s-1,s-1)                                     (4.12)
```

count vectors, compared with `s^d` labeled leaves.  The same singularity
persists at every depth.

A skew diagonal can realize one ordered limit: for a countable determining
family and errors `epsilon_m->0`, choose `l(m)` after freezing `m` so that
the first `m` tests are within `epsilon_m` of the fixed-`m` inner limit.
This is merely a diagonalization of one Fubini order.  It gives no result
for `l(m)=m`, for the reverse order, or uniformly over moving tests.

---

## 5. The matched scalar square and directional nilpotence

The full leaf square retains arity `1+s^2`.  A different projection keeps
only one matched leaf per child:

```text
Gamma_(m,l)
 =Law_mu(x,(T^(p_i(m)+p_i(l))x)_(i=1)^s).            (5.1)
```

### Proposition 5.1 (matched independent square is product)

```text
lim_m lim_l Gamma_(m,l)=mu^r,
lim_l lim_m Gamma_(m,l)=mu^r.                        (5.2)
```

#### Proof

For fixed `m`, first use (0.2) in the `l` variable:

```text
Gamma_(m,l)->(Id,T^(p_1(m)),...,T^(p_s(m)))_*lambda, (5.3)
```

where the displayed powers act on the corresponding remote coordinates
of `lambda`.  Let

```text
K:L2(mu^s)->L2(mu),
KH(x_0)=E_lambda[H(X_1,...,X_s)|X_0=x_0].             (5.4)
```

For a rectangle, the limit of (5.3) as `m->infinity` is tested by

```text
<conjugate(f_0),
 K(tensor_i U^(p_i(m))f_i)>.                         (5.5)
```

Twofold mixing gives

```text
U^(p_i(m))f_i ->(int f_i)1 weakly                    (5.6)
```

for every `i`; signs of the exponents do not matter.  Lemma 2.1 and the
fixed contraction `K` send (5.5) to the product of the means.  This proves
the first limit.  Since (5.1) is symmetric in `m,l`, the reverse limit is
the same.  `QED`

### 5.1 Ultrafilter formulation and the idempotence verdict

After reanchoring at the least time and applying one fixed permutation, a
signed separated row lies in the positive root chamber

```text
C={a in Z^s:0<a_1<...<a_s}.                          (5.7)
```

This fixed reorientation permutes the joining coordinates and preserves
both nonproductness and every proper-product marginal.

Its simple roots are `d_1(a)=a_1` and
`d_i(a)=a_i-a_(i-1)`.  The chamber is closed under **row-vector
addition**, since

```text
d_i(a+b)=d_i(a)+d_i(b).                              (5.8)
```

An ultrafilter `p` on `C` is directional when every `d_i` tends to
infinity along `p`.  If `p,q` are directional, their ordered Fubini sum is
directional: for each fixed outer `a`, the inner `q`-large set has every
`d_i(b)` above any prescribed threshold, and (5.8) only increases it.
Moreover `a_i=d_1(a)+...+d_i(a)`, so every shifted coordinate used in
(5.5), as well as every pairwise coordinate difference, escapes along a
directional ultrafilter.

The ultrafilter on row indices is used only through its pushforward under
`m |->(p_1(m),...,p_s(m))`.  Thus `p+q` below is addition of two row
vectors selected independently in Fubini order; it is not addition of the
integer indices `m+l`.

On `r`-fold joinings define

```text
B_a eta=(Id,T^(a_1),...,T^(a_s))_*eta,
E_p eta=p-lim_a B_a eta.                             (5.9)
```

Finite graph composition gives

```text
B_aB_b=B_(a+b),
E_(p+q)=E_pE_q.                                      (5.10)
```

The proof of Proposition 5.1, with ordinary limits replaced by
ultralimits, gives the exact identity

```text
E_p(E_q Delta)=E_(p+q)Delta=Pi.                      (5.11)
```

Consequences:

```text
* every independent directional word of length at least two is product;
* if e+e=e is directional, then lambda_e=Pi;
* a bad directional cluster is non-idempotent in the directional
  compactification.                                 (5.12)
```

The diagonal coupling `delta_*p`, obtained from `a |->(a,a)` on `C` (or
from `m |->(m,m)` before pushing forward the original row), is not the
Fubini product `p box p` defining `p+p`.  Likewise the synchronized doubled
row `2a` is not controlled by (5.11).  The universal
identity

```text
lambda_p=lambda_(p+p)                                (5.13)
```

would force every bad `lambda_p` to be product by (5.11).  Under the
least-order reduction, asserting (5.13) for every bad row is therefore a
solution-strength statement, not semigroup continuity.

### 5.2 Ultrapower trees retain the same distinction

Fix a free ultrafilter `omega` and put

```text
P_i=[p_i(m)]_omega in *Z.                             (5.14)
```

In the one-index ultrapower, the synchronized depth-two cells have
hyperinteger addresses `P_i+P_j`; hence the `(i,j)` and `(j,i)` cells are
literally the same diagonal-algebra element.  This is the collision law
from Section 4, not an independent tree.

The ordered tree uses an iterated ultrapower, equivalently the Fubini
ultrafilter `omega box omega`.  Its two scale representatives are

```text
[p_i(m)+p_j(l)]_(omega box omega),                   (5.15)
```

and the proof of Theorem 3.1 identifies the corresponding root/leaf law
with the Markov tree.  Reversing the iterated ultrapower gives
`omega box^op omega` and transposes the leaves.  The diagonal map
`m |->(m,m)` induces a third coupling of the two index copies.  Even when
the scalar hyperintegers commute, these three Loeb/index couplings are not
equal.  Thus ultrapower notation preserves the ordered/synchronized gap;
it does not create a conditional-independent composition or an
ultrafilter automorphism exchanging the two Fubini orders.

---

## 6. Coassociativity, Kadison, relative products, and cubes

### 6.1 Coassociativity is not a scalar-sum identity

At `s=2`, coassociativity of the coproduct is

```text
(calC tensor I)calC=(I tensor calC)calC.              (6.1)
```

Its adjoint is associativity of `M`:

```text
M(M(f,g),h)=M(f,M(g,h)).                              (6.2)
```

The natural finite graph expansions use respectively the time catalogues

```text
{a_m+a_l,a_m+b_l,b_m},
{a_m,b_m+a_l,b_m+b_l}.                               (6.3)
```

These are different labeled catalogues.  Associativity of integer
addition does not identify them.  The first common scalar-sum comparison
is the four-leaf matrix (3.5), and its identity is mediality (3.14), not
associativity.  For `s>2`, the different one-leg substitutions of `calC`
have the same mismatch.

### 6.2 Exact Kadison ledger

Both `calC` and `Q` obey Kadison's inequality.  For bounded `f`,

```text
calC(|f|^2)-|calC f|^2
 =E_lambda(|f(X_0)-E[f(X_0)|Y]|^2 |Y)>=0.             (6.4)
```

Equality for one `f` says exactly that `f(X_0)` is measurable from the
complete remote block.  Equality for every `f` says that the marked
coordinate is a deterministic function of that block.  Proper faces only
show that no nonconstant part is measurable from a proper remote subblock.
They do not force either equality or strictness in (6.4).

At every finite graph stage the anchor is recoverable from any one remote
coordinate by a moving inverse power of `T`.  This does not pass to (6.4):
the remote marginal changes from a singular graph law to `mu^s`, and the
moving inverse reader has no fixed limit.  There is no fixed-Hilbert WOT
closure argument here: before the marginal becomes `mu^s`, the finite
readers are singular graph restrictions and are not uniformly bounded
maps into the fixed space `L2(mu^s)` from Section 4.

The Gram

```text
A=calC^*calC                                         (6.5)
```

is a positive Markov contraction commuting with `U`.  Neither `A^2=A` nor
`A=I` is forced.  The equality `A=Pi` on the centered sector is simply
`calC_0=0`, hence the target conclusion by Proposition 1.2.

### 6.3 Which relative products are licensed

The following are proved:

```text
ancestor-first rooted tree:       Markov branching law (3.10),
matched independent square:       product law (5.2),
proper faces at every node:       product by (1.9).             (6.6)
```

The following are not proved:

```text
full sum grid = product of all line kernels,
opposite ordered tree laws are equal,
synchronized diagonal = either ordered tree,
same-index Gram or Kadison square = independent conditional square.    (6.7)
```

The distinction is measure-theoretic, not notation: full-grid boundary
noises can share a compatible top syndrome even when every individual
line has kernel `kappa` and every proper line family is product.

### 6.4 Higher regular cubes and arbitrary finite trees

For depth `d` and independent level scales `m_1,...,m_d`, put

```text
t_(i_1...i_d)=sum_(q=1)^d p_(i_q)(m_q),
i_q in [s].                                          (6.8)
```

The finite leaf product can be expanded by any chosen level first.  Taking
the root level first and then proceeding toward the leaves gives the
depth-`d` Markov coproduct

```text
D_1=calC,
D_(d+1)=(calC^(tensor s^d))D_d.                      (6.9)
```

Permuting the order of the scalar axes gives the corresponding permutation
of the leaf tensor factors.  It does not prove that `D_d` is invariant
under that permutation.  The proof is induction using (2.2) for the first
level and Lemma 2.1 for all later fixed `M` applications.

More generally, give each internal vertex of a finite rooted `s`-ary tree
its own row index and put at a leaf the sum of the edge labels on its root
path.  An ancestor-first iterated limit is exactly the relative Markov
branching law obtained by placing `kappa` independently at the vertices
conditional on their parents.  This statement follows recursively from
the same weak-tensor proof.  A different non-topological or synchronized
limit order is a different assertion.

All formulas survive arbitrary signs in (0.1), since only addition,
absolute separation, two-sided mixing, and common translations are used.

There is also a full sum-cube statement, distinct from the rooted
projection.  Let every digit range over `{0,...,s}` and set

```text
Z_(i_1...i_d)
 =T^(sum_q p_(i_q)(m_q))x.                           (6.10)
```

Take the scale limits in one fixed order.  Every axis line of the limiting
`(s+1)^d` array has law `lambda`.  If one fixed label is omitted on every
axis, the resulting `s^d` interior cells have law `mu^(s^d)`.  The proof is
induction: the first graph limit samples one `lambda`; its chosen proper
`s`-role marginal gives `s` independent base states, and the induction
hypothesis is applied in each state.  The slice with digit zero is
literally the preceding-depth cube because `p_0=0`, so the laws can be
extracted projectively consistently over all finite `d`.

This full cube theorem gives axis-line laws and iid interiors.  It gives no
product law for the entire boundary-line family.  In the soft case a
compatible syndrome can still couple those boundary lines, exactly as in
Section 7.4.

---

## 7. Exact countermodels to stronger operator identities

The examples in this section are scope tests.  Unless explicitly stated,
they are not claimed to be bad off-diagonal clusters of one mixing
`Z`-automorphism.

### 7.1 Noisy XOR: every soft medial identity can hold

Let `X_0,...,X_s` be signs with law

```text
lambda_rho(x_0,...,x_s)
 =2^(-(s+1))(1+rho product_(i=0)^s x_i),
-1<=rho<=1.                                           (7.1)
```

Every proper marginal is fair product.  For the sign character `chi`,

```text
calC 1=1,
calC chi=rho chi^(tensor s).                         (7.2)
```

Consequently:

```text
* calC is cocommutative;
* all one-leg coassociative evaluations agree on the two-dimensional
  character algebra;
* every depth/axis permutation of the independent Markov tree agrees;
* the depth-d top coefficient is
  rho^(1+s+...+s^(d-1));
* calC(chi^2)-|calC chi|^2=1-rho^2;
* calC^*calC chi=rho^2 chi.                          (7.3)
```

Thus `0<|rho|<1` gives a nonproduct, strictly nonmultiplicative coproduct
which is nevertheless coassociative, cocommutative, stochastic medial,
and compatible at every independent tree depth.  In particular, proving
(3.13) would not kill the soft defect.

Apply (7.1) independently at every time coordinate of Bernoulli sign
processes.  This gives a diagonally Bernoulli invariant joining with all the
same process identities.  It is not a separated graph cluster of the
Bernoulli shift, which is mixing of all orders.

### 7.2 Finite quasigroups separate the identities

On `F_3`, put

```text
x*y=x+2y.                                             (7.4)
```

This is Latin and medial:

```text
(a*b)*(c*d)=(a*c)*(b*d),                             (7.5)
```

but it is not associative:

```text
(x*y)*z=x+2y+2z,
x*(y*z)=x+2y+z.                                      (7.6)
```

With uniform independent inputs and output `x*y`, its graph joining is
pairwise product, `calC f(x,y)=f(x*y)` is multiplicative, and (7.5) gives
the hard form of (3.13).  Hence mediality plus Kadison equality does not
force coassociativity.

Conversely, let `G=S_3` and use group multiplication.  The graph joining
of `(Y,Z,YZ)` under uniform independent `Y,Z` is pairwise product and hard.
Its coproduct is coassociative and Kadison equality holds, but it is not
cocommutative or medial:

```text
(ab)(cd) need not equal (ac)(bd).                     (7.7)
```

Coordinatewise use on the Bernoulli shifts over `F_3` and `S_3` makes
these invariant process joinings.  They are abstract joining stresses, not
off-diagonal cluster points of those all-orders-mixing shifts.

### 7.3 Ledrappier is the higher-rank hard endpoint

The Haar `F_2` field on `Z^2` defined by

```text
x_(i,j)+x_(i+1,j)+x_(i,j+1)=0                       (7.8)
```

is twofold mixing and has exact Frobenius triples

```text
x_0+x_(2^n e_1)+x_(2^n e_2)=0.                      (7.9)
```

Its coproduct is hard XOR, hence multiplicative, coassociative,
cocommutative, and medial, and its scalar-vector sum grids are exact.  It
does not contradict the scalar conclusion: the acting group is `Z^2`.
The scalar one-generator conclusion does not extend to this
zero-dimensional higher-rank setting.

### 7.4 Compatible soft grids versus fresh node noise

Noisy parity with fresh independent noise at every node has the attenuation
in (7.3).  A full stochastic sum-grid law need not use fresh noises.  Here
is an exact depth-two soft model, stated only at the scope that is checked.
For a `3 by 3` sign array put

```text
R_i=product_j x_ij,   C_j=product_i x_ij,
dP/d(uniform)
 =[(product_i(1+theta R_i))(product_j(1+theta C_j))]/(1+theta^6),
|theta|<1.                                               (7.10)
```

For the marginal on one fixed line, the only products of line characters
whose cell support is contained in that line are: the empty selection, all
six lines, that line alone, and the complementary five lines.  Their
coefficients are respectively `1,theta^6,theta,theta^5`.  For the open
`2 by 2` corner, the only line selections whose support avoids its boundary
are the empty selection and all six lines; the latter is also the constant
character because `product_i R_i=product_j C_j`.  Fourier marginalization
therefore gives every row and column the law `lambda_rho`, where

```text
rho=(theta+theta^5)/(1+theta^6),                       (7.11)
```

and that the open `2 by 2` corner is iid fair.  The six line syndromes are
nevertheless coupled through their common total parity.  The checker
enumerates (7.10) exactly at `theta=1/2`.

This depth-two model is not asserted to be an off-diagonal limit, nor is a
projectively consistent family in every dimension asserted here.  It
shows only the needed local distinction: the rooted projection (3.10) may
use fresh conditional noises while a compatible full square with the same
line channel and iid open corner can couple those noises.  In particular,
line marginals and an iid open corner do not imply full-grid relative
independence or the disappearance of the soft parameter `rho`.

---

## 8. The hard classified sector and scalar mixing

Suppose first that the marked coordinate is a deterministic function of the
remote block:

```text
X_0=F(X_1,...,X_s)              lambda-a.s.           (8.1)
```

Then `calC f=f o F`, so Kadison equality holds for every `f`.  Suppose in
addition that every coordinate is recoverable from the other `s`
coordinates, with measurable divisions.  This is the full Latin endpoint.

The honest full `(s+1) by (s+1)` sum-grid theorem has an iid `s by s` open
corner and the same graph law on every row and column.  Its common
bottom-right cell therefore gives

```text
F(F(each row))=F(F(each column))                     (8.2)
```

almost everywhere on `mu^(s^2)`.  In operator form, (8.2) is (3.13).  This
hard conclusion uses determinism of the boundary completions; it is not an
exchange of the two limits in Theorem 3.1.

### Theorem 8.1 (strict medial Latin classification, exact scope)

If the model is finite with full support, or if (8.1), all divisions, and
(8.2) have already been rectified to an everywhere-defined strict medial
quasigroup on a set, then the algebraic Belousov--Evans n-ary theorem
(Toyoda--Bruck in arity two) gives

```text
F(x_1,...,x_s)=alpha_1x_1+...+alpha_sx_s+c           (8.3)
```

on an abelian group, where the `alpha_i` are commuting automorphisms.  In
the finite full-support case the group is finite and the proper-product
law makes the probability uniform: each one-variable quasigroup
translation preserves the measure, and these translations act
transitively.

For an infinite strict Borel model, the algebraic representation alone
does **not** supply a compatible compact topology or identify the
probability as Haar.  Those are separate rectification/topologization
hypotheses.  Suppose now that (8.3) has already been realized on a compact
metrizable abelian group, the `alpha_i` are continuous, and the probability
is Haar.  The following discussion is confined to that supplied
compact-Haar model.

Diagonal invariance of `lambda` says

```text
F(Tx_1,...,Tx_s)=T F(x_1,...,x_s).                   (8.4)
```

Equation (8.4) is initially only a Haar-product almost-everywhere identity.
After the changes of variables `z_i=alpha_i x_i`, it is a measurable
Pexider equation on a compact abelian group.  The measurable Pexider
theorem gives

```text
T(x)=Ax+b                                             (8.4a)
```

almost everywhere, with one Borel group homomorphism `A`; a Borel
homomorphism between compact metrizable groups is continuous.  Since `T`
is an invertible Haar-preserving map, `A` is a continuous automorphism
(a nontrivial kernel would preclude essential injectivity).  Thus no
pointwise rectification of `T` is being smuggled into the compact case.
Two exact exclusions follow.

* If the model is finite and nontrivial, an invertible map of its uniform
  probability space cannot be mixing.  Thus every finite full-support
  Latin skeleton is excluded directly.
* For every compact metrizable abelian group with Haar measure, with no
  connectedness, dimension, entropy, or descending-chain assumption, the
  Lind--Miles--Thomas one-generator theorem says that every ergodic
  continuous group automorphism is measurably Bernoulli.  Hence a mixing
  automorphism is mixing of every finite order.  For the affine iterate
  `T^n x=A^n x+b_n`, a character acquires only the unit factor
  `chi(b_n)` relative to the corresponding `A^n`-character.  Thus affine
  twofold mixing is equivalent to twofold mixing of `A`, and all higher
  affine character correlations have the same absolute values as the
  linear ones.  If `gamma` is any nontrivial character, (8.3) gives the
  explicit graph identity

  ```text
  conjugate(gamma(x_0)) product_i gamma(alpha_i x_i)
     =conjugate(gamma(c)).                            (8.4b)
  ```

  Every displayed factor is nonconstant.  All-order mixing of the affine
  map therefore contradicts the nonzero graph moment in (0.2).

Here the cited one-generator result is exactly the compact metrizable
abelian Haar theorem of D. Lind, *Israel J. Math.* 28 (1977), together
with the Miles--Thomas compact-group formulation; Schmidt--Ward (1993,
Introduction) records the consequence in precisely the form “mixing
automorphism implies Bernoulli, hence mixing of all orders.”  The
connectedness hypothesis in Schmidt--Ward is for higher-rank `Z^d`
actions, not for this `d=1` use.

Thus every hard Latin endpoint is excluded once a compact-Haar affine
realization is genuinely available.  What remains outside the finite case
is not a compact algebraic gap; it is the earlier passage from
almost-everywhere measurable divisions and identities to such a strict
compact-Haar realization.

For a general nonatomic almost-everywhere quasigroup, repeated-variable
substitutions and pointwise Belousov--Evans arguments are not licensed
on product-null diagonals.  A measurable rectification theorem is an extra
hypothesis.  No such rectification is inferred here from positivity or
proper marginals.

### 8.1 The norm-one sign endpoint needs no Latin rectification

Let `g:X->{-1,1}` be centered and suppose

```text
product_(i=0)^s g(x_i)=epsilon              lambda-a.s.       (8.5)
```

for `epsilon in {+-1}`.  Code the whole orbit of `g` into the binary full
shift and let `nu` be its process law.  Diagonal invariance and the product
law of the first `s` complete process roles give

```text
nu=delta_(constant epsilon)*nu^(*s).                  (8.6)
```

For every character, (8.6) says

```text
nu_hat(chi)=chi(epsilon)nu_hat(chi)^s.                (8.7)
```

Every Fourier coefficient is therefore zero or has modulus one, so `nu`
is Haar measure on a coset of a closed shift-invariant binary subgroup.
Its annihilator is an ideal of the one-variable PID
`F_2[u,u^(-1)]`.  A nonzero ideal gives a finite phase, incompatible with
nontrivial mixing; the zero ideal gives the fair Bernoulli shift, whose
separated top coefficient is zero.  Both cases contradict (8.5).

This argument is uniform in every finite `r`, both signs of `epsilon`, and
arbitrary signed separated rows.  It eliminates the hard homogeneous sign
sector but gives no estimate when `0<|rho|<1` in (7.1).

---

## 9. Finite Freiman and primitive Markov stresses

### 9.1 Exact scalar embedding of every finite sum catalogue

Fix a finite depth `d`, finitely many labels on each axis, and a separation
target `L`.  Choose a base `B` larger than twice the total range of all
earlier digits plus `L`, and map the formal axis vector `e_q` to `B^q`.
Then

```text
q(i_1,...,i_d)=sum_(a=1)^d i_a B^a                  (9.1)
```

is injective on the prescribed box, preserves every displayed additive
relation exactly, and makes distinct named cells more than `L` apart after
an additional common dilation.  This is the elementary finite Freiman
embedding behind scalar sum catalogues.  Negative labels are handled by a
balanced digit interval and a larger base.

Consequently no finite algebraic manipulation of the named sums can
distinguish independent formal axes from one scalar integer axis.  The
distinction must involve compatibility through unboundedly many catalogues
inside one fixed system and for one fixed observable.

### 9.2 Exact primitive completion of one pure-top shape

Let `G=Z/qZ`, let

```text
D={0=d_1<d_2<...<d_r=K},
-1/(q-1)<theta<1,   theta!=0.                        (9.2)
```

On the state space `G^K`, append `z` to a past
`x=(x_0,...,x_(K-1))` with probability

```text
P(z|x)=q^(-1)[1+theta(
  q 1_(z+sum_(j=1)^(r-1)x_(d_j)=0)-1)].              (9.3)
```

All transitions are strictly positive.  Summing (9.3) over the `q`
possible predecessor symbols gives one, so the uniform state law is
stationary.  Appending any target word gives a positive path of length
`K`, hence the state chain is primitive.  Its scalar symbol process has
the exact selected law

```text
P((X_(d_j))=a)
 =q^(-r)[1+theta(q1_(sum_j a_j=0)-1)].               (9.4)
```

Every proper marginal in (9.4) is product and the full defect is nonzero.
The two-sided Markov shift is mixing of all orders.  Subtracting the
minimum and sorting puts every finite signed shape into (9.2).

Thus every isolated finite pure-top shape, including any one chosen set of
scalar sums, occurs exactly in an all-orders-mixing finite-memory process.
No general simultaneous realization theorem for an arbitrary finite
sum-grid diagram is claimed by (9.3).  Even for the isolated shapes that it
does realize, what is not obtained is one fixed Markov chain, one fixed
observable, and one nonzero `theta` for an infinite escaping family of
catalogues.  The memory `K`, transition table, and scalar embedding grow
with the request.

### 9.3 Scope of the finite stresses

The finite Freiman and Markov facts rule out any proof that uses only one
isolated finite scalar shape and the following data on that shape:

```text
* the additive identities among its named times;
* positivity, stationarity, and a transition floor;
* proper-product marginals of its selected pure-top law;
* qualitative all-orders mixing of a system chosen after the shape.    (9.5)
```

No claim about a simultaneous bounded family of overlapping diagrams is
deduced from the single-shape completion (9.3).

They do not refute an assertion about all stages of one fixed graph row in
one fixed `T`.  Likewise, Ledrappier supplies all stages with one fixed
observable but in rank two, and ultrapower/Freiman constructions can put
all finite stages into hyperinteger powers only with a moving, non-diagonal
observable.  These missing constant-source quantifiers are precisely the
one-`Z` provenance still untested by the countermodels.

---

## 10. Identity table, equivalence audit, and final boundary

The exact verdict is:

| proposed identity | forced? | exact status |
|---|---:|---|
| diagonal equivariance of `calC` | yes | (1.8) |
| all proper-face annihilations | yes | (1.9)--(1.11) |
| ancestor-first relative Markov tree | yes | (3.10), with stated order |
| transpose covariance of two Fubini orders | yes | (3.12) |
| equality of the two Fubini orders / stochastic mediality | no known | exactly (3.13); noisy parity shows it is insufficient |
| cocommutativity of `calC` | not derived | requires remote-role exchangeability; abstract stresses only |
| coassociativity of `calC` | not derived | the scalar catalogues (6.3) differ; abstract stresses only |
| Kadison inequality | yes | conditional variance (6.4) |
| Kadison equality | not derived | exactly deterministic recovery from the full block |
| full-grid relative independence | not derived | opposite completion noises can remain coupled in abstract grids |
| independent matched square | yes, product | (5.2), (5.11) |
| directional idempotence of a bad cluster | impossible | every directional idempotent is product |
| synchronized square equals Fubini square | not derived | diagonal/Fubini coupling gap |
| arbitrary finite-depth axis-line cubes | yes | ordered limits; no axis-exchange equality |
| strict hard Latin medial classification | exact under strictness | finite excluded; every already compact-Haar affine realization excluded; measurable rectification retained |

### 10.1 Statements equivalent to the target

Under the least-order hypothesis, each of the following universal
assertions is just the order-`r` conclusion in operator language:

```text
lambda=mu^r for every separated graph cluster;
calC_0=0 for every such coproduct;
calC^*calC has zero centered part for every such coproduct.   (10.1)
```

The universal scale-collapse assertion

```text
lambda_p=lambda_(p+p)                                (10.2)
```

for every directional cluster is also target-sufficient, because the
right side is product by (5.11).  Conversely, when order `r` mixing holds,
both sides are product.  Thus (10.2), restricted to all possible bad
clusters, is an equivalent reformulation rather than a consequence of
compact semigroup algebra.

By contrast, coassociativity, cocommutativity, (3.13), and all independent
tree identities are strictly weaker at the joining level by noisy parity.
The ordered finite-cube theorem supplies extensions and marginals, not an
additional operator equality; (7.10) checks the first soft full-square
compatibility but no all-depth noisy-parity extension is asserted.
Kadison equality is a hard-subclass hypothesis, not an equivalent
formulation: the product coproduct is not multiplicative on nonconstant
functions.

### 10.2 Quantifier and circularity audit

1. `r` is fixed and finite.  Only mixing orders `<r` are used: order `s`
   in (2.3), and twofold mixing in (5.6).
2. Joining convergence is obtained once on a countable determining
   algebra.  Every later ordinary limit uses this same renamed subsequence.
3. At the first limit in Theorem 3.1 all functions depending on the other
   scale are fixed.  At the second limit only the fixed bounded operator
   `Q` is applied to weak tensors.  No moving-function mixing estimate is
   used.
4. No common diagonal is substituted for an iterated limit.  Equation
   (4.11) quantifies why that substitution is false for the full leaf
   square.
5. Relative independence is asserted only for the rooted tree variables
   proved in (3.10).  It is explicitly not asserted for the opposite
   boundary of the full sum grid.
6. The ultrafilter sum uses the ordered Fubini product.  The diagonal
   pushforward and an idempotent ultrafilter are not silently substituted.
7. XOR, quasigroup, and tensor-grid laws are joining-level stresses.
   Ledrappier is a `Z^2` action.  Primitive Markov completions vary with
   the finite shape.  None is called a counterexample to the scalar
   conjecture.
8. The compact-affine classification is invoked only after a hard, Latin,
   strict medial model has actually been obtained.  It is not applied to
   a soft channel or to an unrectified almost-everywhere quasigroup.
9. Arbitrary signed rows are covered by common translation and absolute
   separation.  No monotone or positive-gap hypothesis enters the tree or
   matched-square proofs.
10. Complex payloads use the Hilbert convention stated before (1.3).
    Adjoint formulas contain the corresponding conjugation; all joining
    moments and all real sign/quasigroup tests are bilinear as displayed.

### 10.3 Strongest lemma and first unresolved mechanism

The strongest new joining mechanism here is the combination of Theorem
3.1 and Proposition 5.1:

```text
full remote scalar-sum leaves -> an ordered Markov tree of higher arity;
one matched leaf per branch   -> product after two independent scales.
                                                               (10.3)
```

The top defect is therefore transported to a larger tree but disappears
from every fixed-arity matched directional square.  It behaves as a
non-idempotent high-arity interaction under the proved directional
composition, not as an idempotent compact factor.

The first unresolved origin-sensitive mechanism would have to do at least
one of the following:

```text
* identify the two Fubini tree orders and add a self-similarity which
  compares the attenuated tree channel with the original channel;
* convert a synchronized diagonal into the independent matched square
  while retaining a fixed nonzero top coefficient;
* extract from the compatible full-grid boundary a fixed proper-role or
  two-point factor visible to scalar mixing.                         (10.4)
```

The first bullet without its self-similarity clause is defeated by noisy
parity.  The second is a scale-collapse form of (10.2).  The third is the
remaining soft-syndrome descent problem.  None follows from the exact
coproduct, Kadison, cube, semigroup, or finite scalar-sum identities proved
above.
