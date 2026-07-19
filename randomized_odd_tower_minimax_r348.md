# R-348 — Randomized odd-tower Latin kernels: total-variation camouflage and exact moving-graph detection

## 0. Scope and outcome

This note audits the remaining randomized/minimax arrow in R-346.  Let
`T` be an aperiodic automorphism of a standard atomless probability space.
For an `r`-tuple `n=(n_0,...,n_(r-1))`, write

```text
Delta_n=(x |->(T^(n_0)x,...,T^(n_(r-1))x))_*mu.          (0.1)
```

R-346 constructs, after `n` is known, a moving medial full-Latin operation
which is approximately equivariant at the powers in `n`.  Coordinatewise
application to two independent `Delta_n` rows then returns `Delta_n`.
The proposed repair is to randomize the operation and average its
six-to-three kernel, hoping that a compact fixed-test limit can be passed
through a weak limit of the rows.

The repair fails in the strongest possible product-reference topology.
For every fixed tuple and every error, we construct a probability measure
on approximately equivariant medial full-Latin operations such that its
averaged `X^(2r)->X^r` kernel has both properties

```text
mu^(2r)(du) K(u,dz) is arbitrarily close in total variation
to mu^(2r)(du)mu^r(dz),                                  (0.2)

K_*(Delta_n times Delta_n) is arbitrarily close in total variation
to Delta_n.                                              (0.3)
```

For `r=3`, (0.2) is a nine-variable total-variation statement about the
six-to-three kernel.  It implies precompactness and convergence for every
fixed finite or countable family of bounded product-reference tests, not
just for a preselected family.  Nevertheless (0.3) retains the complete
moving orbit graph.

The construction is explicit.  On an odd periodic tower, start with the
affine medial operation

```text
(a,u,i) star (b,v,j)=(a+b,u+v,2i-j).                    (0.4)
```

Randomly conjugate it by the wreath-product centralizer of the tower:
randomly relabel tower columns and independently rotate the circle and
cyclic coordinates in each column.  For independent product inputs the
fresh random output column rotations act as one-time pads, so the averaged
kernel is asymptotically the constant product kernel as the number of
columns grows.  On two physical graph rows, exact tower equivariance
cancels every random conjugacy and returns a physical graph row.

Thus no rate-free minimax lemma based on a fixed finite-test topology
relative to `mu^(2r)` can prove that a cluster is product.  The missing
topology would have to control the singular moving input measures
`Delta_(n(m))^2` themselves.  That is the desired multiple-mixing
uniformity, not a consequence of compactness.

---

## 1. Randomized graph idempotence

Let `L` denote the class of jointly measurable measured full-Latin
operations on `(X,mu)`.  If `Pi` is a probability measure on a measurable
family in `L`, define the averaged coordinatewise kernel

```text
K_Pi((x_i)_(i<r),(y_i)_(i<r); A)
 =integral_L 1_A((Q(x_i,y_i))_(i<r)) dPi(Q).             (1.1)
```

Joint measurability means that `(Q,x,y)|->Q(x,y)` is measurable on the
chosen parameter space.  All families constructed below have a finite
permutation parameter and finitely many compact Haar parameters, so this
condition is literal.

For a tuple `n`, put

```text
e_n(Q)=max_(i<r) mu^2{
 Q(T^(n_i)x,T^(n_i)y)!=T^(n_i)Q(x,y)}.                   (1.2)
```

### Proposition 1.1 (randomized version of R-346, Proposition 5.1)

For every probability `Pi` on `L`,

```text
|| (K_Pi)_*(Delta_n times Delta_n)-Delta_n ||_TV
 <=r integral e_n(Q)dPi(Q).                              (1.3)
```

More generally, the maximum in (1.2) may be replaced by the sum of the
role errors, giving their `Pi`-average on the right side.

#### Proof

First sample `Q~Pi`, independently sample `x,y~mu`, and put `w=Q(x,y)`.
For every fixed `Q`, the Latin row property makes `w` have law `mu`.
Couple the kernel output

```text
(Q(T^(n_i)x,T^(n_i)y))_(i<r)                             (1.4)
```

with

```text
(T^(n_i)w)_(i<r).                                        (1.5)
```

Conditional on `Q`, the second vector has law `Delta_n`, and the union
bound makes the disagreement probability at most `r e_n(Q)`.  Average in
`Q` and use the coupling characterization of total variation.  `square`

Randomization therefore cannot erase a graph row if the probability
measure is supported, or merely concentrated on average, on operations
which are equivariant at that row.

---

## 2. An exact cyclic camouflage model

Fix `r>=2`.  Let `N` be an odd prime, let `H` be odd, and put

```text
A=Z/NZ,                    C=R/Z,
X_(N,H)=A times C times Z/HZ                              (2.1)
```

with product Haar probability.  Define the period-`H` automorphism

```text
P(a,u,i)=(a,u,i+1).                                      (2.2)
```

The base operation is

```text
Q_0((a,u,i),(b,v,j))=(a+b,u+v,2i-j).                    (2.3)
```

Since `H` is odd, multiplication by `2` is invertible on `Z/HZ`.
Consequently every row and column of `Q_0` is a Haar-preserving
isomorphism.  It is affine on an abelian group with commuting coefficient
automorphisms

```text
alpha=(1,1,2),                 beta=(1,1,-1),             (2.4)
```

so it is medial.  Moreover `alpha(0,0,1)+beta(0,0,1)` is
`(0,0,1)`, and hence

```text
Q_0(P^k x,P^k y)=P^k Q_0(x,y)             for every k in Z. (2.5)
```

For a permutation `pi of A`, phases `tau_a in C`, and
`rho_a in Z/HZ`, define

```text
S_(pi,tau,rho)(a,u,i)=(pi(a),u+tau_a,i+rho_a).           (2.6)
```

Every such `S` preserves Haar probability and commutes with `P`.  Put

```text
Q_S=S^(-1) Q_0(S times S).                               (2.7)
```

Conjugacy preserves the full-Latin and medial identities, and (2.5)--(2.6)
give exact `P`-equivariance for every `Q_S`.

Let `Pi_(N,H)` be the law obtained by choosing

```text
pi uniformly in Sym(A),
(tau_a) iid Haar on C,
(rho_a) iid uniform on Z/HZ,                              (2.8)
```

all independently.

### Lemma 2.1 (explicit coordinate formula)

For `x=(a,u,i),y=(b,v,j)`, set

```text
c=pi^(-1)(pi(a)+pi(b)).                                  (2.9)
```

Then

```text
Q_S(x,y)=
 (c,
  u+v+tau_a+tau_b-tau_c,
  2i-j+2rho_a-rho_b-rho_c).                              (2.10)
```

#### Proof

Apply `S` to the two inputs, use (2.3), and then apply `S^(-1)` in the
output column `c`.  `square`

The terms `-tau_c,-rho_c` are fresh one-time pads whenever the output
column `c` differs from every input column and from the other output
columns.

### Lemma 2.2 (randomly conjugated addition is locally random)

Let `a_1,b_1,...,a_r,b_r` be iid uniform in `A`, independently of uniform
`pi in Sym(A)`, and put

```text
c_i=pi^(-1)(pi(a_i)+pi(b_i)).                            (2.11)
```

If `N>=8r`, then

```text
|| Law((a_i,b_i,c_i)_(i<r))-uniform_(A^(3r)) ||_TV
 <=20r^2/N.                                              (2.12)
```

#### Proof

Call the following events bad.

1. Two of the `2r` input labels coincide.
2. After revealing the `2r` distinct images
   `pi(a_i),pi(b_i)`, one of the `r` sums
   `pi(a_i)+pi(b_i)` equals a revealed image.
3. Two of those `r` sums coincide.

The first event has probability at most `(2r choose 2)/N`.  Conditional
on distinct inputs, their images form a uniformly random injective
`2r`-tuple.  Each equality in 2 or 3 is a nontrivial linear equation in
one unrevealed entry after the other entries are fixed.  That entry is
uniform on a set of at least `N-2r+1` values.  There are at most `2r^2`
equations of type 2 and `(r choose 2)` of type 3.  The union bound gives

```text
P(bad)<= (2r choose 2)/N
         +(2r^2+(r choose 2))/(N-2r+1).                  (2.13)
```

On the complement, the `r` sum labels are distinct and have not yet
appeared in the range of the partially exposed permutation.  Their
preimages `c_i` are therefore a uniform ordered sample without
replacement from the `N-2r` unused domain labels.  Couple this with `r`
iid uniform labels.  The coupling fails only if an iid label hits one of
the `2r` inputs or two iid output labels collide, an event of probability
at most

```text
(2r^2+(r choose 2))/N.                                   (2.14)
```

Adding (2.13)--(2.14) and using `N>=8r` gives the deliberately loose
bound `20r^2/N`.  `square`

### Theorem 2.3 (total-variation camouflage with exact graph memory)

Let `K_(N,H)` be the kernel (1.1) induced by `Pi_(N,H)`.  Then

```text
|| mu_(N,H)^(2r)(du)K_(N,H)(u,dz)-mu_(N,H)^(3r) ||_TV
 <=20r^2/N.                                              (2.15)
```

On the other hand, for every signed integer tuple `n`,

```text
(K_(N,H))_*(Delta_n^P times Delta_n^P)=Delta_n^P         (2.16)
```

exactly.

#### Proof

Sample `r` independent input pairs.  Lemma 2.2 couples their `2r` input
columns and `r` output columns with `3r` independent uniform column
labels outside an event of probability `20r^2/N`.  On the good event all
output columns `c_i` are distinct and avoid every input column.  Conditional
on all column labels and on `pi`, the variables

```text
(tau_(c_i),rho_(c_i))_(i<r)                              (2.17)
```

are fresh independent Haar variables, independent of all input circle and
cyclic coordinates and of the masks attached to the input columns.
Formula (2.10) therefore makes the `r` output circle/cyclic coordinate
pairs independent Haar variables, independent of all `2r` input points.
This extends the column coupling to the full points and proves (2.15).

For (2.16), condition on `Q_S` and take independent `x,y`.  Exact
equivariance gives

```text
Q_S(P^(n_i)x,P^(n_i)y)=P^(n_i)Q_S(x,y)                  (2.18)
```

simultaneously for all roles.  The Latin property makes `Q_S(x,y)` Haar,
so the output vector has law `Delta_n^P`.  Averaging in `S` changes
nothing.  `square`

Thus the averaged kernel is arbitrarily close to the constant product
kernel under independent inputs while its restriction to every physical
two-row graph input is exactly graph-preserving.

---

## 3. Transport from a cyclic tower to an arbitrary aperiodic system

We use the exact periodic approximation proved in R-346.

### Imported lemma 3.1 (odd cyclic approximation)

For an aperiodic automorphism `T`, a finite set `F subset Z`, and
`delta>0`, there exist an odd `H`, an atomless standard base `B`, a
probability isomorphism

```text
X=B times Z/HZ                                           (3.1)
```

and `P(b,i)=(b,i+1)` such that

```text
d_u(T^k,P^k)<delta                  for every k in F.     (3.2)
```

Here `d_u(A,B)=mu{x:Ax!=Bx}` after fixed mod-zero representatives.  The
statement includes negative powers.

Since `B` is atomless, for every prime `N` it is probability-isomorphic to

```text
Z/NZ times (R/Z).                                        (3.3)
```

Transport the complete family in Section 2 through (3.1)--(3.3).  Every
transported `Q_S` remains a measured full-Latin medial operation and is
exactly equivariant for `P`.

### Lemma 3.2 (uniform approximate equivariance)

For every transported `Q_S` and every `k in F`,

```text
mu^2{Q_S(T^k x,T^k y)!=T^kQ_S(x,y)}
 <=3d_u(T^k,P^k)<3delta.                                 (3.4)
```

The bound is uniform in all random parameters.

#### Proof

Let `D_k={x:T^kx!=P^kx}`.  If neither input nor the output `Q_S(x,y)` lies
in `D_k`, exact `P`-equivariance gives the desired `T`-equivariance.
The two inputs and the Latin output all have marginal `mu`; the union bound
therefore gives `3mu(D_k)`.  `square`

### Theorem 3.3 (camouflaged approximate graph idempotence)

Let `T` be aperiodic on an atomless standard probability space.  For every
finite signed `r`-tuple `n` and every `epsilon>0`, there is a probability
measure `Pi=Pi(n,epsilon)` on medial measured full-Latin operations such
that, for its averaged kernel `K_Pi`,

```text
sup_(Q in supp Pi) e_n(Q)<epsilon/r,                     (3.5)

|| mu^(2r)(du)K_Pi(u,dz)-mu^(3r) ||_TV<epsilon,          (3.6)

|| (K_Pi)_*(Delta_n times Delta_n)-Delta_n ||_TV
 <epsilon.                                               (3.7)
```

#### Proof

Apply Lemma 3.1 to `F={n_0,...,n_(r-1)}` with

```text
delta<epsilon/(3r).                                      (3.8)
```

Choose an odd prime `N>=8r` so large that

```text
20r^2/N<epsilon.                                         (3.9)
```

Transport `Pi_(N,H)`.  Lemma 3.2 gives (3.5), Theorem 2.3 gives (3.6),
and Proposition 1.1 gives (3.7).  `square`

Theorem 3.3 is a simultaneous statement.  There is no finite-test family
hidden in its choice: (3.6) controls every bounded measurable joint test
under the fixed product input measure.

---

## 4. The moving graph is still detected with asymptotic certainty

For a tuple `n`, choose Borel representatives and let

```text
G_n={(T^(n_0)x,...,T^(n_(r-1))x):x in X} subset X^r.     (4.1)
```

On an atomless space and for `r>=2`,

```text
mu^r(G_n)=0,                    Delta_n(G_n)=1.           (4.2)
```

Indeed, condition on the first coordinate: every other coordinate is a
single prescribed point and atomlessness gives zero product measure.

### Corollary 4.1 (explicit moving detector)

The kernel in Theorem 3.3 satisfies

```text
[(K_Pi)_*(Delta_n times Delta_n)](G_n)>1-epsilon,         (4.3)
```

whereas the constant product kernel sends every input law to `mu^r` and
therefore assigns `G_n` mass zero.  Consequently

```text
|| (K_Pi)_*(Delta_n times Delta_n)-mu^r ||_TV
 >1-epsilon.                                             (4.4)
```

At the same time its product-reference joint law differs from that of the
constant product kernel by less than `epsilon`, by (3.6).

This is a literal test set, not the phrase "moving tests."  The input
measure `Delta_n^2` is supported on a `mu^(2r)`-null set, and the output
detector is the explicit orbit graph `G_n`.

---

## 5. Application to a hypothetical nonproduct cluster

Now take the route's input exactly as stated.  Let `T` be nontrivial and
mixing, let `n(m)` be pairwise-separated `r`-tuples, and suppose

```text
lambda_m=Delta_(n(m)) ->lambda.                          (5.1)
```

For the threefold problem, twofold mixing makes every pair marginal of
`lambda` equal to `mu^2`; the present argument does not otherwise use
pairwise independence.  The conclusion below therefore applies in
particular when `lambda!=mu^3` is a fixed hypothetical nonproduct cluster.

Choose any `epsilon_m downarrow 0`, and only after the row `n(m)` is fixed
apply Theorem 3.3.  Denote the resulting probability and kernel by
`Pi_m,K_m`, and put

```text
eta_m(du,dz)=mu^(2r)(du)K_m(u,dz),
rho_m=(K_m)_*(lambda_m times lambda_m).                  (5.2)
```

### Theorem 5.1 (product-kernel convergence with nonproduct graph output)

One has

```text
||eta_m-mu^(3r)||_TV ->0,                                (5.3)
||rho_m-lambda_m||_TV ->0,                               (5.4)
rho_m ->lambda.                                          (5.5)
```

Thus, if `lambda!=mu^r`, the kernels converge to the constant product
kernel in the complete fixed product-reference test topology, but their
values on the moving physical input laws converge to the nonproduct law
`lambda`.

#### Proof

Equation (5.3) is (3.6), and (5.4) is (3.7).  Weak convergence in (5.1)
together with the total-variation error in (5.4) gives (5.5).  `square`

For every bounded measurable `H` on `X^(3r)`, (5.3) gives

```text
|integral H d eta_m-integral H dmu^(3r)|
 <=2||H||_infinity ||eta_m-mu^(3r)||_TV ->0.             (5.6)
```

Hence (5.3) dominates every topology generated by a fixed finite or
countable collection of tests of the form

```text
integral a(u)[integral b(z)K_m(u,dz)]dmu^(2r)(u),        (5.7)
```

and even by arbitrary bounded joint tests `H(u,z)`.  No diagonal
subsequence or minimax selection can improve such a topology enough to
control (5.4).

The apparent paradox is resolved at the level of representatives.
A Markov kernel obtained by disintegrating `eta_m` is defined only
`mu^(2r)`-almost everywhere.  Its restriction to the support of
`lambda_m^2`, a `mu^(2r)`-null graph set, is not recorded by `eta_m` at
all.  The original randomized operations select a particular jointly
measurable representative on that null set, and Proposition 1.1 says that
this representative remembers the orbit graph.  The limit joint measure
in (5.3) forgets precisely that information.

---

## 6. Exact minimax and quantifier audit

Let a product-reference payoff be

```text
Phi_H(K)=integral H(u,z)K(u,dz)dmu^(2r)(u),              (6.1)
```

for a bounded fixed `H`.  Let the physical-row payoff be

```text
Psi_(m,B)(K)=integral K(u,B)d(lambda_m times lambda_m)(u). (6.2)
```

Theorem 3.3 and Corollary 4.1 prove the simultaneous estimates

```text
sup_(||H||_infinity<=1)
 |Phi_H(K_m)-integral H dmu^(3r)| ->0,                   (6.3)

Psi_(m,G_(n(m)))(K_m)>1-epsilon_m,
mu^r(G_(n(m)))=0.                                        (6.4)
```

Thus even taking the supremum over **all** fixed product-reference tests
before minimizing over randomized operations gives no control of the
moving graph payoff.  The two payoffs use mutually singular input
measures.

The order of choices in the construction is exactly

```text
1. choose the physical row n(m);
2. choose the desired error epsilon_m;
3. choose an odd periodic approximation P_m at those powers;
4. choose the number N_m of tower-column packets;
5. average the centralizer conjugates Q_(m,S);
6. apply Proposition 1.1 to that same physical row.       (6.5)
```

The operation distribution in step 5 depends on the row through `P_m`.
Weak convergence of `lambda_m` cannot be invoked between steps 5 and 6.
Conversely, choosing one distribution before all rows would require one
operation approximately equivariant on an unbounded set of powers; no
such assertion is supplied by odd-tower approximation.

A genuine positive minimax lemma would therefore need at least one of:

```text
uniform kernel control on the supports of all lambda_m^2;
a common dominating measure with uniformly integrable densities
    d(lambda_m^2)/dmu^(2r);
supremum-norm precompactness of pointwise kernel representatives;
or a fixed operation distribution chosen before the escaping rows.       (6.6)
```

The first and third contain the missing moving-graph uniformity, the
second is impossible because off-diagonal graph laws are singular on an
atomless space, and the fourth is not obtained from finite odd towers.

---

## 7. Registry ledger

### Proposed mechanism

Average approximately equivariant medial Latin operations at each bad
row; use compactness or minimax on their induced six-to-three kernels to
replace the moving kernel by a fixed limiting kernel and then pass
`lambda_m^2->lambda^2`.

### Strongest rigorously proved result

Theorem 3.3 constructs averages whose kernel joint laws converge in total
variation to the constant product kernel while Proposition 1.1 returns
the physical row in total variation.  Theorem 5.1 applies this
simultaneously to any hypothetical nonproduct cluster sequence.

### Exact unresolved step

Promote convergence of kernels modulo `mu^(2r)` to convergence of their
chosen representatives on the singular, moving supports of
`lambda_m^2`.  The cyclic construction proves that no fixed finite-test,
countable-test, weak, or integrated-total-variation topology supplies this
promotion.

### Strength classification

The desired promotion is a uniform separated-row theorem of the same
strength as the missing multiple-mixing conclusion.  Product-reference
kernel compactness is strictly weaker, as witnessed by the explicit
stress.

### Concrete tests

Odd cyclic towers; arbitrary signed time tuples; random permutations of
tower columns; independent circle and cyclic column rotations; exact
physical graph sets `G_n`; all bounded joint product-reference tests; and
a conditional application to a nonproduct pairwise-independent cluster.

### Adversarial objections answered

- Every operation in the support is full Latin and medial, not merely an
  average with those properties.
- Approximate equivariance holds uniformly over the support at the chosen
  signed powers.
- Randomization is performed before sampling the two graph rows.
- The graph-return estimate is total variation, not Cesaro or subsequential.
- Kernel precompactness is strengthened to total-variation convergence of
  its product-reference joint law.
- The detector `G_n` and its zero/product versus unit/graph masses are
  explicit.
- The cyclic stress is not claimed to be a counterexample transformation;
  it is transported to each finite row of any aperiodic automorphism.
- The nonproduct cluster is used conditionally as the route's assumed
  input, not asserted to exist independently.

**Status:** completed randomized odd-tower/minimax audit.  Averaging can
make the six-to-three kernel maximally precompact on every fixed
product-reference test while leaving its moving singular graph action
unchanged.  The proposed compactness arrow is therefore blocked exactly
at representative control on the graph supports.
