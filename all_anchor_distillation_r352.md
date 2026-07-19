# R-352 — All-anchor replicas, local distillation, and the noisy-parity obstruction

## 0. Scope and exact verdict

Fix `r>=3`, `N>=1`, and `rho` with `0<|rho|<1`.  On
`{−1,1}^r` put

```text
p_rho(x_0,...,x_(r-1))
 =2^(−r)(1+rho product_i x_i).                         (0.1)
```

Every proper marginal is uniform product and the only nonzero
nonconstant Fourier coefficient is the full parity coefficient `rho`.
For every role, form `N` conditionally independent copies of all the
other roles over the common variable in that role.  Take the independent
product of the resulting `r` anchor-stars and regroup all variables of
the same original role into one superrole.  Denote the resulting
`r`-partite law by `Lambda_N`.

This note gives a complete calculation of this proposed distillation
mechanism.

1. A deleted-anchor face has maximal correlation `rho^2` across every
   nontrivial cut when `N>=2` (and zero when `N=1`).  Its mutual
   information is linear in `N`.
2. `Lambda_N` is product on every set of at most `r-2` superroles.  Its
   only nonproduct proper faces are the `r` deleted-superrole faces, one
   inherited from each anchor-star.
3. Across a singleton cut `j | -j`, there is exactly one nonconstant
   singular direction which can approach one: the bit belonging to the
   `j`th anchor.  Every further singular value is at most `|rho|`,
   uniformly in `N`.  Across a cut having at least two roles on each side,
   maximal correlation is exactly `|rho|`.
4. The centered `r`-partite local correlation of `Lambda_N` is exactly
   `|rho|`, uniformly in `N`.  The upper bound is an explicit Fourier--
   Finner inequality and remains true after arbitrary local stochastic
   encoders.
5. Consequently arbitrary `N`-dependent local stochastic encoders, with
   arbitrary finite output alphabets, stay a fixed positive total-
   variation distance from every nontrivial finite full-Latin
   proper-product law.  The bound is uniform both in `N` and in the size
   of the output alphabet.  Thus Slepian--Wolf coding, random binning, and
   private local randomization cannot simultaneously productize all
   proper faces and retain invertibility from every `r-1` outputs on this
   stress model.

The conclusion concerns **local** regrouping.  Each separate conditional
star can have an ordinary high-arity graph-cluster origin, but neither the
independent all-anchor product nor its regrouping is automatically a
fixed-`r` ordinary off-diagonal cluster of the original transformation.
That origin audit is given in Section 9.

---

## 1. Exact construction

For every anchor role `i in [r]`, let `A_i` be uniform on `{−1,1}`.  Given
`A_i=a`, independently for `k=1,...,N` sample

```text
(B_(i,j,k))_(j!=i)
```

with conditional density

```text
2^(−(r−1))
 (1+rho a product_(j!=i) B_(i,j,k)).                  (1.1)
```

The `r` collections indexed by `i` are mutually independent.  Superrole
`j` observes

```text
V_j=(A_j,(B_(i,j,k))_(i!=j,1<=k<=N)).                 (1.2)
```

The law of `(V_0,...,V_(r-1))` is `Lambda_N`.  Relative to the product
uniform law of all the bits in (1.2), its density is

```text
product_(i=0)^(r−1) product_(k=1)^N
 (1+rho A_i product_(j!=i) B_(i,j,k)).                (1.3)
```

It is useful to generate one row of the `i`th star by taking `r-2`
independent uniform leaf bits and an independent noise bit `Z_(i,k)` with

```text
E Z_(i,k)=rho,                                        (1.4)
```

and choosing the last leaf so that

```text
product_(j!=i) B_(i,j,k)=A_i Z_(i,k).                 (1.5)
```

Write

```text
h=h_2((1+rho)/2),                                     (1.6)
```

where `h_2` is binary entropy in bits.

---

## 2. The deleted-anchor face

Delete `A_i` from the `i`th star and write

```text
P_k=product_(j!=i) B_(i,j,k).                         (2.1)
```

The resulting density is

```text
2^(−N(r−1)) (1/2) sum_(a=+-1)
 product_(k=1)^N (1+rho a P_k)

=2^(−N(r−1))
 sum_(S subset [N], |S| even)
 rho^|S| product_(k in S) P_k.                        (2.2)
```

Equivalently,

```text
P_k=A_i Z_(i,k),                                      (2.3)
```

where the latent `A_i` is uniform and the `Z_(i,k)` are iid with mean
`rho`.  Therefore

```text
E product_(k in S)P_k
 =0                    if |S| is odd,
 =rho^|S|              if |S| is even.               (2.4)
```

### Proposition 2.1 (all deleted-face cut correlations)

Partition the `r-1` leaf roles into two nonempty sets `U,V`.  The maximal
correlation between the complete arrays held by `U` and `V` is

```text
0        if N=1,
rho^2    if N>=2.                                     (2.5)
```

#### Proof

For each row put

```text
U_k=product_(j in U)B_(i,j,k),
V_k=product_(j in V)B_(i,j,k).                        (2.6)
```

All remaining degrees of freedom are independent nuisances.  The vector
`U=(U_k)` is uniform, and

```text
V=U odot W,       W_k=A_i Z_(i,k),                    (2.7)
```

with `W` independent of `U`.  Thus the conditional-expectation operator
is convolution on `{−1,1}^N`.  Its Fourier multiplier at `S subset [N]`
is

```text
hat nu(S)=E product_(k in S)W_k
          =1_(|S| even) rho^|S|.                      (2.8)
```

The largest nonconstant absolute multiplier is zero for `N=1`, and is
`rho^2`, attained by every two-element `S`, for `N>=2`.  QED.

Let

```text
delta_N=H(A_i | P_1,...,P_N).                         (2.9)
```

Then

```text
H((B_(i,j,k))_(j!=i,k<=N))
 =1+N(r−2+h)−delta_N.                                (2.10)
```

Across every leaf-role cut `U|V`, all dependence is carried by the parity
vectors in (2.6), and

```text
I(U-array;V-array)=N(1−h)−1+delta_N.                 (2.11)
```

For `N=1`, `delta_1=h` and (2.11) is zero, as it must be.  For nonzero
`rho`, `delta_N` tends to zero by the law of large numbers, so (2.11) is
linear in `N` even though maximal correlation stays equal to `rho^2`.

---

## 3. Proper faces and entropy of the regrouped source

### Proposition 3.1 (exact independence level)

Every collection of at most `r-2` superroles under `Lambda_N` is uniform
product.  If superrole `i` is deleted, the only nonproduct component of
the remaining `r-1` roles is the deleted-anchor face of the `i`th star;
all other star components are product and independent of it.

#### Proof

Consider one star anchored at `i`.  If a selected set of superroles
contains `i` but omits at least one leaf role, (1.1) integrates to product
uniform.  If it omits `i` and at least one leaf role, averaging over the
missing leaf also gives product uniform.  Hence a nonproduct marginal of
this star can occur only when all `r-1` leaves and not the anchor are
retained.  Taking the independent product over the `r` stars gives the
claim.  QED.

Consequently, across every nontrivial bipartition of the complete deleted
superrole face `V_(-i)`, maximal correlation is also exactly `rho^2` for
`N>=2` (and zero for `N=1`): the other `r-1` star components are product,
so Proposition 2.1 and tensorization apply without change.

Each superrole has entropy

```text
H(V_j)=1+(r−1)N.                                      (3.1)
```

If `C subset [r]` and `1<=|C|=c<=r-2`, then

```text
H(V_C)=c[1+(r−1)N].                                  (3.2)
```

For a deleted superrole,

```text
H(V_(-i))
 =r+[r(r−2)+h]N−delta_N,                             (3.3)
```

whereas the full entropy is

```text
H(V_0,...,V_(r−1))
 =r+rN(r−2+h).                                        (3.4)
```

In particular,

```text
H(V_i | V_(-i))=(r−1)Nh+delta_N.                     (3.5)
```

These identities are direct sums of the star entropy
`1+N(r−2+h)` and (2.10).

---

## 4. Every cut and the singleton-cut spectrum

Put

```text
a=atanh(rho).
```

For the star anchored at `i`, the posterior mean based on all leaf
parities is

```text
E(A_i | P_1,...,P_N)
 =tanh(a sum_(k=1)^N P_k).                            (4.1)
```

Define

```text
q_N^2
 =E |E(A_i | P_1,...,P_N)|^2
 =E_Z tanh^2(a sum_(k=1)^N Z_k),                     (4.2)
```

where the last expectation uses iid `Z_k` of mean `rho`.  Then

```text
q_1=|rho|,       q_N<1,       q_N ->1.                (4.3)
```

The convergence follows from the law of large numbers; strict inequality
at finite `N` follows from full support when `|rho|<1`.

### Proposition 4.1 (all superrole cut maximal correlations)

For a nontrivial cut `C | C^c` of the superroles,

```text
rho_m(V_C,V_(C^c))
 =q_N       if min(|C|,|C^c|)=1,
 =|rho|     if |C|>=2 and |C^c|>=2.                  (4.4)
```

#### Proof

The cut operator is a tensor product over the independent anchor-stars,
so its maximal correlation is the maximum of their maximal correlations.

If the anchor is alone on one side, the star operator has binary domain
and its only nonconstant singular value is (4.2).  If the anchor shares
its side with at least one leaf role and the other side contains at least
one leaf role, take the parity of the leaves on each side.  After
multiplying the parity on the anchor side by the anchor, one obtains `N`
independent binary symmetric channels of correlation `rho`, plus
independent nuisance variables.  Their maximal correlation is `|rho|` by
tensorization.  Formula (4.4) follows, using `q_N>=q_1=|rho|`.  QED.

The full spectrum on a singleton cut is more useful than its norm.

### Proposition 4.2 (only one near-common direction)

Let `K_j:L^2(V_j)->L^2(V_(-j))` be conditional expectation and list its
singular values with multiplicity:

```text
1=s_1(K_j)>=s_2(K_j)>=s_3(K_j)>=... .                 (4.5)
```

Then

```text
s_2(K_j)=q_N,          s_k(K_j)<=|rho| for k>=3.      (4.6)
```

#### Proof

The `j`th star contributes the two singular values `1,q_N`.  For every
star `i!=j`, the bit array held by party `j` and the sufficient parity
array held by the other parties form `N` independent binary symmetric
channels of correlation `rho`; their nonzero singular values are
`|rho|^d`, with multiplicity `binom(N,d)`, `0<=d<=N`.  The complete cut
operator is the tensor product of these `r` operators.  The only
nonconstant tensor singular value not containing one of the BSC
nonconstant factors is `q_N`.  Every other nonconstant value is at most
`|rho|`; products containing `q_N` are still at most `|rho|`.  QED.

---

## 5. Exact multipartite local correlation

For an `r`-partite law `P`, define

```text
M_r(P)=sup |E product_j f_j(X_j)|,                    (5.1)
```

where `E f_j=0` and `||f_j||_2<=1` for every `j`.

### Theorem 5.1 (uniform all-anchor correlation bound)

For every `r>=3` and `N>=1`,

```text
M_r(Lambda_N)=|rho|.                                  (5.2)
```

The same upper bound holds after arbitrary local stochastic encoders.

#### Proof

Expand every `f_j(V_j)` in the Walsh basis.  A nonzero term in the
expectation must, for each star `i`, choose the same row subset
`S_i subset [N]` in every leaf role `j!=i`; the exponent of the anchor
`A_i` must equal `|S_i| mod 2`.  Hence

```text
E product_j f_j(V_j)
 =sum_(S_0,...,S_(r−1)) rho^(sum_i |S_i|)
   product_j
   fhat_j(|S_j| mod 2,(S_i)_(i!=j)).                  (5.3)
```

The all-empty term vanishes because every `f_j` is centered.  Every other
weight in absolute value is at most `|rho|`.

It remains to bound the unweighted absolute sum by `product_j||f_j||_2`.
First fix the parity vector

```text
e_i=|S_i| mod 2.                                      (5.4)
```

For this block, the `j`th coefficient array is a function of all vertex
indices `S_i` except `S_j`.  Finner's inequality for the complete
`(r-1)`-uniform hypergraph gives

```text
sum_(S_0,...,S_(r−1))
 product_j |g_j((S_i)_(i!=j))|
 <=product_j ||g_j||_(r−1)
 <=product_j ||g_j||_2.                               (5.5)
```

The second inequality uses `r-1>=2` and counting measure.  Sum the
`2^r` parity blocks and apply Holder with exponent `r` to their block
`L^2` norms.  Since the `ell^r` norm is at most the `ell^2` norm, the
result is

```text
|E product_j f_j(V_j)|<=|rho| product_j||f_j||_2.     (5.6)
```

Equality is attained by choosing one star `i` and one row `k`, taking

```text
f_i=A_i,       f_j=B_(i,j,k)  (j!=i).                 (5.7)
```

For local stochastic encoders, adjoin independent private random seeds.
Given centered output functions `F_j`, put

```text
g_j(V_j)=E(F_j | V_j).                                (5.8)
```

Conditional independence of the local seeds gives
`E product_j F_j=E product_j g_j`; every `g_j` is centered and its
`L^2` norm is at most that of `F_j`.  Apply (5.6).  QED.

---

## 6. Finite full-Latin laws are uniform

Call a finite `r`-partite law `L` full-Latin proper-product if every
`r-1` marginal is the product of its one-coordinate marginals and every
coordinate is a deterministic function of the other `r-1` coordinates.
Discard zero-mass letters from each alphabet.

### Lemma 6.1

If `r>=3`, all coordinate alphabets of `L` have a common size `q`, and
all one-coordinate marginals are uniform.

#### Proof

Fix different coordinates `i,j` and fix values `z` of the remaining
`r-2` coordinates.  Full support of every product `(r-1)`-marginal and
the two deterministic reconstruction properties show that the supported
relation defines a bijection

```text
phi_z:A_j -> A_i.                                     (6.1)
```

At a supported tuple with `y_i=phi_z(y_j)`, compute its mass first from
the marginal deleting `i` and then from the marginal deleting `j`.
Cancellation of the coordinates in `z` gives

```text
p_j(y_j)=p_i(phi_z(y_j)).                             (6.2)
```

Keep `y_j` fixed and vary one coordinate among `z`.  Because `r>=3` and
every other coordinate can also be reconstructed, the resulting values
of `phi_z(y_j)` run through all of `A_i`.  Thus `p_i` is constant.  The
bijections give equal cardinalities, and symmetry gives uniformity in
every role.  QED.

For `q=2`, the supported relation is necessarily an affine parity
equation

```text
product_j y_j=sigma,       sigma in {−1,1}.            (6.3)
```

Indeed every Boolean function which is bijective in each individual
argument is XOR, up to complementing output labels.

---

## 7. A decoder bound from the singleton spectrum

Local stochastic processing cannot increase singular values of a
conditional-expectation operator.  One way to see this without any
finite-space restriction on the source is to realize every Markov kernel
using an independent uniform seed.  Adjoining the seed adds only zero
singular directions, and passing to the output sigma-algebra compresses
the cut operator on both sides.  The singular-value ideal property then
applies to (4.6).

### Lemma 7.1 (uniform-symbol decoding)

Suppose a local encoder of `V_j` produces a uniform variable `Y` on
`q>=3` symbols, the other local encoders produce `W`, and a decoder
estimates `Y` from `W` with error at most `epsilon`.  Then

```text
epsilon
 >=1-sqrt(rho^2+2(1-rho^2)/q).                        (7.1)
```

#### Proof

Let `1=t_1>=t_2>=...>=t_q>=0` be the singular values of conditional
expectation from `L^2(Y)` to `L^2(W)`.  If
`pi_y(W)=P(Y=y|W)`, an orthonormal indicator basis gives

```text
sum_(k=2)^q t_k^2
 =q E sum_y pi_y(W)^2−1
 >=q(1−epsilon)^2−1.                                  (7.2)
```

The last step uses
`sum_y pi_y^2 >= (max_y pi_y)^2` and Jensen.  By data processing and
(4.6),

```text
sum_(k=2)^q t_k^2<=1+(q−2)rho^2.                      (7.3)
```

Combining (7.2) and (7.3) gives (7.1).  QED.

For a uniform binary proper-product output law, all proper Fourier
coefficients vanish, so its density is

```text
2^(−r)(1+theta product_j y_j).                         (7.4)
```

The optimal error in reconstructing one bit from the rest is
`(1-|theta|)/2`.  Theorem 5.1 gives `|theta|<=|rho|`, and hence

```text
epsilon>= (1-|rho|)/2.                                (7.5)
```

### Theorem 7.2 (uniform total-variation separation from Latin laws)

Let `Q` be the output of arbitrary, possibly `N`-dependent, local
stochastic encoders applied to `Lambda_N`.  Let `L` be any nontrivial
finite full-Latin proper-product law on `r` roles.  Then

```text
||Q-L||_TV >= c_(r,rho)>0,                            (7.6)
```

where one may take

```text
c_(r,rho)=1/(r+1) min(
 (1-|rho|)/2,
 1-sqrt((2+rho^2)/3)
).                                                     (7.7)
```

This bound is independent of `N` and of the alphabet size of `L`.

#### Proof

Put `delta=||Q-L||_TV`.  By Lemma 6.1 the marginal of `L` in every role
is uniform on a common `q`-point alphabet.  Each marginal of `Q` is within
`delta` of uniform.  For every role choose a local maximal-coupling Markov
kernel which sends that marginal exactly to uniform and changes its input
symbol with probability at most `delta`.  Apply these kernels
independently, obtaining another locally encoded law `Qtilde`.

The Latin relation fails under `Q` with probability at most `delta`.
After the marginal-uniformizing kernels it fails with probability at most

```text
(r+1)delta                                             (7.8)
```

by the union bound.  If `q>=3`, use the Latin decoder for any one role in
Lemma 7.1.  Its error is at most (7.8), while the right side of (7.1) is
at least

```text
1-sqrt((2+rho^2)/3).                                  (7.9)
```

If `q=2`, (6.3) and (7.8) give centered sign functions under `Qtilde`
whose product has absolute expectation at least
`1-2(r+1)delta`.  Theorem 5.1 bounds it by `|rho|`.
The two cases imply (7.6)-(7.7).  QED.

Thus allowing alphabets to grow with `N`, allowing private randomness,
or choosing a different encoder at every `N` does not evade the noisy-
parity stress.

### Corollary 7.3 (fixed standard-space Latin targets)

No sequence of local stochastic outputs of `Lambda_N` can converge to a
nontrivial full-Latin proper-product law on fixed standard probability
spaces, either in total variation or in the usual joining topology tested
on fixed measurable rectangles.

#### Proof

Fix a role `j`.  If `L^2_0(Y_j)` has dimension at least two, choose two
bounded orthonormal functions `u_1,u_2` in it.  In the Latin law, `Y_j` is
measurable from `Y_(-j)`, so there are bounded functions `v_1,v_2` of the
other roles with

```text
u_l(Y_j)=v_l(Y_(-j))       L-almost surely.            (7.10)
```

For total-variation convergence, centering and Gram--Schmidt perturb
`u_1,u_2` by `o(1)`, while (7.10) gives two cut singular values tending to
one.  For joining convergence, first approximate each `v_l` in `L^2` by
a bounded function measurable with respect to a finite product partition
of the other fixed coordinate spaces; all required norms and inner
products are then finite collections of fixed rectangle correlations.
The min--max characterization again gives a third total singular value
`s_3->1`, contradicting Proposition 4.2 and data processing.

If `L^2_0(Y_j)` has dimension one, the marginal has exactly two atoms.
The finite full-Latin argument of Lemma 6.1 makes all role marginals fair
binary, and the Latin relation is parity.  Convergence would make the
centered product correlation tend to one, contradicting Theorem 5.1.
The zero-dimensional case is the trivial one-point law.  QED.

---

## 8. What random binning can and cannot do

Productization alone is easy: every party may output only its independent
anchor bit, or fresh private randomness.  What is unavailable is
productization together with an asymptotically deterministic Latin
constraint.

The entropy calculation displays the tempting random-binning window.  If
every party emits `R` nearly uniform bits, independence of every proper
set would require at least the data-processing inequalities

```text
cR<=H(V_C)                  (c<=r−2),
(r−1)R<=H(V_(-i)).                                    (8.1)
```

By (3.2), the first family has ample slack below the one-party entropy;
the last inequality is the only nontrivial proper-face bound.  Moreover

```text
H(V_all)/r
 =1+N(r−2+h),

H(V_(-i))/(r−1)
 =[r+[r(r−2)+h]N−delta_N]/(r−1),                     (8.2)
```

and the second quantity exceeds the first asymptotically by

```text
N (r−2)(1−h)/(r−1)+o(N).                              (8.3)
```

Hence there is an entropy-rate interval in which all proper bin families
could look independent while the full bin family need not be independent.
Entropy bookkeeping by itself therefore does **not** refute the proposal.

Two sharper facts do.

1. If a distributed binning map is globally lossless and its `r-1`
   output faces are independent uniform `R`-bit strings, a full-Latin
   constraint would give

   ```text
   H(V_all)=H(B_all)=(r−1)R<=H(V_(-i))<H(V_all),       (8.4)
   ```

   a contradiction.  Thus a lossless Slepian--Wolf realization cannot be
   the desired Latinization.
2. A lossy or privacy-amplifying construction is still a family of local
   stochastic encoders.  If its bins are uniform on `q=2^R` symbols and
   every missing bin is decodable from the other `r-1` with error
   `epsilon`, Lemma 7.1 gives

   ```text
   epsilon
    >=1-sqrt(rho^2+2(1-rho^2)/2^R).                   (8.5)
   ```

   In particular, for growing-rate bins the error is asymptotically at
   least `1-|rho|`, not zero.  Approximate uniformity and approximate
   proper-product structure are covered by Theorem 7.2.

Random binning can erase the deleted-face mutual information (2.11), but
it cannot turn the unique near-common singleton-cut direction into the
many near-isometric directions required by a large Latin share.  The
binary endpoint is separately stopped by the exact multipartite bound
(5.2).

---

## 9. Ordinary off-diagonal graph-origin audit

The probability construction above must not be confused with a licensed
operation on fixed-arity off-diagonal clusters.

Suppose now that a proper-product law `lambda` really is an ordinary
pairwise-separated `r`-fold graph cluster of a mixing transformation and
that `r` is a least failed order.  The same-anchor theorem used in R-333
does give, for every fixed `N` and every chosen role `i`, the conditional
star

```text
int lambda_i(dx_i)
 product_(k=1)^N lambda_(−i|i)(dx_(−i)^k | x_i)       (9.1)
```

as an ordinary unweighted graph cluster, but at physical arity

```text
1+(r−1)N.                                             (9.2)
```

All physical time differences in that star can be made divergent.  This
licenses each finite star separately and only after the arity increase.

The following later steps are not automatic graph operations.

* Taking independent products of the `r` differently anchored stars is a
  probability-space tensor operation.  Tensor powers of one fixed graph
  row are licensed for a product transformation, but differently anchored
  star rows need not share one common physical time tuple.  A simultaneous
  ordinary graph realization requires an additional common-row theorem.
* Regrouping (1.2) puts variables coming from many distinct physical times
  into one superrole.  A power of a product transformation moves every
  track by one common exponent.  The star time matrix is not automatically
  of the additive `role time + fixed track offset` form needed to identify
  the regrouped law with an ordinary off-diagonal self-joining.
* A local encoder of a superrole is consequently a block map on several
  moving physical times, not a fixed observable evaluated at one time.
  If its block window or binning rule changes with the graph row, ordinary
  mixing cannot be applied to it: mixing controls fixed measurable
  observables, not tuple-dependent ones.
* Private stochastic encoders can be realized by adjoining Bernoulli
  seeds, but that is an extension of the system.  It does not repair the
  moving-time regrouping, and fresh row-dependent randomness is not a
  fixed factor map.

Thus the all-anchor construction has two independent audits.  Even as an
abstract local probability operation it fails on `p_rho` by Theorem 7.2.
Before that operation could be used in a proof for one transformation, a
common ordinary graph origin for the regrouped superroles would also have
to be proved.  No such licensing is supplied by conditional replication
alone.

The model `p_rho` is used only as an explicit probability/coding stress.
Nothing here claims that it is realizable as an off-diagonal cluster of a
mixing `Z`-automorphism.

---

## 10. Registry ledger

### Proposed mechanism

Harden every role simultaneously by conditional replication, tensor the
`r` anchor-stars, regroup by original role, and use distributed local
coding to erase each nonproduct deleted-anchor face while retaining the
amplified all-but-one reconstruction information.

### Strongest rigorous lemmas

For the mandatory noisy-parity stress:

```text
deleted-face cut maximal correlation =rho^2;

singleton superrole cut spectrum:
 one nonconstant value q_N->1, all later values <=|rho|;

M_r(Lambda_N)=|rho|;

inf_(local Q, finite full-Latin L)||Q-L||_TV
 >=c_(r,rho)>0.                                       (10.1)
```

All statements are uniform in the replica depth, allow arbitrary local
stochastic encoders, and include output alphabets growing with the depth.

### Exact failed step

Conditional replicas amplify one binary anchor experiment per singleton
cut, but local regrouping cannot create the additional near-isometric
cut directions required by a nonbinary Latin share.  Collapsing to binary
leaves the full parity correlation bounded by `|rho|`.  Hence neither
Slepian--Wolf coding nor random binning supplies the proposed fixed-`r`
Latinization.

### Strength classification

The obstruction refutes this particular universal local distillation
lemma already in an abstract proper-product probability model.  It does
not refute a genuinely origin-sensitive, nonlocal wiring peculiar to
off-diagonal limits.  Such a wiring would additionally have to solve the
common-row and moving-time graph-origin problems in Section 9.

### Concrete tests

The exact family `p_rho` for every `r>=3`, every finite replica depth,
every strict `0<|rho|<1`, deterministic and stochastic encoders, binary,
fixed nonbinary, and growing finite output alphabets.

### Remaining adversarial scope

The local stochastic kernels are allowed independent private seeds and
arbitrary depth dependence.  They do not allow a runtime public seed
shared by all roles; such a seed could manufacture a Latin tuple without
using the source and is not a distributed local encoder.  The calculation
does not cover a nonlocal graph-origin operation which couples different
superroles before encoding, nor does it assert that `p_rho` itself is an
off-diagonal limit of a mixing automorphism.  These are precisely the two
scope boundaries recorded in Section 9, rather than hidden exceptions to
Theorems 5.1 or 7.2.

**Status:** completed/registered.
