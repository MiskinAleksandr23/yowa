# R-239: infinite bouquet compatibility, a direction-selector Haar model, and the missing slab recursion

## 0. Outcome

Fix the binary proper-product line law

```text
P_rho(x,y,z)=2^(-3)(1+rho xyz),       -1<=rho<=1.       (0.1)
```

R-235 proves an origin-sensitive fact about a genuine recursively generated
sum grid: all axis arms through one cell are conditionally iid over that
cell.  R-234 proves that the corresponding bouquet constraints have a
strictly positive completion on `[3]^N` for every fixed `N`, after shrinking
`rho` with `N`.  The first question here is whether the shrinking is an
intrinsic endpoint obstruction.

It is not.  There is an explicit completion for one fixed `rho` at every
depth.

* Independently mark each coordinate direction hard with probability
  `p=|rho|` and free with probability `1-p`.
* Conditional on the marked directions, take Haar measure on the affine
  binary tensor space in which every line parallel to a hard direction has
  parity `sgn(rho)`.  Put no line constraint in a free direction.

For every `N`, the resulting law `nu_N^rho` on sign arrays indexed by
`[3]^N` has the following exact properties.

1. Every line has law `P_rho`, and every two distinct cells are independent.
2. At every cell, conditional on that cell, the `N` two-cell arms are iid
   with the conditional kernel of (0.1).  This holds in all three rerooted
   orientations.
3. The laws are invariant under `S_3^N semidirect S_N`, are projectively
   consistent under coordinate slices, and have full support for
   `|rho|<1`.
4. They are actual cell arrays, so every row/column and higher medial
   parity identity holds pointwise.  Their projective limit is a stationary
   field for `direct_sum_N Z/3Z`.

Thus line PI laws, arbitrarily large conditional-iid bouquets, every
rerooting, positivity, Hamming exchangeability, projectivity, translation
in the Hamming group, and all static sum-grid identities do **not** force
`rho` to be zero or an endpoint.

The model also locates its missing dynamic identity exactly.  Two parallel
old-direction line syndromes in two different complete slabs have product
moment

```text
|rho|,                                                 (0.2)
```

whereas product of the two complete slabs would force `rho^2`.  The same
direction selector is reused in all parallel lines.  Hence the model fails
the proper-complete-slab clause of R-109 for every `0<|rho|<1`, before one
even asks for the same-sequence graph recursion.  It is complementary to
the soft tensor model of R-109: that model passes every proper-slab law but
fails the R-235 star, with crossed syndrome moment `|rho|^(4/3)` instead of
`rho^2` in the ternary-line case.

There is no general depth-two operator contradiction between the star and
proper slabs.  The R-228 square has both: crossing arms give
`||K psi||_2^2`, while every pair of parallel complete rows is independent.
The crossing statistic uses one center slab and a joint coalition of both
remote slabs, so it is a pure three-slab top term and is not controlled by
proper-slab independence.  What R-228 lacks is the dynamic assertion that
its square is the same-marked-sequence graph cluster of its base joining.
That provenance is not a property of the square law alone.

The explicit R-234 density has a much smaller positivity interval because
it sets every unspecified Fourier coefficient to zero.  If
`delta_N^(234)` is its two-sided strict-positivity radius about zero, then

```text
delta_N^(234)
 =1/(N 3^(N-1)) [1+O(3^(-N))].                       (0.3)
```

Matching explicit lower and upper bounds, including the first correction,
are proved below.  This collapse is a feature of that sparse Fourier
completion, not of the bouquet constraints: `nu_N^rho` fills the omitted
parallel and higher moments and is positive for the same fixed soft `rho`
at every `N`.

Theorem 6.2 and Corollary 7.2 of R-234 are otherwise correct.  The former's
moment tables are even projectively consistent as signed tables; only their
sparse densities lose positivity.  The latter is a genuinely finite-window
stationary realization, with an additional radius depending on `N`, the
integer labels, and the local Gibbs inverse map.  It gives no uniform
all-depth `Z`-system.

The unresolved stronger conjunction is now sharp:

```text
one fixed soft scalar response
+ all conditional-iid stars
+ all R-109 proper slabs and R-151 channel reductions
+ the same marked Z-row graph recursion at every depth.                 (0.4)
```

Neither the construction below nor any earlier soft tensor construction
satisfies all four lines.  In particular, (0.3) gives no bound on the
finite-depth radii in R-187.

---

## 1. Tensor constraint spaces

It is clearest to construct the law in bits.  Put

```text
E=F_2^[3],
W={u in E: u_0+u_1+u_2=0}.                           (1.1)
```

For a set `A subset [N]` of active directions, define

```text
V_j(A)=W       if j in A,
V_j(A)=E       if j notin A,
K_A=tensor_(j=1)^N V_j(A) subset F_2^([3]^N).         (1.2)
```

The tensor product is the ordinary algebraic tensor product of finite
vector spaces, identified with arrays on `[3]^N`.

### Lemma 1.1 (line-constraint characterization)

`K_A` is exactly the space of bit arrays whose sum on every axis line in
each direction `a in A` is zero.  Directions outside `A` are unconstrained.

#### Proof

The condition that every `a`-fiber belong to `W` says precisely that the
array lies in

```text
E tensor ... tensor W tensor ... tensor E,            (1.3)
```

with `W` in position `a`.  Intersecting these coordinate tensor subspaces
over `a in A` gives (1.2).  This can also be read after choosing a basis of
`W` and extending it to a basis of `E`.  QED.

Let

```text
s=sgn(rho) in {+-1}       when rho!=0,
b=(1-s)/2 in F_2.                                      (1.4)
```

For `rho=0`, take `b=0`.  Let `mathbf 1` be the all-one bit array and put

```text
K_A^(s)=b*mathbf 1+K_A.                                (1.5)
```

If `xi in K_A^(s)` and `X_v=(-1)^(xi_v)`, every active line has sign
product `s`.  Indeed, a three-cell line contains `3b=b mod 2` copies of the
affine shift.

### Lemma 1.2 (two-point freeness)

For every `A` and every two distinct cells `v,w`, restriction

```text
K_A -> F_2^{ {v,w} }                                  (1.6)
```

is onto.

#### Proof

Evaluation at one coordinate label is a nonzero functional on both `E`
and `W`.  Evaluations at two distinct labels are linearly independent on
both spaces: on `W`, any two coordinate values determine the third.  The
two evaluation functionals at `v` and `w` on the tensor product (1.2) are
nonzero decomposable tensors.  In a coordinate where `v` and `w` differ,
their factors are distinct.  Over `F_2`, two nonzero linear functionals are
dependent only when equal, so the two full evaluation functionals are
independent.  This is equivalent to surjectivity of (1.6).  QED.

---

## 2. The exact star restriction

For `v in [3]^N`, let

```text
U_v=union_(a=1)^N L(v,a)                              (2.1)
```

be the Hamming radius-one star: the center and its `2N` noncentral
neighbors.

### Lemma 2.1 (no hidden star relation)

The image of the restriction map

```text
K_A -> F_2^(U_v)                                      (2.2)
```

is exactly the set of local patterns satisfying

```text
sum_(u in L(v,a)) z_u=0             for every a in A. (2.3)
```

There are no other linear relations on the star.

#### Proof

Coordinate-label permutations reduce to `v=0^N`.  Induct on `N`, starting
with the one-cell space at `N=0`.  Write

```text
K_A=K_(A intersection [N-1]) tensor V_N(A).           (2.4)
```

If the last direction is free, `V_N=E`; an element of (2.4) is an
arbitrary triple of old arrays.  The slice with last label zero supplies
an arbitrary admissible old star, and the other two slices independently
supply arbitrary values at their origins.  Thus the image gains two free
coordinates and no relation.

If the last direction is active, `V_N=W`; an element is a triple
`(z_0,z_1,z_2)` of old arrays with

```text
z_0+z_1+z_2=0.                                        (2.5)
```

Choose `z_0` extending the prescribed old-star pattern.  Evaluation at
the origin is onto on the old tensor space, so choose `z_1` with either
prescribed origin value and set `z_2=z_0+z_1`.  Its origin has exactly the
value required by the new line relation.  Hence the image gains one free
coordinate and precisely (2.3).  This completes the induction.  QED.

The affine version follows by translating the image.

### Corollary 2.2 (conditional hard/free arms)

Take Haar-uniform `X` in the sign version of `K_A^(s)`.  Conditional on
`X_v=x`, the arms through `v` are independent.  In an active direction
`a`, the two remote signs are uniform subject to

```text
Y_a Z_a=sx;                                           (2.6)
```

in a free direction they are uniform on `{+-1}^2`.

#### Proof

A surjective linear map sends Haar measure to uniform measure on its
image.  Lemma 2.1 makes the star marginal uniform on the affine set with
one parity equation for each active arm.  After the center is fixed, these
equations use disjoint pairs of variables, so the uniform law factors.
QED.

This lemma is the key point.  The constraints are global along complete
directions, but their restriction to one Hamming star has no extra
relation.

---

## 3. One fixed soft response at every depth

Fix `rho` and put `p=|rho|`.  Independently choose

```text
I_1,...,I_N iid Bernoulli(p),
A={j:I_j=1}.                                          (3.1)
```

Conditional on `A`, choose a Haar-uniform bit array in `K_A^(s)` and turn
it into signs.  Denote the resulting law by `nu_N^rho`.

### Theorem 3.1 (infinite projective bouquet model)

The family `(nu_N^rho)` has all of the following properties.

1. Every axis line has law `P_rho`.
2. Every pair of distinct cells is iid fair.
3. At every `v`, conditional on `X_v=x`, the `N` remote pairs are iid with

   ```text
   P(Y_a=y,Z_a=z | X_v=x)=1/4(1+rho xyz).             (3.2)
   ```

4. The law is invariant under independent permutations of the three
   labels in each coordinate and under permutations of directions.
5. Restriction to a coordinate slice sends `nu_(N+1)^rho` exactly to
   `nu_N^rho`.
6. For `p<1`, every finite law has full support, with density relative to
   fair product bounded below by `(1-p)^N`.

#### Proof

Fix an axis line in direction `a`.  Evaluation at the fixed labels in all
other tensor factors maps `K_A` onto `W` when `a in A` and onto `E` when
`a notin A`.  Thus, conditional on the selector, the line is uniform on
the parity-`s` coset in the first case and uniform on all eight sign triples
in the second.  Mixing with weights `p` and `1-p` gives

```text
p 2^(-2)1_(xyz=s)+(1-p)2^(-3)
 =2^(-3)(1+s p xyz),                                  (3.3)
```

which is (0.1).

Lemma 1.2 makes every two-cell marginal fair product conditional on `A`;
mixing preserves it.

For the star, every one-cell marginal is fair for every fixed `A`, so
conditioning on `X_v` does not change the iid selector law.  Apply
Corollary 2.2.  Independently mixing an active hard arm and a free arm gives
exactly (3.2), separately in every direction.  The selector independence
makes the arms iid.  The proof applies to every cell and every choice of
which of the three line coordinates is the center.

Both `E` and `W` are invariant under permutations of their three
coordinates.  The affine constant array is invariant as well, and the
selector vector is exchangeable.  This proves item 4.

For projectivity, restrict an `(N+1)`-array to a fixed value of its last
coordinate.  Evaluation at that value is onto from both `E` and `W` to
`F_2`.  Hence

```text
K_A -> K_(A intersection [N])                         (3.4)
```

is onto and sends Haar measure to Haar measure.  The constant affine shift
restricts to the same shift, and deleting the last iid selector leaves the
first `N` selectors unchanged.  This proves item 5.

Finally, the event `A=emptyset` has probability `(1-p)^N`; conditional on
it the whole array is fair product.  Its contribution alone gives the
claimed pointwise density lower bound.  QED.

### 3.1 Infinite star and empirical response

Embed `[3]^N` as the zero slice of `[3]^(N+1)`.  Projectivity and
Kolmogorov extension give a law on cells indexed by

```text
Gamma=direct_sum_(j>=1) Z/3Z.                         (3.5)
```

At each cell, the countably many arms are conditionally iid.  For
`P_a=Y_aZ_a`,

```text
E(P_a|X)=rho X,
1/N sum_(a<=N)P_a ->rho X       almost surely and in L2. (3.6)
```

Thus the R-235 empirical decoder is present with one fixed nonzero scalar
response.  It is not being simulated only at separate finite depths.

---

## 4. Fourier completion and why it stays positive

For a cell set `S`, write `chi_S=product_(v in S)X_v`.  Conditional Haar
measure gives

```text
E(chi_S|A)
 =(-1)^(b|S|) 1_(1_S in K_A^perp).                   (4.1)
```

The annihilator `K_A^perp` is the span of all axis-line incidence vectors
in the active directions.  Lemma 2.1 has the following useful consequence.

### Lemma 4.1 (forced bouquet moments)

Let `J subset [N]` be nonempty and let

```text
B(v,J)=triangle_(a in J)L(v,a).                       (4.2)
```

Then

```text
1_(B(v,J) in K_A^perp)=1_(J subset A).                (4.3)
```

Consequently

```text
E chi_(L(v,a))=rho,
E chi_(B(v,J))=rho^|J|.                               (4.4)
```

#### Proof

If every direction in `J` is active, each listed line parity is fixed and
their product is fixed, proving one implication in (4.3).  If some
`j in J` is free, Lemma 2.1 says the incident free-line parity can be
changed while all active incident-line parities are held fixed.  Thus the
character in (4.2) is nonconstant on `K_A` and does not belong to its
annihilator.

The probability of `J subset A` is `p^|J|`.  Moreover

```text
|B(v,J)| =2|J|+1_(|J| odd),                           (4.5)
```

so its parity is that of `|J|`.  The affine sign in (4.1) is therefore
`s^|J|`, giving `(sp)^|J|=rho^|J|`.  The line case is the same calculation
with `|J|=1`.  QED.

These are exactly the nonzero moments prescribed in R-234 on every star.
The difference is that (4.1) also fills many moments which R-234 declared
zero.  The simplest is decisive.  If `L_0,L_1` are two parallel lines in
the same direction, then

```text
E[chi_(L_0)chi_(L_1)]=p.                              (4.6)
```

The product is one when that direction is active and is a nontrivial Haar
character, hence has mean zero, when the direction is free.  Formula (4.6)
is the positive Fourier mass which later exposes the missing slab law.

The model may be viewed as a zero-temperature DLR/Haar mixture over an iid
direction environment.  For `p<1` its finite-volume visible law is still
strictly positive because the empty environment contributes fair product.
The infinite law can have a nontrivial selector tail; finite full support
does not remove that tail.

---

## 5. Hamming translations, mediality, and scalar labels

The finite law is invariant under coordinatewise cyclic translations, so
the projective limit is stationary under `Gamma` in (3.5).  Every finite
sum grid is one actual array.  Hence, in every coordinate plane,

```text
product_(three rows) row-syndrome
 =product_(all nine cells)
 =product_(three columns) column-syndrome,             (5.1)
```

and all higher contraction/medial identities follow by iterating this
pointwise equality.

There is also a literal integer partial-translation audit.  Choose a base
`B>=5` and set

```text
a_j=B^(2j),       b_j=B^(2j+1),
tau(v)=sum_j [1_(v_j=1)a_j+1_(v_j=2)b_j].             (5.2)
```

Every finite relation among the `a_j,b_j` with coefficients in
`{-2,-1,0,1,2}` is trivial: the largest base-`B` digit dominates twice the
sum of all preceding digits.  If two finite cell sets in `tau(Gamma)` are
integer translates, equality of all pairwise differences therefore gives,
coordinate by coordinate, an injective partial permutation of the three
labels.  Extending those partial permutations and using Hamming invariance
shows that the two Walsh moments agree.

Thus every finite restriction is translation-consistent under the
superlacunary additive labeling, with no smallness condition on `rho`.
This statement is not a claim that the entire `Gamma` field is the
restriction of one stationary `Z`-process.  A `Z`-extension at each fixed
finite depth follows from R-188 only after taking `rho` small relative to
that finite labeled window; its inverse-function neighborhoods are not
uniform in depth.

---

## 6. The exact missing dynamic identity

Take two coordinate directions `a!=c` in `nu_N^rho`.  Fix all other
coordinates and let `L_0,L_1` be the two parallel `a`-lines lying in the
complete `c`-slabs with labels zero and one.  Put

```text
R_i=chi_(L_i).                                        (6.1)
```

Each `R_i` has mean `rho`.  Conditional on the direction selector:

* if `a` is active, both line syndromes equal `s`, so `R_0R_1=1`;
* if `a` is free, `R_0R_1` is a nontrivial Haar character and has mean
  zero.

For the second assertion, write the two line-sum functionals as the tensor
product of the nonzero sum functional on the free factor `E_a` and two
distinct evaluation functionals on the remaining tensor factors.  Those
evaluation functionals are independent, so their sum is nonzero on
`K_A`.

It follows that

```text
E(R_0R_1)=p=|rho|.                                    (6.2)
```

If the two complete `c`-slabs had product law, then `R_0` and `R_1` would
be independent and

```text
E(R_0R_1)=ER_0 ER_1=rho^2=p^2.                        (6.3)
```

Equations (6.2)--(6.3) agree only at `p=0,1`.  Therefore the first R-109
clause missed by the construction is an exact, finite, two-slab identity.
The reason is equally exact: the latent variable is attached to a whole
direction and is reused by all parallel lines.  Different arms at one cell
use different iid direction variables and are fresh; parallel copies use
the same variable and are not fresh.

This is not yet endpoint rigidity for the complete R-109/R-151 package.
It only excludes this positive completion once proper slabs are imposed.
R-109's tensor code gives the complementary all-depth construction:
proper slabs are products, but two crossing arm syndromes have moment
`|rho|^(4/3)` for three-cell lines, not the `rho^2` forced by the binary
conditional-iid star.  R-220 passes the full-state star and slab laws by
exposing a hard coordinate; after projecting to a soft binary observable,
conditioning on that observable loses the star factorization.  R-221 is an
all-depth Markov/channel stress on external rooted-tree coordinates, not a
Hamming cell-grid recursion.

---

## 7. Why the star and proper slabs do not contradict at depth two

Let a base proper-product joining be disintegrated over one role, and let

```text
K psi(x)=int psi(y,z) kappa_x(dy,dz)=g(x).             (7.1)
```

In a `3 by 3` square satisfying the R-235 star, at the cell `(0,0)` one
has

```text
E[psi(X_01,X_02) psi(X_10,X_20)]=||g||_2^2.           (7.2)
```

Suppose `psi=f tensor h` is centered in both remote roles.  Relative to
the decomposition into horizontal complete row slabs, the first factor in
(7.2) is a function of row zero, while the second factor uses one cell from
row one and one from row two.  Their product is centered in **all three**
complete slabs.  Pairwise independence of the three rows says nothing
about this pure top tensor.

For the binary witness `psi(y,z)=yz`,

```text
g(x)=rho x,
||g||_2^2=rho^2.                                      (7.3)
```

The full-support R-228 square realizes (7.2)--(7.3) and simultaneously
makes every pair of parallel complete rows, and every pair of parallel
complete columns, independent.  Thus there can be no lemma of the form

```text
conditional-iid crossing star + proper slab pairs
        implies ||K psi||_2=0.                        (7.4)
```

The extra assertion in R-109 is

```text
eta_2=lim_m (Id,S_1^(p_1(m)),S_1^(p_2(m)))_*eta_1    (7.5)
```

along the same marked row, with the prescribed nesting at higher levels.
R-228 is a law on one square and neither satisfies nor violates (7.5)
until a transformation, a row, and graph convergence are supplied.  What
it does not provide is that provenance.  Replacing the crossing statistic
in (7.2) by a product of functions on two parallel slabs is exactly the
anchor-moving/limit-exchange step rejected in R-234 and R-235.

### 7.1 Interlevel empirical decoders do not repair the gap

The R-151 dynamic identity gives, for the literal outer zero-face embedding,

```text
C_d J_d=J_d^(tensor 2)C_(d-1),
C_d^*J_d^(tensor 2)=J_d C_(d-1)^*.                    (7.6)
```

It transports a fixed old-face response into the old tensor block.  It
does not say that the growing empirical star decoder belongs to that
block, nor that its new-arm witness is fixed as the depth changes.

Already for (0.1), with `psi(y,z)=yz`,

```text
K psi=rho x,
C_0(K psi)=rho^2(yz).                                 (7.7)
```

Softness attenuates the old response; it does not create a norm equality
forcing it to vanish.  The new axis at each depth supplies a new tensor
witness.  Under (7.6) these witnesses occupy different martingale layers,
exactly the orthogonal direct-sum phenomenon audited in R-151.  Bessel's
inequality controls their pairing with one fixed witness but does not sum
their channel energies.

At the physical level, choose the number of arms first and realize its
empirical decoder by a finite set of separated powers, as in R-235.  Then
one may apply (7.5) to that fixed finite observable.  Sending the number of
arms to infinity afterwards replaces it by the central function `g`, but
the resulting three-slab top correlation is a legitimate correlation of
`g` under the base joining.  Proper pair marginals do not kill it.  Choosing
the graph scale simultaneously with the decoder size would be a new
diagonal assertion, not (7.5).

---

## 8. Quantitative audit of the R-234 positivity radius

Let `D_(N,rho)` be the sparse Fourier density in R-234, Theorem 6.2.  Put

```text
L_N=N3^(N-1),       p=|rho|.                          (8.1)
```

Global sign flip sends `D_(N,-p)` to `D_(N,p)`, because a line has odd
size and a `k`-boundary has cardinality congruent to `k mod 2`.  Hence the
strict-positivity radius is two-sided.

Define

```text
delta_N^(234)=sup{d>0:
 D_(N,rho)(x)>0 for every x and every |rho|<d}.        (8.2)
```

### Proposition 8.1 (matching root bounds)

Let `beta_N` be the positive solution of

```text
L_N p+3^N[(1+p)^N-1-Np]=1,                            (8.3)
```

and let `alpha_N` be the smallest positive zero of

```text
1+3^N[(1-p)^N-1+(2/3)Np]=0.                           (8.4)
```

Then

```text
beta_N <=delta_N^(234)<=alpha_N,                      (8.5)
```

and, as `N->infinity`,

```text
beta_N
 =1/L_N [1-(9/2)(1-1/N)3^(-N)+O(3^(-2N))],           (8.6)

alpha_N
 =1/L_N [1+(9/2)(1-1/N)3^(-N)+O(3^(-2N))].           (8.7)
```

In particular (0.3) holds.

#### Proof

R-234 counts `L_N` line characters and
`3^N binom(N,k)` distinct `k`-boundaries.  Therefore

```text
sum_(S nonempty)|m(S)|
 =L_Np+3^N sum_(k=2)^N binom(N,k)p^k
 =L_Np+3^N[(1+p)^N-1-Np].                            (8.8)
```

If (8.8) is less than one, the density is pointwise positive.  The
left side is strictly increasing, proving the lower bound in (8.5).

For the upper bound, take every cell equal to `-sgn(rho)`.  Every line
term then equals `-p`; the product of the `k` incident line characters is
`(-1)^k`, so every `k`-boundary term equals `(-p)^k`.  At this one
configuration,

```text
D_(N,rho)
 =1-L_Np+3^N sum_(k=2)^N binom(N,k)(-p)^k
 =1+3^N[(1-p)^N-1+(2/3)Np].                          (8.9)
```

At the first positive zero strict positivity fails, proving the upper
bound.

Finally put `p=(1+epsilon)/L_N` in (8.9).  Its expansion is

```text
-epsilon
 +(3^N binom(N,2)/L_N^2)(1+epsilon)^2
 +O(3^N N^3/L_N^3),                                  (8.10)
```

where

```text
3^N binom(N,2)/L_N^2
 =(9/2)(1-1/N)3^(-N),
3^N N^3/L_N^3=O(3^(-2N)).                             (8.11)
```

Solving gives (8.7).  Replacing `(1-p)^N` by `(1+p)^N` in the absolute
sum (8.8) changes the sign of the first correction and gives (8.6).  QED.

The all-adverse configuration is not claimed to minimize the density for
every `p`; it is enough to determine the radius about the Bernoulli point
to relative error `O(3^(-N))`.  For `N=2`, a direct calculation gives the
strict radius `1/3`.  For example, the array

```text
- - -
- - -
- + +                                                    (8.12)
```

has density `(1+p)(1-3p)` in the adverse sign orientation.

### 8.1 Signed projective consistency

Although positivity is not uniform, the R-234 moment prescriptions are
projectively consistent as signed tables.  On restricting an
`(N+1)`-box to a fixed last-coordinate face, the only listed lines which
remain are the old-direction lines in that face.  A listed boundary
remains in the face exactly when its center lies there and its direction
set avoids the deleted coordinate; it is then the identical `N`-dimensional
boundary.  All other characters integrate to zero.  Thus the marginal
signed density is `D_(N,rho)`.

This observation makes the diagnosis precise.  The obstruction is not a
failure of the prescribed star moments to restrict coherently.  It is the
failure of the **zero completion** of all other moments to stay positive.
Section 4 gives a positive completion for all depths and every fixed soft
`rho`.

---

## 9. Audit of R-234 Theorem 6.2 and Corollary 7.2

### 9.1 Theorem 6.2

The theorem is correct.

1. Lemma 6.1 correctly makes every boundary with at least two directions
   unique.  Such a boundary lies in the radius-one ball of its center, and
   two represented directions identify the unique intersection center.
2. The count `N3^(N-1)` for lines and
   `3^N binom(N,k)` for `k`-boundaries is correct.
3. The absolute Fourier bound is exactly (8.8), so it gives strict
   positivity for a nonzero interval.
4. Restriction to one star retains only the incident lines and the
   boundaries marked at its center.  Its marginal density is

   ```text
   product_(a=1)^N(1+rho chi_(L(v,a))),               (9.1)
   ```

   and conditioning on the common cell gives the claimed iid kernels.
5. The moment collection is invariant under `S_3^N semidirect S_N`.

The theorem's limitation should now be read quantitatively: its displayed
proof gives a radius of order `1/(N3^(N-1))`, and Proposition 8.1 shows
that this order is sharp for that particular density.  It is not a
necessary bound for a positive law with the same star marginals.

### 9.2 Lemma 7.1 and Corollary 7.2

These statements are also correct, subject to their stated shrinking of
the parameter.

The superlacunary hypothesis must apply jointly to all `2N` integers
`a_j,b_j`: every relation with coefficients in `{-2,-1,0,1,2}` must be
trivial.  Under that hypothesis, equality of translated differences
separates every coordinate digit.  On the labels which occur in the
translated cell set, the translation is a partial permutation in each
coordinate, extendible to an element of `S_3^N`.  Hamming invariance then
gives every required translated Walsh equality.

R-188 applies because, for fixed `N` and fixed labels, `D_(N,rho)` tends
uniformly to fair product as `rho->0`.  Its inverse-function neighborhood
adds a second smallness condition beyond Theorem 6.2.  The resulting
binary finite-range Gibbs process is a finite-step Markov process, or a
finite-state Markov shift after block recoding, and is mixing because its
transfer matrix is primitive.

Nothing in this argument is uniform in `N` or in the interaction range.
The system, observable, Markov memory, labels, Gibbs parameters, and
allowed interval can all change with `N`.  Corollary 7.2 is therefore an
exact finite-window realization and not a common all-depth stationary
`Z`-model.

---

## 10. What remains open

The investigations separate four levels which must not be merged.

```text
finite/infinite bouquets:
    solved softly by Theorem 3.1;

all static medial and Hamming translation identities:
    solved softly by the same model;

proper complete slabs + R-151 face channels at every depth:
    not supplied by Theorem 3.1;

same fixed Z-system + same marked row dynamic recursion:
    strictly stronger than every preceding item.                     (10.1)
```

R-228 shows that the first and the proper-slab condition are compatible at
depth two.  R-187 supplies arbitrarily deep finite soft channel/slab
packages after shrinking its parameter, but does not establish a uniform
radius and does not include an arbitrarily large mutual-star theorem for
free.  R-109 supplies a fixed-soft all-depth slab/medial model but misses
the star.  The selector-Haar model supplies the star but misses the slabs.
No comparison of their two positivity radii proves that the R-187 radii
tend to zero.

Even a hypothetical static projective tower satisfying the first three
lines of (10.1) would still not satisfy the dynamic identity (7.5) merely
by compactness.  That identity remembers a single torsion-free cyclic
generator, one marked separated integer row, the order of all nested
limits, and the constant diagonal copy of the original probability
algebra.  The `Gamma` action of Section 5 uses independent order-three
directions and has none of that cyclic provenance.

Accordingly the exact reopen condition is either:

1. prove a uniform obstruction for the combined star, proper-slab, and
   R-151 finite moment systems, not merely for the sparse R-234 density; or
2. prove from the same-row graph recursion an interlevel identity which
   identifies a positive fraction of the moving empirical-arm witnesses
   with one fixed tensor witness, without exchanging two graph limits.

The currently known reduction identities give orthogonal moving layers,
not that identification.  Endpoint rigidity for the full conjunction
(0.4) remains an origin-sensitive problem.
