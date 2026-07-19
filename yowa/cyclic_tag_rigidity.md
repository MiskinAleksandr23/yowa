# R-129: same-scale symmetric cubes, diameter overlaps, and cyclic words

## 0. Scope and outcome

Let `r>=3` be a least failed order.  Normalize a bad row to

```text
p(m)=(p_0(m),...,p_(r-1)(m)),       p_0(m)=0,
delta_m=min_(i!=j)|p_i(m)-p_j(m)| -> infinity,          (0.1)
```

and pass to a subsequence on which

```text
lambda_m=Law_mu((T^(p_i(m))x)_i) -> lambda,             (0.2)
```

where every proper marginal of `lambda` is product.  This note keeps three
pieces of information which are lost if the marked powers are replaced by
independent axes of an abstract group action.

1. For every fixed local shift `a`, the joint law of a row and its translate
   by `a` converges to the coordinatewise `(Id,T^a)`-graph lift of `lambda`.
   If instead the shift is the diameter of the moving row, the two rows meet
   in exactly one state and all their other sites are separated.  This is a
   legitimate same-index cluster, not an exchanged limit.
2. At one common scale, the sum arrays

   ```text
   T^(p_(i_1)(m)+...+p_(i_d)(m))x                       (0.3)
   ```

   are pointwise symmetric in the `d` axes, every axis line has law
   `lambda_m`, and the zero face is literally the preceding cube.  Thus a
   coherent symmetric common-scale cluster tower exists.
3. The marked automorphisms are powers of one generator and obey the exact
   cross-scale word identity

   ```text
   (T^(p_i(m)))^(p_j(l))=(T^(p_j(l)))^(p_i(m)).          (0.4)
   ```

   These coefficients move with the two scales.  The identity does not
   become a fixed measurable identity of an ordered weak-limit cube.

The first two conclusions exclude the R-104 tensor filling
`W^(tensor d)` when it is used verbatim: that filling is not supported on
transpose-symmetric arrays, and a cyclic tensor-code line translated by an
internal line difference coincides with the whole line rather than meeting
it in one endpoint.  This is a real distinction, but not an order
reduction.  Explicit full-support noisy-parity completions exist for both
new finite geometries and retain all `<r`-cell product laws.

There is also a precise fork.  The common-scale tower has symmetry but its
source law moves with `m`.  The ordered R-109 tower has a fixed source and
the dynamic off-diagonal cluster identity, but no axis-permutation or
same-scale identity.  Combining the two requires a diagonal-versus-iterated
limit theorem.  The scalar kernel `1_(m=l)` shows that such a theorem is not
formal.  Cyclic commensurability gives only unbounded, self-dependent words
and does not repair this limit passage.

All statements below are for arbitrary signed original times.  Ordering is
used only after a finite-permutation subsequence and only to define the
diameter.

---

## 1. Fixed translated windows

For `a in Z`, let

```text
I_a:X -> X^2,              I_a(x)=(x,T^a x),
J_a=(I_a^(times r))_*lambda.                              (1.1)
```

### Lemma 1.1 (fixed-shift graph lift)

For every fixed integer `a`,

```text
Law_mu((T^(p_i(m))x,T^(p_i(m)+a)x)_i) -> J_a.           (1.2)
```

Every proper family of role-pairs under `J_a` is the corresponding product
of the twofold graph joining `(Id,T^a)_*mu`.

#### Proof

It is enough to test a paired rectangle.  Its probability is

```text
int product_i 1_(A_i)(T^(p_i(m))x)
              1_(B_i)(T^(p_i(m)+a)x) dmu(x)
=int product_i 1_(A_i intersect T^(-a)B_i)
                    (T^(p_i(m))x) dmu(x).              (1.3)
```

The sets in the last line are fixed while `m->infinity`, so (0.2) gives
exactly `J_a` on paired rectangles.  A monotone-class argument gives the
joint law.  Projection to a proper role set and the proper-product
marginal of `lambda` prove the last assertion.  QED.

This simple formula is the full process constraint hidden by a one-time
noisy-XOR table.  It is nevertheless compatible with a process-valued
noisy-XOR joining: take iid copies in ordinary time and use the diagonal
Bernoulli shift.

### The two-parameter mixing ledger

Let

```text
R_m(x)=(T^(p_i(m))x)_i,
K_(m,a)=Law_mu(R_m(x),R_m(T^a x)).                     (1.4)
```

For each fixed `m`, `R_m` is one fixed measurable factor map of the mixing
system, and therefore

```text
K_(m,a) -> lambda_m tensor lambda_m       as |a|->infinity. (1.5)
```

Consequently

```text
lim_(m->infinity) lim_(|a|->infinity) K_(m,a)
 =lambda tensor lambda.                                (1.6)
```

In the other order, Lemma 1.1 gives

```text
lim_(m->infinity) K_(m,a)=J_a                         (1.7)
```

for every fixed `a`.  There is no assertion that `J_a->lambda^2`; the
diagonal system `(X^r,lambda,T^(times r))` can have a nontrivial invariant
factor.  More importantly, neither iterated limit controls a shift
`a=a_m` selected from the same row.

---

## 2. The exact diameter-overlap cluster

After a finite-permutation subsequence, order the row at every stage:

```text
q_0(m)<q_1(m)<...<q_(r-1)(m),                           (2.1)
```

where `(q_i)` is a fixed permutation of `(p_i)`.  Put

```text
D_m=q_(r-1)(m)-q_0(m).                                 (2.2)
```

### Lemma 2.1 (one-point overlap and separation)

Let

```text
E_m={q_i(m):0<=i<r},       F_m=E_m+D_m.                (2.3)
```

Then

```text
E_m intersect F_m={q_(r-1)(m)},                        (2.4)
```

where `q_(r-1)=q_0+D_m`, and every two distinct points of
`E_m union F_m` are at distance at least `delta_m`.

#### Proof

If `q_i+D_m=q_j`, then

```text
q_i+D_m >= q_0+D_m=q_(r-1) >=q_j.                     (2.5)
```

Equality throughout forces `i=0,j=r-1`, proving (2.4).  Separation inside
one edge is (0.1).  For a cross pair `q_i+D_m,q_j`, the only equality is the
one just found.  If `i>0`,

```text
q_i+D_m-q_j >=q_i+D_m-q_(r-1)=q_i-q_0>=delta_m.       (2.6)
```

If `i=0,j<r-1`, the distance is
`q_(r-1)-q_j>=delta_m`.  QED.

### Theorem 2.2 (diameter-overlap joining)

Every cluster point `kappa` of

```text
Law_mu((T^t x)_(t in E_m union F_m))                  (2.7)
```

has the following properties.

1. Its `E`-edge and `F`-edge marginals are both `lambda`, with the fixed
   role permutation used in (2.1).
2. The maximum role of the first edge and the minimum role of the second
   edge are literally the same coordinate.
3. Every family of fewer than `r` distinct cells has product law.

#### Proof

The first edge has law `lambda_m` up to the fixed role permutation.  The
second is its common translate by `D_m`, hence has exactly the same law at
every stage.  The shared coordinate is the finite-stage equality in (2.4)
and so remains one coordinate, rather than merely two equal-in-law
coordinates, in the cluster model.  Finally, by Lemma 2.1 every fixed
family of `k<r` distinct cells is pairwise separated.  Minimality of `r`
gives mixing of order `k`, hence its cluster marginal is `mu^k`.  QED.

This geometry is absent from the distinguished `C_r` lines of the
R-104 group model.  Translation of a coset of `C_r` by the difference of
two points of that coset returns the whole coset.  It therefore gives `r`
matched cells, whereas (2.4) gives exactly one.

The distinction is self-dependent: (1.5) is valid after `m` is fixed and
`a->infinity`, while Theorem 2.2 uses `a=D_m`.  Uniformizing (1.5) over
this moving factor map `R_m` would already eliminate the diameter cluster,
but qualitative mixing supplies no such estimate.

---

## 3. Common-scale symmetric sum cubes

For `d>=1`, define the same-index cube map

```text
C_m^(d)(x)_(i_1,...,i_d)
 =T^(p_(i_1)(m)+...+p_(i_d)(m))x,       i_a in [r],    (3.1)
```

and let `zeta_(d,m)=(C_m^(d))_*mu`.

### Theorem 3.1 (symmetric common-scale tower)

After one subsequence, `zeta_(d,m)->zeta_d` for every finite `d`, and the
limits can be chosen so that:

1. every axis line of `zeta_d` has law `lambda`;
2. for every permutation `sigma in S_d`,

   ```text
   z_(i_1,...,i_d)=z_(i_(sigma(1)),...,i_(sigma(d)))  (3.2)
   ```

   almost surely, not merely in distribution;
3. projection to any zero face `i_a=0` gives `zeta_(d-1)`;
4. if a fixed set of fewer than `r` distinct sum-times in (3.1) is
   pairwise separated along the subsequence, its marginal is product.

#### Proof

Choose a Polish model for `X`.  All coordinate marginals of every
`zeta_(d,m)` are `mu`, so tightness gives a cluster point for each fixed
`d`; a countable diagonal extraction gives all depths simultaneously.

Fix every index except `i_a`.  The corresponding line is

```text
(T^(c_m+p_i(m))x)_i                                  (3.3)
```

for one common integer `c_m`.  Invariance of `mu` makes its law exactly
`lambda_m`.  This proves item 1.  Integer addition is commutative, so (3.2)
holds pointwise at every stage and its closed equality support persists in
the limit.  Since `p_0(m)=0`, a zero face is literally `C_m^(d-1)`, proving
item 3.  Item 4 is precisely lower-order mixing.  QED.

At depth two the actual array is thus a symmetric matrix

```text
Z_ij=T^(p_i(m)+p_j(m))x=Z_ji                         (3.4)
```

with `lambda` on every row.  The R-104 Haar tensor code
`W tensor W` is not supported on (3.4).  For example, with
`w=e_0+e_1` and `v=e_0+e_2` in the even code `W`, the tensor `w tensor v`
has unequal `(0,1)` and `(1,0)` entries.  The independent cell noise in
that construction also fails pointwise symmetry.  Thus the common-scale
constraint genuinely removes that particular static filling.

It does not give the iid open core of the ordered sum grid.  Distinct sums
in (3.1) can satisfy bounded additive relations, and even when they are all
separated there are far more than `r-1` of them.  Lower-order mixing cannot
evaluate the whole core.

---

## 4. Explicit noisy-parity completions of the new geometries

The following elementary code lemma is useful for both tests.

### Lemma 4.1 (softening a high-boundary parity hypergraph)

Let `H` be a finite `r`-uniform hypergraph on a vertex set `V`.  Suppose
every nonempty symmetric difference of its edge sets has at least `r`
vertices.  Let `K` be Haar-uniform on the binary code

```text
product_(v in e) K_v=1             for every e in H.  (4.1)
```

Let `(Z_v)` be independent signs, independent of `K`, with nonzero means
`theta_v` of modulus strictly below one, and put `X_v=K_v Z_v`.  Then:

1. every set of fewer than `r` distinct cells is iid fair;
2. the top moment on an edge `e` is `product_(v in e)theta_v`;
3. if this product is one common `rho` for all edges, every edge has the
   full-support noisy-parity law

   ```text
   2^(-r)(1+rho product_(v in e)x_v).                 (4.2)
   ```

#### Proof

The Fourier transform of Haar measure on the code is one precisely on the
dual code generated by the edge characters and zero elsewhere.  By the
boundary hypothesis that dual has no nonzero word of weight `<r`.  Thus
all nonempty Fourier coefficients on fewer than `r` cells vanish.  On an
edge the only surviving restricted characters are the empty character and
the full edge character, whose coefficient after multiplication by the
independent noises is `product theta_v`.  Since every `|theta_v|<1`, the
noise convolution gives full support.  QED.

### 4.1 The one-point-overlap adversary

Take two `r`-edges meeting in one vertex.  The three nonzero dual words have
weights

```text
r, r, 2r-2,                                             (4.3)
```

so Lemma 4.1 applies.  For any `-1<rho<1`, choose one private cell in each
edge with mean

```text
sign(rho)|rho|/b^(r-1)                                  (4.4)
```

and every other cell with mean `b`, where
`|rho|^(1/(r-1))<b<1`; for positive `rho` use the positive sign.  Both edge
products are `rho`.  This gives a full-support law having noisy parity
`rho` on the two rows, their one shared cell, and product law on every
`<r`-cell set.  It passes every conclusion of Theorem 2.2.

### 4.2 A symmetric noisy-XOR square

Let the cells be the unordered pairs

```text
V={{i,j}:0<=i<=j<r}.                                   (4.5)
```

Choose independent fair signs `E_ij=E_ji` for `i<j`, and define

```text
K_ij=E_ij                    (i<j),
K_ii=product_(j!=i)E_ij.                               (4.6)
```

Then `K` is a symmetric matrix and every row has parity `+1`.  It is Haar
on the code cut out by the `r` row-star parity equations, because the
off-diagonal entries are free and the diagonal entries are uniquely
determined.

For a set `A` of `k` row stars, their symmetric difference contains the
`k` diagonal cells in `A` and the `k(r-k)` cut edges between `A` and its
complement.  Its weight is

```text
k(r-k+1)>=r                (1<=k<=r).                  (4.7)
```

Thus the dual distance is exactly `r`.  Choose independent cell noises
with a common off-diagonal mean `b` and common diagonal mean

```text
a=rho/b^(r-1),              |rho|^(1/(r-1))<b<1,       (4.8)
```

where the sign of `a` is the sign of `rho`.  Put `X_ij=K_ij Z_ij`, using
one noise for the unordered cell so that `X_ij=X_ji`.  Lemma 4.1 gives:

```text
every row has noisy-parity parameter rho;
every set of fewer than r distinct cells is iid fair;
the matrix is pointwise symmetric;
the law has full support on all symmetric cell assignments. (4.9)
```

In particular, a soft noisy-XOR coefficient survives the exact new
same-scale constraint.  Taking iid copies of the whole matrix over
`t in Z` gives a process-valued version.  Every cell process is Bernoulli,
each row is the invariant process noisy-parity joining, and Lemma 1.1's
fixed local translates are modeled.  This lift is not a bad off-diagonal
cluster: its diagonal time system is Bernoulli and hence mixes at every
order.

The code lemma also explains where a possible cyclic proof would have to
enter.  A finite translated-window hypergraph with binary boundary at
least `r` admits the soft completion above.  A Laurent certificate in one
dimension eventually gives a combination with small boundary, but the
number of translated rows in that certificate can grow with `m`; ordinary
mixing gives no uniform comparison with its soft error.  This is the
R-120/R-122 certificate barrier in overlap language.

---

## 5. Exact cyclic word identities

Let `alpha` denote the automorphism of the probability algebra induced by
`T`, and put

```text
A_(i,m)=alpha^(p_i(m)).                                  (5.1)
```

Besides ordinary commutativity, one generator gives, for every two stages
`m,l` and roles `i,j`, the exact identity

```text
A_(i,m)^(p_j(l))
 =alpha^(p_i(m)p_j(l))
 =A_(j,l)^(p_i(m)).                                     (5.2)
```

Equivalently, for two roles at one stage and
`d_m=gcd(p_i(m),p_j(m))`,

```text
A_(i,m)^(p_j(m)/d_m)=A_(j,m)^(p_i(m)/d_m).             (5.3)
```

All signs are legitimate because `T` is invertible.  Cross-scale
determinants give the further exact word

```text
A_(i,m)^(p_j(l)) A_(j,m)^(-p_i(l))
 =alpha^(p_i(m)p_j(l)-p_j(m)p_i(l)).                   (5.4)
```

On `l=m` this is the identity.  The determinant exponents satisfy all
ordinary Pluecker relations.  These equations fail for freely chosen
independent tensor-code axes unless the relevant congruences happen to
collapse them.  They are therefore genuine cyclic-origin data.

They do not survive as a bounded word of the cluster action.  After the
standard simultaneous linear-form thinning, every fixed integer
coefficient word is either eventually constant or escapes.  A
superlacunary remote row, for example `p_0(m)=0` and
`p_i(m)=B_m^i` for `1<=i<r`, has no nonzero relation in any fixed
coefficient box, whereas (5.3) still holds with coefficients of size
comparable to powers of `B_m`.  Passing (5.2) to a joining limit would
test observables translated by these same moving coefficients.  The
convergence (0.2) controls only fixed tests.

For fixed `l`, the coefficient `p_j(l)` is harmless while `m->infinity`.
After that limit, sending `l->infinity` again makes the test move.  Taking
the reverse order has the same problem in the other coordinate.  Taking
`l=m` retains the exact cancellation but is precisely the unlicensed
diagonal of the two weak limits.  Thus (5.2)--(5.4) add no proved identity
to either `lambda` or the ordered R-109 cube beyond the finite-stage graph
tag.

Finite cyclic trace/LFSR systems show concretely why bounded-diagram
reasoning is insufficient.

### Proposition 5.1 (exact cyclic noisy-XOR stages)

Fix `r>=3`, `0<rho<1`, and a separation target `M`.  For all sufficiently
large `d` there are one finite probability space, one invertible periodic
transformation `R`, one fixed fair sign observable `G`, and integers

```text
t_0=0,t_1,...,t_(r-1),       min_(i!=j)|t_i-t_j|>M,    (5.5)
```

such that the row `(G o R^(t_i))_i` has exactly the noisy-parity law of
parameter `rho`.  Every translated copy of the row has the same law, every
proper subrow is iid fair, all common-scale sum arrays use literal powers
of this one `R`, and (5.2)--(5.4) hold exactly.

#### Construction and proof

Let `K=F_(2^d)`, choose a primitive element `theta`, and put
`N=2^d-1`.  Choose linearly independent

```text
v_0,...,v_(r-2) in K,
v_(r-1)=v_0+...+v_(r-2).                               (5.6)
```

Every proper subfamily of the `r` vectors is linearly independent and their
full sum is zero.  Write `v_i=theta^(s_i)`.  The vectors in (5.6) can be
chosen so that the cyclic distances between all `s_i` exceed `M`.  Indeed,
for a uniformly chosen independent `(r-1)`-tuple, requiring
`v_i/v_j` or `v_(r-1)/v_i` to belong to the set
`{theta^k:|k|_N<=M}` imposes, for each of only `O_r(M)` choices, one
nontrivial linear equation and removes `O(2^(d(r-2)))` tuples out of
`asymp 2^(d(r-1))`.  For large `d` some tuple avoids all of them.  Subtract
`s_0` from all exponents and take integer representatives; cyclic distance
`>M` implies the ordinary separation in (5.5).

On uniform `A in K`, multiplication `A->theta A` is periodic of order `N`.
Let

```text
g(A)=(-1)^(Tr_(K/F_2)(A)).                              (5.7)
```

Then `g(theta^t A)` is the character indexed by `theta^t`.  Nondegeneracy
of the trace pairing and (5.6) show that every proper selected character
family is iid fair, while

```text
product_i g(theta^(s_i)A)=1                            (5.8)
```

pointwise.

To soften the relation, adjoin a cyclic noise word
`z in {+-1}^(Z/NZ)` with independent coordinates of mean
`b=rho^(1/r)`.  Give it the product law and let `R` multiply `A` by
`theta` and shift `z` by one coordinate.  With

```text
G(A,z)=g(A)z_0,                                        (5.9)
```

every proper selected family remains iid fair and the full product has
mean `b^r=rho`.  Fourier inversion gives exactly the noisy-parity law.
Translation multiplies all character indices in (5.6) by the same nonzero
field element, so (5.8) and the row law hold at every origin.  Since all
maps are powers of `R`, every finite sum-grid and cyclic
commensurability identity is literal at the finite stage.  QED.

The periods, spaces, and selected observables in Proposition 5.1 vary with
`d`; every `R` is periodic and hence nonmixing.  The proposition is an
exact cyclic finite-stage audit, not a counterexample for one fixed mixing
automorphism.  It shows that a proof must use constant-system provenance or
an infinite-scale estimate, not merely any prescribed finite collection of
one-generator word diagrams.

---

## 6. The symmetry--dynamic fork

Let

```text
Gamma_m^(d-1)(z)=(S_(d-1)^(p_i(m))z)_i,               (6.1)
```

where `S_(d-1)` is the diagonal action on the depth-`d-1` cube.  At finite
stage the common-scale laws obey

```text
zeta_(d,m)=(Gamma_m^(d-1))_* zeta_(d-1,m).             (6.2)
```

Both the map and its source depend on `m`.  Weak convergence of
`zeta_(d-1,m)` does not permit replacing the right side by
`(Gamma_m^(d-1))_*zeta_(d-1)`, because the pulled-back test moves with
`m`.  Consequently Theorem 3.1 does **not** say that `zeta_d` is an
off-diagonal cluster of the fixed system `(Omega_(d-1),zeta_(d-1),S_(d-1))`.

R-109 obtains exactly that dynamic assertion by taking ordered scales:

```text
eta_d=cluster_m (Gamma_m^(d-1))_*eta_(d-1).            (6.3)
```

It freezes `eta_(d-1)` before the outer scale moves.  In return, the
ordered construction does not identify permutations of the scale axes and
does not equal the common-scale law.

### 6.1 Fixed codings versus moving face graphs

There is a useful sharp distinction here.  If `A subset Z` is finite and
fixed and `psi:X^A->Y` is one fixed measurable coding, then applying `psi`
coordinatewise to (0.2) is legitimate: on cylinder rectangles it merely
replaces each role test by one fixed measurable function of that role.
Lemma 1.1 is exactly this statement for the fixed window `{0,a}`.  The same
is true for one fixed bounded function on `Omega_d` before the outer limit
in (6.3).

By contrast, the remote face at finite outer scale is the graph

```text
z_i=S_(d-1)^(p_i(m))z_0.                               (6.4)
```

The coding in (6.4) moves with `m`.  In the R-109 ordered limit every fixed
face projection

```text
pi_i:Omega_d->Omega_(d-1),       pi_i((z_j)_j)=z_i     (6.5)
```

is indeed a factor map onto `(Omega_(d-1),eta_(d-1))`.  What is lost is a
factor map **from the zero face to the remote face**.  Already at the first
level, the joint law of any two distinct cells is

```text
(pi_i,pi_j)_*eta_1=mu tensor mu,                       (6.6)
```

because two roles form a proper family and `r>=3`.  In a nontrivial mixing
system (6.6) cannot be supported on the graph of a measurable self-map.
Thus the original finite graph powers have already dissolved at level one.
At higher levels a pair of newest outer faces is itself only a weak cluster
of moving graph maps of `S_(d-1)`; the proper-slab theorem applies in its
distinguished nested direction and does not identify this pair as either a
product or a graph.  In particular it supplies no fixed remote-face map
before the next outer limit.

At the following level one might try to use the fixed projections (6.5) to
define a self-map of the inverse zero-face chain.  Coherence would require

```text
pi_0 pi_i = pi_i pi_0,                                  (6.7)
```

which selects respectively the cells `(i,0)` and `(0,i)` of two ordered
outer scales.  The common-scale cube has equality of these cells by (3.2),
but the ordered cube has only equality of their marginal laws.  Equation
(6.7) is exactly the exchange of the two outer limits.  Hence neither a
fixed finite-window coding nor the fixed coordinate projections smuggle a
remote translation into the recursive limit.

For a bounded scalar test of a two-scale grid, write the resulting kernel
as `c(m,l)`.  Common-source addition can make it symmetric,
`c(m,l)=c(l,m)`, but even symmetry and existence of both iterated limits do
not determine the diagonal.  The bounded symmetric kernel

```text
c(m,l)=1_(m=l)                                         (6.8)
```

has both iterated limits zero and diagonal limit one.  In the present
problem the diameter overlap (Section 2), the same-scale symmetry
(Section 3), and the cyclic cancellation (5.4) all live on such
self-dependent diagonals.

Therefore one may use either:

```text
ordered limits: fixed source + dynamic off-diagonal origin + proper slabs;
same-scale limits: axis symmetry + exact overlaps + zero-face recursion,
```

but combining the displayed advantages requires a new uniform or
diagonal-selection theorem.  The explicit noisy-parity codes of Section 4
show that the same-scale identities alone leave the soft top coefficient
untouched; the R-104/R-109 codes show the analogous fact for the static
ordered-slab identities.  No limit exchange has been justified here.

---

## 7. Quantifier and adversarial audit

1. A common time shift normalizes `p_0=0`; negative and interlaced original
   times remain allowed.  Ordering in Section 2 is obtained from one of
   finitely many role permutations.
2. Lemma 1.1 uses only a fixed `a`.  The diameter `D_m` is never inserted
   into that lemma or into a mixing threshold.
3. Theorem 2.2 uses ordinary clusters of literal finite graph rows.  It
   does not claim convergence outside the given subsequence and does not
   remove the one forced collision.
4. Theorem 3.1 treats every finite depth, but supplies no product statement
   for a large common-scale face and no dynamic fixed-source identity.
5. The noisy-parity models are full-support static/process completions.
   They are not claimed to arise as off-diagonal limits of a mixing
   `Z`-automorphism.
6. Equations (5.2)--(5.4) are exact finite-stage identities.  No
   coefficient depending on `m` or `l` is silently treated as a fixed
   standard power after taking a limit.
7. The only route from the new identities to a contradiction would need
   either a uniform mixing estimate for the moving row factors, a
   diagonal-versus-iterated continuity theorem, or a bounded cyclic
   certificate with error controlled independently of the row.  None is a
   consequence of qualitative twofold mixing.

## 8. Strongest surviving lemma and exact gap

The strongest new origin-sensitive statement is the combination of
Theorems 2.2 and 3.1: a least-order bad row has a one-point diameter-overlap
cluster and a coherent tower of pointwise symmetric common-scale sum
cubes, all with the original joining on every complete row.  These
properties rule out the independent-direction tensor filling used
verbatim and retain more of the literal cyclic graph than the ordered grid
alone.

The exact surviving obstruction is the symmetry--dynamic fork (6.2)--(6.3).
The common-scale laws have moving bases; the dynamic ordered laws have
independently nested scales.  Passing the fixed-source cluster identity to
the symmetric diagonal, or passing the symmetric/diameter identities to
the ordered hierarchy, is an unproved moving-test limit passage.  The
explicit high-boundary noisy-XOR codes show that no purely finite marginal
argument closes this gap.
