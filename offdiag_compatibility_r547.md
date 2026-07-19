# R-547 — Interlaced off-diagonal grids, permutation transversals, and a reflected-response energy law

## 0. Scope and exact outcome

Let `T` be an invertible mixing probability-preserving transformation.  This
report keeps the provenance of a separated off-diagonal row while several
sum and difference configurations are extracted on one common subsequence.
The useful conclusions are the following.

1. At a least failed order `r`, a bad row may be divided by two, after a
   fixed parity correction, and inserted into four simultaneously retained
   objects:

   ```text
   ordered interlaced sum grid,     synchronized sum grid,
   its transposed interlacing,      synchronized difference grid.
   ```

   The ordered grid has every row and every column equal in law to the
   half-row cluster, every proper family of rows is a product family, and
   every permutation transversal is `mu^r`.  The synchronized grid has the
   same row and column laws, but its main diagonal is a fixed coordinate
   translate of the original nonproduct cluster.  These assertions hold for
   arbitrary signs of the original times.

2. For a potentially bad triple, the synchronized difference grid gives a
   genuine forward/reverse energy inequality.  If `rho` is a limiting
   coefficient of three centered unimodular functions in the forward
   orientation, and `h` is the weak response carried by the reflected two-arm
   product, then

   ```text
   |rho|^2+||h||_2^2 <= 1.                              (0.1)
   ```

   The finite version controls every fixed orthonormal family of reflected
   tests.  It uses twofold mixing only, through the two extreme vertices of
   the time triangle.  It is not an assumption that pairwise-independent
   joinings are product.

3. Hard XOR and full-support noisy parity pass all of the resulting *closed
   grid identities*.  Explicit finite arrays are given for the ordered sum
   grid, the synchronized sum grid, and the difference grid.  Their vertical
   iid extensions are invariant joinings of a mixing Bernoulli shift.
   They are not off-diagonal clusters of that Bernoulli shift, which is
   mixing of all orders.  Thus they test the identities without claiming a
   counterexample.

The new constraints do not by themselves give an induction from order `r-1`
to order `r`.  In the triple energy law the reflected response need not be
the original response.  At `r>=4`, the analogous row/column cancellation
leaves `2r-4` moving factors, outside the lower-order hypothesis.  The exact
remaining compatibility question is whether the ordered and synchronized
grids of one fixed `T` can be compared by a quantitative estimate not shared
by the parity arrays below.  No such comparison is asserted here.

---

## 1. Least-order normalization and the annihilation lemma

For an integer row `t=(t_0,...,t_(r-1))`, write

```text
Delta_t = (x |-> (T^(t_i)x)_(i<r))_*mu.                (1.1)
```

Assume that `r>=3` is a least failed order.  Thus `T` is mixing of every
order smaller than `r`, and there are separated rows `p(m)` such that, after
a common translation and passage to a subsequence,

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
Delta_(p(m)) -> lambda != mu^r.                        (1.2)
```

Every proper marginal of `lambda` is product.  Indeed, deleting at least one
coordinate leaves a separated row of length smaller than `r`, to which the
least-order hypothesis applies.  This includes all negative-time and mixed-
sign subrows; only absolute pairwise differences occur.

The following standard consequence is used repeatedly.

### Lemma 1.1 (directional annihilation of a proper-product joining)

Let `nu` be an `r`-fold self-joining invariant under the diagonal action of
`T`, and suppose that the marginal of `nu` on coordinates `1,...,r-1` is
`mu^(r-1)`.  Let

```text
c^(m)=(c_0^(m),...,c_(r-1)^(m)),
min_(i!=j)|c_i^(m)-c_j^(m)| -> infinity.               (1.3)
```

Then

```text
((T^(c_i^(m)))_(i<r))_*nu -> mu^r.                    (1.4)
```

#### Proof

Diagonal invariance permits subtraction of `c_0^(m)` from every exponent.
Disintegrating the product remote marginal defines a contraction

```text
V_nu:L2(mu^(r-1))->L2(mu),
V_nu F(x_0)=E_nu(F(x_1,...,x_(r-1))|x_0).             (1.5)
```

For bounded `f_i`, the correlation in (1.4), after normalization, is

```text
<conj(f_0),
 V_nu(tensor_(i=1)^(r-1) U^(c_i^(m)-c_0^(m))f_i)>.   (1.6)
```

On elementary tensor tests, the tensor in (1.6) converges weakly to the
tensor of the means: after expanding into constants and centered parts,
every nonconstant term contains a matrix coefficient of `U^n` with
`|n|->infinity`.  Mixing makes that coefficient zero.  Density and the
contraction property of `V_nu` finish the proof.  No rate of mixing is used.
`square`

Only one proper marginal was used in Lemma 1.1.  At a least failed order it
is available for every coordinate chosen as the root.

---

## 2. Division by two and a simultaneous interlaced extraction

Pass to a subsequence on which every residue `p_i(m) mod 2` is fixed.  Write

```text
p_i(m)=2q_i(m)+e_i,        e_i in {0,1}.              (2.1)
```

The rows `q(m)` remain pairwise separated.  After another subsequence let

```text
Delta_(q(m)) -> alpha.                                (2.2)
```

Every proper marginal of `alpha` is product.  Moreover

```text
Delta_(2q(m)) -> beta=((T^(-e_i))_(i<r))_*lambda.     (2.3)
```

The joining `beta` is nonproduct, since the coordinatewise fixed map in
(2.3) is an invertible product-measure-preserving map.

For two scale indices define the sum grid

```text
G_(m,n)=Law_mu( T^(q_i(m)+q_j(n))x : (i,j) in [r]^2 ). (2.4)
```

It has the exact shared-difference and parallelogram identities

```text
t_(ij)-t_(i'j)=q_i(m)-q_i'(m),
t_(ij)-t_(ij')=q_j(n)-q_j'(n),                         (2.5)

t_(ij)+t_(i'j')=t_(ij')+t_(i'j).                      (2.6)
```

If `tau` transposes the two grid axes, commutativity of the powers of `T`
gives

```text
tau_*G_(m,n)=G_(n,m)                                  (2.7)
```

at every finite pair of scales.

For a row vector `z=(z_i)_(i<r)`, put

```text
Phi_n(z)_(ij)=T^(q_j(n))z_i.                          (2.8)
```

For fixed `n`, (2.2) gives

```text
G_(m,n) -> (Phi_n)_*alpha       as m->infinity.        (2.9)
```

Choose a subsequence on which `(Phi_n)_*alpha` converges, and call its limit
`eta`.  A second diagonal choice supplies indices `m_k>n_k->infinity` such
that, simultaneously,

```text
G_(m_k,n_k) -> eta,
G_(n_k,m_k) -> tau_*eta.                              (2.10)
```

This is an ordinary diagonal selection on a countable determining algebra:
after `n_k` is fixed, (2.9) allows `m_k` to be chosen far enough out.  Thus
`eta` is not merely an abstract kernel composition; it is a limit of actual
finite arrays of powers of the same `T` satisfying (2.5)-(2.7).

At the same time, compactness permits retention of the synchronized grids
and difference grids

```text
G_(n_k,n_k) -> zeta,

D_(n_k)=Law_mu(T^(q_i(n_k)-q_j(n_k))x:(i,j)in[r]^2)
          -> delta.                                   (2.11)
```

All limits in (2.2), (2.3), (2.10), and (2.11) may therefore be placed on
one nested subsequence.  This is the promised simultaneous compatibility
diagram.  It does **not** exchange an ordered limit with a synchronized
one.

---

## 3. Exact laws in the ordered sum grid

### Theorem 3.1 (proper row products and product transversals)

The ordered grid `eta` constructed above has the following properties.

1. Every row has law `alpha`.
2. Every proper family `J` of rows has joint law `alpha^J`.
3. Every column has law `alpha`.
4. For every permutation `pi` of `[r]`, the transversal

   ```text
   (X_(i,pi(i)))_(i<r)                                (3.1)
   ```

   has law `mu^r`.
5. `eta` is invariant under applying `T` simultaneously to all `r^2`
   cells, and its reverse ordered limit is exactly `tau_*eta`.

#### Proof

For (1), under `(Phi_n)_*alpha` the `i`-th root has marginal `mu`; hence its
row has the finite graph law `Delta_(q(n))`, which tends to `alpha`.

If `J` is proper, the root marginal `alpha_J` equals `mu^J`.  The maps in
(2.8) act separately on these independent roots, so the `J` rows have law

```text
Delta_(q(n))^J -> alpha^J.                            (3.2)
```

This proves (2).  For fixed `j`, a column of `(Phi_n)_*alpha` is obtained by
applying the same power `T^(q_j(n))` to every coordinate of `alpha`.
Diagonal invariance of `alpha` makes its law exactly `alpha`; this proves
(3).

The `pi`-transversal under `(Phi_n)_*alpha` has law

```text
((T^(q_(pi(i))(n)))_(i<r))_*alpha.                    (3.3)
```

The exponents in (3.3) are pairwise separated.  Lemma 1.1 applies and gives
`mu^r`, proving (4).  Diagonal invariance and the transpose statement follow
from (2.7)-(2.10).  `square`

The conclusion is stronger than saying that the row and column marginals
are pairwise independent.  It records all proper row slabs and every
permutation transversal.  It still does not force `eta=alpha^(tensor r)`.

It is useful to view `eta` by columns.  It is an `r`-fold off-diagonal
cluster, at times `q_j(n)`, of the diagonal system

```text
S=T^(times r) on (X^r,alpha).                         (3.4)
```

Nothing proved so far says that `S` is mixing with respect to the possibly
singular joining `alpha`.  In particular, proper *column* families are not
silently declared independent.

---

## 4. The synchronized and difference grids

### Proposition 4.1 (the diagonal/Fubini separation in one diagram)

The synchronized sum-grid limit `zeta` satisfies

```text
tau_*zeta=zeta,                                       (4.1)
every row and every column has law alpha,              (4.2)
diag_*zeta=beta!=mu^r.                                (4.3)
```

In contrast, the main diagonal of the ordered grid `eta` is `mu^r` by
Theorem 3.1.

#### Proof

Finite synchronized grids are symmetric.  A fixed row `i` of `G_(m,m)` is

```text
(T^(q_i(m)+q_j(m))x)_(j<r),                           (4.4)
```

which, after changing the base point by `T^(q_i(m))`, has law
`Delta_(q(m))`.  The same holds for columns.  The diagonal cells are at
times `2q_i(m)`, so (2.3) gives (4.3).  `square`

Thus the original nonproduct cluster, up to fixed coordinate shifts, is a
synchronized diagonal transversal of a half-row grid, whereas every
permutation transversal of the corresponding ordered grid is product.  The
unsupported assertion

```text
diag_*zeta = diag_*eta                                (4.5)
```

is exactly a diagonal-versus-iterated limit interchange.  Finite
commutativity and the common subsequence construction prove all statements
around (4.5), but not (4.5).

### Proposition 4.2 (difference-grid coupling)

Let `alpha^-` be a subsequential limit of `Delta_(-q(m))`, retained on the
same subsequence.  The difference-grid limit `delta` has

```text
X_(00)=X_(11)=...=X_((r-1)(r-1))       almost surely, (4.6)

every column law = alpha,
every row law    = alpha^-.                            (4.7)
```

Indeed, every diagonal exponent is zero.  In a fixed column `j`, changing
the base point by `T^(-q_j(m))` gives the row `q(m)`; in a fixed row `i`,
changing the base point by `T^(q_i(m))` gives the row `-q(m)`.

The coupling (4.6)-(4.7) is peculiar to a same-scale difference table.  It
does not identify `alpha^-` with `alpha`.  Reflection of a set of three or
more time points is not in general obtained by translating and permuting
that set.

---

## 5. A genuine triple energy inequality from the difference table

This section no longer assumes a least failed order.  Let `T` be mixing and
let

```text
0<a_m<b_m,
a_m->infinity,
b_m-a_m->infinity.                                   (5.1)
```

Every separated triple can be put in this form after a common translation,
a fixed permutation subsequence, and relabeling of the tests.  Negative
times therefore cause no loss.

Let `u_0,u_1,u_2` be mean-zero unimodular functions and let
`v_1,...,v_N` be an orthonormal family of mean-zero unimodular functions in
`L2(mu)`.  Define

```text
rho_m = integral u_0(x)u_1(T^a_m x)u_2(T^b_m x)dmu,   (5.2)

A_m = (u_0 o T^(-b_m))(u_1 o T^(a_m-b_m))u_2,        (5.3)

B_(k,m) = (conj(v_k) o T^a_m)
          u_2 (u_1 o T^(a_m-b_m)).                   (5.4)
```

The functions in (5.3)-(5.4) are the top characters of one column and one
row of the synchronized difference table.  Their two common cells are the
intersection cell and the collapsed diagonal cell.

### Theorem 5.1 (finite reflected-response Bessel bound)

Suppose, along a common subsequence,

```text
rho_m -> rho,
integral B_(k,m)dmu -> sigma_k,      1<=k<=N.         (5.5)
```

Then

```text
|rho|^2+sum_(k=1)^N |sigma_k|^2 <= 1.                (5.6)
```

#### Proof

Changing variables by `T^(b_m)` in (5.3) gives

```text
integral A_m dmu=rho_m.                               (5.7)
```

For every `m`, multiplication by the common unimodular factor in (5.4) and
composition with `T^(a_m)` show that

```text
<B_(k,m),B_(l,m)>=delta_(kl).                         (5.8)
```

The two shared difference-grid cells cancel in the mixed inner product:

```text
<A_m,B_(k,m)>
 = integral conj(u_0(T^(-b_m)x))
            conj(v_k(T^a_m x)) dmu(x).               (5.9)
```

The time gap in (5.9) is `a_m+b_m`, which tends to infinity.  Since both
functions are centered, mixing makes (5.9) tend to zero.

Let `P_m` be orthogonal projection onto the span of the `B_(k,m)`.  By
(5.8)-(5.9), `||P_mA_m||_2->0`.  After replacing `A_m` by the normalized
vector `(I-P_m)A_m/||(I-P_m)A_m||_2`, Bessel's inequality for the constant
function `1` gives

```text
|integral A_m dmu+o(1)|^2
 +sum_(k=1)^N|integral B_(k,m)dmu|^2 <=1.             (5.10)
```

Taking the common limit proves (5.6).  `square`

There is an equivalent infinite-dimensional form.  Put

```text
W_m=(u_2 o T^(-a_m))(u_1 o T^(-b_m)).                (5.11)
```

After changing variables in (5.4),

```text
integral B_(k,m)dmu=<v_k,W_m>.                        (5.12)
```

Twofold mixing and (5.1) give `integral W_m dmu->0`.  On a nontrivial
mixing standard probability space the measure is nonatomic: a positive
atom has translates which are either identical or disjoint, contradicting
mixing unless the whole space is one atom.  Hence `L2_0(mu)` has a complete
orthonormal basis of mean-zero unimodular functions, obtained for example
from Fourier characters after a measure isomorphism with the circle.

Put also

```text
G_m=(u_1 o T^a_m)(u_2 o T^b_m).                      (5.13)
```

Both `G_m` and `W_m` have asymptotically zero mean, by mixing at the gap
`b_m-a_m`.

### Theorem 5.2 (two-sided response norm tradeoff)

If, on a common subsequence,

```text
G_m -> g weakly,          W_m -> h weakly,            (5.14)
```

then

```text
g,h in L2_0(mu),
||g||_2^2+||h||_2^2<=1.                               (5.15)
```

#### Proof

Let `w_1,...,w_M` and `v_1,...,v_N` be finite orthonormal families of
mean-zero unimodular functions.  Replace `u_0` in (5.3) successively by the
`w_j`, producing functions `A_(j,m)`, and retain the `B_(k,m)` from (5.4).
Each family is exactly orthonormal.  For every fixed `j,k`, the same
cancellation as in (5.9) gives

```text
<A_(j,m),B_(k,m)>
 =integral conj(w_j(T^(-b_m)x))
           conj(v_k(T^a_m x))dmu ->0.                (5.16)
```

Orthogonalize the first finite family against the second one.  Its Gram
matrix tends to the identity, so Bessel's inequality for `1`, followed by
(5.14), yields

```text
sum_(j=1)^M |integral w_j g dmu|^2
 +sum_(k=1)^N |<v_k,h>|^2 <=1.                       (5.17)
```

Choose increasing complete Fourier families; their conjugates are complete
as well.  Parseval and monotone convergence in (5.17) give (5.15). `square`

### Corollary 5.3 (one coefficient versus the reflected response)

If `W_m` converges weakly to `h` and `rho_m->rho`, then

```text
h in L2_0(mu),
|rho|^2+||h||_2^2<=1.                                 (5.18)
```

In particular, a hard forward coefficient `|rho|=1` forces the entire fixed
reflected response in (5.11) to converge weakly to zero.

Indeed, after a further subsequence `G_m->g` weakly, and
`rho=integral u_0 g dmu`, so (5.18) follows from (5.15).

### Lemma 5.4 (unimodular witnesses lose no abstract triple defect)

If a pairwise-product threefold joining on a nontrivial standard mixing
space is nonproduct, then there are mean-zero unimodular
`u_0,u_1,u_2` with

```text
integral u_0(x_0)u_1(x_1)u_2(x_2)dlambda !=0.         (5.19)
```

#### Proof

The signed measure `lambda-mu^3` is nonzero on some rectangle.  Because all
proper marginals are product, its trilinear form depends only on the
centered parts of the three tests.  Mean-zero unimodular functions linearly
span a dense subspace of `L2_0(mu)`.  Pair-product marginals give the bound

```text
|integral f_0f_1f_2 dlambda|
 <= ||f_0||_2||f_1||_2||f_2||_2,                     (5.20)
```

and its two permuted versions.  Approximation in the three variables and
multilinearity therefore produce a nonzero unimodular coefficient. `square`

The limitation of (5.15) is exact.  The vector `h` belongs to the reflected
configuration `(0,-a_m,-b_m)`; it need not be the original cochannel
response.  No lower bound on `||h||_2` follows from `rho!=0`.

For `r>=4`, a column top character and a row top character of the difference
grid share the intersection cell and the collapsed diagonal cell.  After
cancellation there remain exactly the following number of labelled cell
occurrences

```text
2r-4                                                    (5.21)
```

moving factors.  Extra additive coincidences can identify some of their time
exponents, but an arbitrary separated row need not have such coincidences.
At a least failed order the available ordinary mixing
controls at most `r-1` moving tests.  Since `2r-4>=r` for `r>=4`, the proof
of (5.9) has no valid higher-order analogue.  Treating either residual block
as a fixed test would illegally use a tuple-dependent observable.

---

## 6. Exact XOR and noisy-parity stress arrays

All variables in this section are signs.  For `-1<=rho<=1`, let

```text
lambda_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                        (6.1)
```

Every proper marginal of `lambda_rho` is uniform product, and the top sign
coefficient is `rho`.  The cases `|rho|=1` are hard parity; `0<|rho|<1` has
full support.

### 6.1 Ordered row/column grid

Fix `r>=3`.  Let `sigma` be a sign and let `H=(H_ij)` be uniform on the
affine parity code

```text
product_j H_ij=sigma for every row i,
product_i H_ij=sigma for every column j.              (6.2)
```

Choose the first `r-1` rows independently and uniformly with parity
`sigma`; the column equations determine the last row, whose parity is
automatically `sigma`.  Consequently every proper family of rows is
independent, each with hard-parity law.  The same statement holds for
columns.

Let `E_ij` be iid signs, independent of `H`, with mean

```text
theta=|rho|^(1/r),
```

and take `sigma=sign(rho)` (with an arbitrary choice at `rho=0`).  Put

```text
X_ij=H_ij E_ij.                                       (6.3)
```

Fourier expansion on each row and column gives:

```text
every row and every column has law lambda_rho;         (6.4)
every proper family of rows is a product of lambda_rho rows;
every proper family of columns is a product of lambda_rho columns. (6.5)
```

Every permutation transversal is fully independent.  In additive `F_2`
notation, the homogeneous code in (6.2) has dual

```text
C^perp={c_ij=a_i+b_j}.                                (6.6)
```

If such a dual word is supported on a perfect matching, then
`a_i+b_j=0` off that matching.  The bipartite graph obtained from
`K_(r,r)` by deleting a perfect matching is connected for `r>=3`; hence all
`a_i,b_j` are the same constant and the dual word is zero everywhere.
Thus projection onto the matching has rank `r`.  Independent cell noise in
(6.3) preserves uniformity.

The law is transpose invariant.  It therefore satisfies Theorem 3.1 and
even the additional proper-column property not proved there, while retaining
a nonzero parity defect on every row and column.

### 6.2 A synchronized symmetric triple grid

For `r=3`, let `D_0,D_1,Z` be independent fair signs and put

```text
D_2=D_0D_1,

H = [ D_0,   Z,       D_0 Z
      Z,     D_1,     D_1 Z
      D_0 Z, D_1 Z,   D_2   ].                        (6.7)
```

The matrix is symmetric.  Every row, every column, and the main diagonal
has hard-XOR law.  Apart from the forced symmetric identifications
`H_ij=H_ji`, every two displayed coordinates are independent fair signs.

Multiply the six upper-triangular variables, reflected symmetrically, by
independent sign noises of common mean `theta`.  Every row, column, and the
main diagonal then has law `lambda_(theta^3)`.  Multiplication first by the
deterministic symmetric matrix having `-1` on the diagonal and `+1`
off the diagonal changes all three kinds of top coefficient to their
negatives.  Thus every `rho in [-1,1]` is available.  This is an exact static model
of Proposition 4.1 in which the synchronized diagonal retains the same
nonzero noisy-parity defect as the lines.

### 6.3 A difference-grid stress saturating the hard boundary

Let `C,A,D,F` be independent fair signs and put

```text
H = [ C,    D,    F
      A,    C,    C F
      C A,  C D,  C ].                                (6.8)
```

All diagonal cells equal `C`.  Every column has hard-XOR law, every row is
uniform product, and the seven genuinely distinct variables consisting of
`C` and the six off-diagonal entries are pairwise independent.

Multiplying the six off-diagonal entries by independent signs of mean
`theta` leaves every row product and changes every column to
`lambda_(theta^2)`.  Thus for every `0<=rho<=1` there is a difference-grid
model with forward coefficient `rho` and zero reflected top response.  At
`rho=1` it realizes the equality case allowed by Theorem 5.2:

```text
|rho|=1,       h=0.                                  (6.9)
```

This explicitly defeats any attempted lower bound on the reflected response
derived only from the closed difference-grid marginal identities.

### 6.4 Dynamic verticalization and the provenance audit

Take iid copies of any one of the finite arrays (6.3), (6.7), or (6.8) at
internal coordinates `k in Z`.  Each cell is then a fair Bernoulli sequence,
and the common vertical shift is mixing.  Row, column, transversal, common-
diagonal, and parity identities hold coordinatewise and hence as invariant
self-joining identities of that Bernoulli system.

For `rho!=0`, the joining `lambda_rho` is **not** an off-diagonal cluster of
the fair Bernoulli shift along separated times.  For cylinder tests,
sufficiently separated shifts use disjoint coordinate windows and are
exactly independent; approximation of arbitrary measurable sets completes
mixing of all orders.  Hence the verticalized arrays are adversarial joining
models, not counterexamples to multiple mixing.

The exact finite checks used here are in

```text
verify_r547_parity_grids.py.                           (6.10)
```

They verify over `F_2` the row/column ranks and every permutation
transversal for `3<=r<=7`, together with all pair laws in (6.7)-(6.8).

---

## 7. Induction and circularity audit

The strongest surviving mechanism can be summarized as

```text
least bad row lambda
  --fixed parity division--> half-row alpha
  --ordered interlacing--> eta with product permutation transversals
  --same-scale synchronization--> zeta with bad main diagonal beta
  --same-scale differences--> delta coupling alpha and alpha^-. (7.1)
```

Every arrow in (7.1) is an ordinary subsequential limit of finite arrays of
powers of one fixed `T`.  The pairwise-separation quantifiers are retained,
and Lemma 1.1 is the only mixing input used to identify the transversals.

Three tempting conclusions are invalid.

1. Proper row products plus product transversals do not imply a product
   grid; (6.2)-(6.5) is an explicit XOR/noisy-parity countermodel.
2. Transpose covariance of `G_(m,n)` does not identify `G_(m,m)` with an
   ordered limit; (4.3) shows that such an identification would already kill
   the original defect.
3. The triple inequality (5.13) does not return the forward response after
   reflection; (6.8) has a hard forward XOR coefficient and zero reverse
   response.

For `r>=4`, the first row/column Gram coefficient outside the lower-order
mixing range has `2r-4` labelled residual occurrences (and has that many
distinct times for a generic row).  Proving it vanishes by
ordinary mixing would assume control of a configuration at or above the
failed order.  Thus no induction step is hidden in the incidence count.

The additional condition not realized by the stress arrays is a single
mixing automorphism whose *same fixed observable algebra* produces all
stages of (7.1) along the prescribed powers.  Although each stress has a
mixing vertical action, its noisy-parity line is not an off-diagonal cluster
of that action.  Conversely, excluding all such stress completions from the
class of genuine off-diagonal limits is an origin-sensitive theorem not
proved by the static grid identities above.

**Status of this mechanism.**  The interlaced-grid and reflected-response
lemmas are proved.  The route is blocked at either of the following genuinely
new inputs:

```text
(a) a quantitative comparison of synchronized and ordered grids of one T;
(b) a provenance lower bound returning reflected response energy to the
    original cochannel;
(c) for r>=4, an origin-sensitive estimate on the 2r-4 residual boundary
    which does not assume mixing at order r or higher.                 (7.2)
```

None of (a)-(c) is treated as a consequence of pairwise independence,
compactness, or finite commutativity, and no unrestricted order descent is
claimed.
