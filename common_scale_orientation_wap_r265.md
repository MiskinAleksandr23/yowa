# R-265: common-scale orientation tournaments, joint WAP, and one-density stress

## 0. Scope and outcome

Fix a least possibly failed order and a homogeneous separated row sequence.
At a finite depth `d`, ordinary twofold mixing proves that the dependence
between two complete faces perpendicular to axis `j` tends to zero when the
`j`-th row is sent to infinity while all other rows are frozen.  The issue is
whether the `d` one-axis conclusions can be made true at one tuple of row
indices.

There is a sharp compactness theorem.

> **Joint-WAP common-scale theorem.**  If the `d` orientation defects are
> jointly WAP functions of the `d` row parameters in one common additive
> parametrization, and their frozen-face limits are literal translates in
> that parametrization, then a common cofinal tuple exists.  The indices may
> be chosen distinct and from prescribed cofinal subsequences.

The proof multiplies the `d` directional remainder points in the commutative
WAP compactification.  Each remainder kills its own defect; their product
kills all of them and can be approximated by one product of actual tail
translations.  Thus the order table

```text
F_j(m_1,...,m_d)=1_(m_j is not the unique maximum)             (0.1)
```

cannot be jointly WAP.  In two variables it contains the Grothendieck
half-graph `1_(m<n)`.

This theorem does not yet apply to the physical complete-face defects.
Those defects are correlations of two moving face tables, involving up to
`2r^(d-1)` sites.  At a least failed order, R-046 supplies joint WAP for the
original order-`r` correlations, not for these higher-arity moving-face
correlations.  Unconditional twofold mixing gives separate WAP in the axis
currently being moved, which is not enough to form the product of all
directional remainders.

The distinction is exact.  For every finite `r>=3,d>=2`, a single strictly
positive law on the whole sign grid can be made so that all orientation
defects are conditional projections of that one law and

```text
E_j(m)=delta^2 binom(r,2)^(-d)
         1_(j is not the unique maximal coordinate of m).     (0.2)
```

The law has the same nonproduct parity line law in every direction, literal
axis/label/parastrophe covariance, and all the exact R-259 one-row phase
identities.  Every fixed chamber law, and even one finite chart of every
chamber type, has an exact additive-time realization inside a primitive
mixing Markov shift by R-188.  The global chamber field fails precisely the
joint-WAP/common-translation condition above.

Finally, the chamber charts cannot be packed with fixed positive amplitude
into a countable product of their Markov realizations.  Such a product is
mixing of all orders, and cylinder/martingale approximation makes every
fresh-coordinate defect tend to zero.  Compactly limiting finite packings
can retain the charts only by losing a uniform mixing modulus; mixing is not
closed under that limit.  Hence the surviving common-`T` question is exactly
whether graph origin supplies joint WAP, or an equivalent cross-chamber
compactness property, for the moving complete-face defects.

No exchange of limits, rate of mixing, or positivity-to-independence
implication is used below.

---

## 1. Physical sum grids and the separate-tail statement

Let

```text
p(m)=(p_0(m),...,p_(r-1)(m)),
min_(a!=b)|p_a(m)-p_b(m)| -> infinity.                       (1.1)
```

After subtracting `p_0(m)` we may take `p_0(m)=0`; the other entries may
have either sign.  For a depth `d` and `m=(m_1,...,m_d)`, put

```text
tau_v(m)=sum_(q=1)^d p_(v_q)(m_q),       v in [r]^d.          (1.2)
```

For a fixed finite measurable partition, let `nu_m` be the law of its name
at the times (1.2).  For an axis `j` and label `a`, let `F_(j,a)` denote the
complete face `v_j=a`.  If `a!=b`, define, for example,

```text
Delta_(j,a,b)(m)
 =TV((nu_m)_(F_(j,a) union F_(j,b)),
      (nu_m)_(F_(j,a)) tensor (nu_m)_(F_(j,b))),
Delta_j(m)=max_(a!=b)Delta_(j,a,b)(m).                        (1.3)
```

For fixed `m_without_j`, the whole face is one fixed finite-valued
observable on `X`.  The two faces in (1.3) are translates of that observable
by `p_a(m_j)` and `p_b(m_j)`.  Ordinary twofold mixing, applied to the
finitely many atom indicators, gives

```text
for every fixed m_without_j,
Delta_j(m_1,...,m_d) ->0 as m_j->infinity.                   (1.4)
```

The same statement holds after any fixed perturbation of all physical
times.  This follows because every relevant gap is
`p_a(m_j)-p_b(m_j)+O(1)` and hence escapes in absolute value.

There is literal shape covariance.  If `sigma in S_d` permutes the axes,
then transposing the cell table gives

```text
Delta_(sigma(j))(m_(sigma^(-1)(1)),...,m_(sigma^(-1)(d)))
 =Delta_j(m).                                               (1.5)
```

Permuting the `r` labels of one row is a coordinate parastrophe.  Rerooting
that row subtracts one row entry from every cell time, hence only makes a
common translation after the corresponding label permutation.  Thus the
finite physical grid has all label/parastrophe identities exactly.  These
identities do not by themselves change the quantifier order in (1.4).

---

## 2. A joint-WAP finite-intersection theorem

The following is the strongest common-scale lemma obtained in this branch.

### Theorem 2.1

Let `G` be a discrete abelian group, let `s_m in G`, and let

```text
iota_j:G->G^d
```

be the embedding in coordinate `j`.  Suppose

```text
F_1,...,F_d in WAP(G^d)                                    (2.1)
```

and, for every `x in G^d` and every `j`,

```text
F_j(x+iota_j(s_m))->0.                                    (2.2)
```

Then, for every `epsilon>0`, every `M`, and every prescribed cofinal
subsets `I_j subset {M,M+1,...}`, there are `m_j in I_j` such that

```text
|F_j(iota_1(s_(m_1))+...+iota_d(s_(m_d)))|<epsilon
                 for every j.                            (2.3)
```

If the `I_j` are disjoint, the indices in (2.3) are distinct.

#### Proof

Let `A` be the unital translation-invariant WAP algebra generated by the
`F_j`, their conjugates, and their translates.  Its spectrum `K` is a
compact semitopological commutative semigroup containing a dense copy of
`G^d`.  Write the extension of `F_j` to `K` with the same symbol.

For each `j`, choose a cluster point

```text
q_j in intersection_N closure{
          iota_j(s_m):m in I_j, m>=N} subset K.             (2.4)
```

For fixed `x in G^d`, (2.2) gives

```text
F_j(x+q_j)=0.                                              (2.5)
```

Addition by the fixed point `q_j` is continuous, and `G^d` is dense in
`K`.  Hence (2.5) holds for every `x in K`.

Put

```text
q=q_1+...+q_d.                                             (2.6)
```

Commutativity permits us, for each `j`, to write `q=x_j+q_j`; therefore
(2.5) gives

```text
F_j(q)=0               for every j.                         (2.7)
```

It remains to check that (2.7) is approximable by one actual tuple, rather
than only by an iterated limit.  We use the elementary finite-product
lemma

```text
q_1+...+q_d in closure(A_1+...+A_d)                         (2.8)
```

whenever `q_j in closure(A_j)` in a compact semitopological commutative
semigroup.  For `d=2`, take a neighborhood `U` of `q_1+q_2`.  Continuity of
`x|->x+q_2` first gives `a_1 in A_1` with `a_1+q_2 in U`; continuity of
`y|->a_1+y` then gives `a_2 in A_2` with `a_1+a_2 in U`.  Induction proves
(2.8).

Apply (2.8) to arbitrary tails of the sets in (2.4), and take the
neighborhood of `q` on which all `|F_j|<epsilon`.  This gives (2.3), with
all indices beyond `M`.  Disjoint `I_j` force distinctness.  QED.

### 2.1 Weak-orbit formulation

The same proof can be stated without spectra.  A WAP translation orbit is
relatively weakly compact in `l^infinity(G^d)`.  Equation (2.2) makes every
weak cluster of `tau_(iota_j(s_m))F_j` equal to zero, since point evaluations
separate functions.  The commuting directional weak limits may then be
multiplied in the WAP compactification.  Separate continuity, not joint
continuity or an exchange of limits, gives the finite approximation (2.8).

### 2.2 Separation of all physical cell times

Before applying Theorem 2.1 one may thin (1.1) superlacunarly so that

```text
min_(a!=b)|p_a(m_k)-p_b(m_k)|
 >2 sum_(ell<k)diameter{p_a(m_ell):a<r}+k.                  (2.9)
```

Partition this thinning into `d` disjoint infinite subsequences and use
them as the `I_j`.  In every sum grid made from one row in each subsequence,
the largest row at which two cells differ dominates all earlier rows.
Consequently all `r^d` times are distinct; as the smallest selected index
tends to infinity, their minimum pairwise gap tends to infinity.  This
works with arbitrary signed row entries.

Thus joint WAP of the actual `Delta_j` would prove exactly the common
finite-stage grid needed in R-206, including the full separation
quantifier.

---

## 3. Why the order tournament is excluded by joint WAP

For `d=2`, put

```text
E_1(m,n)=1_(m<n),       E_2(m,n)=E_1(n,m).                  (3.1)
```

Both separate tails in their own variables are zero and at every distinct
pair one defect is one.  But

```text
lim_m lim_n E_1(m,n)=1,
lim_n lim_m E_1(m,n)=0.                                  (3.2)
```

Hence `E_1` is not WAP by Grothendieck's double-limit criterion.  For
general `d`, restrict (0.1) to two varying coordinates and put all remaining
coordinates below them.  The same half-graph occurs.

Even smooth equivariance does not help without WAP.  The functions

```text
S_j(x)=1-exp(x_j)/sum_i exp(x_i)                           (3.3)
```

are smooth, permutation covariant, tend to zero when `x_j` is sent last,
and satisfy

```text
sum_j S_j=d-1.                                            (3.4)
```

Thus `max_j S_j>=(d-1)/d` everywhere.  A topological-degree or minimax
argument based only on continuity and covariance cannot work.  On the
discrete order chambers, a degree can at most force a meeting on a collision
hyperplane; repeated row scales are forbidden by physical cell collisions.

Ramsey theory also does not repair (0.1).  On an increasing homogeneous
set the position of the largest index is a canonical Ramsey color.  Axis
permutations make each orientation good on a differently permuted tuple,
not on one common tuple.  The additional stable/WAP condition in Theorem
2.1 is precisely what excludes this order property.

---

## 4. One positive grid law realizing the whole tournament

This section shows that positivity, common-density origin, all finite face
projections, and parastrophe covariance still do not imply joint WAP.

### 4.1 A homogeneous near-product base

Fix `r>=3,d>=2`.  In additive binary notation let

```text
W={w in F_2^r:sum_a w_a=0},
K_d=W^(tensor d) subset F_2^([r]^d).                       (4.1)
```

Let `K=(K_v)` be Haar on `K_d`.  Independently let the `Z_v` be iid signs
of mean `theta`, where `theta^r=rho` for `rho>0`, and put

```text
X_v=Z_v(-1)^(K_v).                                        (4.2)
```

Denote the law by `eta^0_(r,d,rho)` and its density relative to fair product
measure `u` on `{-1,1}^([r]^d)` by `D_0`.

Projection of `W` to any proper set of its `r` coordinates is onto.  It
follows immediately from (4.1) that:

1. every axis line has law
   `P_rho(x)=2^(-r)(1+rho product_a x_a)`;
2. every proper family of complete parallel slabs is a product family;
3. in particular, every pair of complete parallel faces is independent;
4. the law is invariant under `S_r^d`, under permutations of the `d` tensor
   axes, and under every coordinate reversal;
5. for `|theta|<1` it has full support, and `D_0->1` uniformly as
   `theta->0` at fixed `(r,d)`.

For negative `rho`, multiply one label in every line by a fixed affine sign
representative, or simply use positive `rho`; the order obstruction is
already present in the latter case.

### 4.2 Pure face-selective Walsh perturbations

Write

```text
c=binom(r,2),              V=[r]^d.                         (4.3)
```

For `S subset V`, let `chi_S(x)=product_(v in S)x_v`.  Fix an axis `k`.
For every choice of two-element sets

```text
B_l subset [r], |B_l|=2,       l!=k,
```

put

```text
S(k,B)=[r] in coordinate k  times  product_(l!=k)B_l,
H_k=c^(-(d-1)) sum_B chi_(S(k,B)).                          (4.4)
```

Then

```text
integral H_k du=0,            |H_k|<=1.                    (4.5)
```

The function `H_k` is invariant under independent label permutations in
`S_r^d`; an axis permutation `sigma` sends `H_k` to `H_(sigma(k))`.

Let `Pi_(j,A)` be conditional expectation under `u` onto the signs in the
union of the `j`-faces with labels in `A`.  Walsh orthogonality gives the
following exact projections.

* For every single face, `Pi_(j,{a})H_k=0`.
* For every two-face set `A`, `Pi_(k,A)H_k=0`, because each character in
  (4.4) uses all `r>=3` labels in coordinate `k`.
* If `j!=k` and `|A|=2`, only the terms with `B_j=A` survive, so

  ```text
  Pi_(j,A)H_k
   =c^(-(d-1)) sum_(B_l:l notin {j,k}) chi_(S(k,B)),        (4.6)
  ||Pi_(j,A)H_k||_2^2=c^(-d),
  ||Pi_(j,A)H_k||_infinity<=c^(-1).                        (4.7)
  ```

The characters in (4.6) are distinct and orthonormal.  This proves (4.7).
Also, by `||h||_1>=||h||_2^2/||h||_infinity`,

```text
||Pi_(j,A)H_k||_1>=c^(1-d).                               (4.8)
```

Every axis line contains only `r` cells, whereas a character in (4.4) uses
`r2^(d-1)>r` cells.  Therefore all line marginals are unchanged as well.

### 4.3 The common nonnegative density

For a tuple `m` with distinct entries, let

```text
kappa(m)=the unique j with m_j=max_i m_i,
D_m=D_0+delta H_(kappa(m)).                               (4.9)
```

Since `D_0` has full support on a finite set, choose

```text
0<delta<(1/2)min_x D_0(x).                                (4.10)
```

Then every `D_m` is a strictly positive probability density.  This is one
nonnegative master field, not `d` independently declared scalar defects.
All its orientation defects are conditional projections of the same
`D_m`.

Indeed, the one-face marginals are unchanged.  Because the base two-face
marginal is the product of its one-face marginals, define the squared
finite-partition defect

```text
E_j(m)=max_(|A|=2)
 ||Pi_(j,A)D_m-
   (product of the two one-face marginal densities)||_2^2. (4.11)
```

Equations (4.6)--(4.7) give exactly

```text
E_j(m)=delta^2 c^(-d) 1_(j!=kappa(m)).                     (4.12)
```

The corresponding total-variation defect is zero for `j=kappa(m)`, while
for every `j!=kappa(m)` and every two-face set `A`,

```text
TV>=delta/(2c^(d-1)).                                     (4.13)
```

Thus no distinct tuple makes all orientations small, although for every
fixed `m_without_j`, once `m_j>max_(i!=j)m_i`, the `j`-defect is literally
zero.

All exact covariance identities hold:

```text
D_(sigma m)=sigma_*D_m,
D_m o pi=D_m                    (pi in S_r^d),              (4.14)
E_(sigma(j))(sigma m)=E_j(m).                              (4.15)
```

Coordinate rerooting and parastrophe are included in `S_r^d`; inversion of
the additive box is a coordinate reversal followed by one common time
translation.  Hence neither inversion nor the full finite parastrophe group
rules out (4.12).

The common-density condition therefore does not imply a finite-intersection
property.  What (4.12) lacks is exactly the joint-WAP translation law of
Theorem 2.1.

---

## 5. Exact finite same-`T` realization and its boundary

The preceding laws are not merely abstract positive tables.

Choose integers `B_1,...,B_d` with

```text
B_j>2(r-1)sum_(i<j)B_i                                  (5.1)
```

and label the cells by the additive box

```text
L(v)=sum_j B_jv_j.                                      (5.2)
```

After a common scaling, the minimum gap in `L([r]^d)` is arbitrarily large.
If two subsets of this box are integer translates, dominance in (5.1)
shows that the translation acts coordinatewise on their labels.  Every
resulting partial label bijection extends to an element of `S_r^d`.
The invariance in (4.14) therefore makes every law `D_ku` translation
consistent in the sense of R-188.

For `rho` and `delta` sufficiently small, these laws are arbitrarily close
to fair product.  The local stationary extension theorem R-188 supplies a
two-sided primitive finite-state Markov shift `T`, a fixed fair coordinate
sign `G`, and the literal powers (5.2) such that

```text
Law((G o T^(L(v)))_(v in [r]^d))=D_ku.                    (5.3)
```

The construction may be made reflection equivariant by restricting the
R-188 inverse-function theorem to the finite reflection-invariant subspace;
the Hessian at the Bernoulli point remains the identity on orbit classes.
Thus inversion can be literal, not merely a labelled companion chart.

Because there are only `d` chamber types, one may also place one additive
box of each type in a single sufficiently large finite set.  Choose their
box coefficients and offsets successively, avoiding the finitely many
unwanted partial-translation equations between different boxes.  Take the
product of the `d` prescribed box laws.  Its only translation equalities are
the within-box coordinate permutations and singleton equalities, so it is
translation consistent.  For sufficiently small common `(rho,delta)`, one
application of R-188 realizes all `d` charts inside one primitive mixing
Markov shift, with the same fixed coordinate sign and with defect lower
bound (4.13).

This is a finite local statement.  The system, its Markov range, and its
mixing modulus change if one prescribes an unbounded cofinal family of
charts.  A fixed primitive Markov shift is mixing of all orders, so copies
of (5.3) whose full minimum time gap tends to infinity necessarily converge
to product.

### 5.1 Exact R-259 audit

The perturbation `H_k` is invisible to every axis line.  Hence every line
in every chamber still has the same `P_rho` law and the same top coefficient
`rho`.  In the Markov realization (5.3), R-259 is an algebraic identity for
the one fixed `T,G`: for every finitely supported smoothing law `nu`,

```text
int_theta int_X product_(a<r)
 U^(p_a)P_(nu,phi_a(theta))G dmu dtheta
   =kappa_r(nu)rho.                                      (5.4)
```

Both sides of (5.4) are independent of the chamber index `k`.  Phase
integration is linear and acts inside one row; it never compares the
relative order of two row scales.  Thus the exact equality projector,
including all inversion and parastrophe copies, coexists with (4.12).

To use R-259 against the tournament one would need an additional inequality
which controls the high-arity face projection (4.11) by one jointly WAP
phase-projected quantity.  The exact phase identity alone supplies no such
control; the laws above have identical phase ledgers and different face
defects.

---

## 6. Translation covariance and cyclic changes of the maximal axis

There are two different meanings of “one `D` and its translates.”

1. A field such as (4.9) is one nonnegative density with exact covariance
   under shifts of its discrete parameter and under all finite shape maps.
   It can change from `H_k` to `H_l` when the maximal coordinate changes.
   This causes no algebraic inconsistency, but the field contains a
   half-graph and is not joint WAP.
2. If all orientation functions are literal translates of finitely many
   coordinates in one common WAP compactification, then Theorem 2.1 applies
   and a cyclic maximal-axis tournament is impossible.

Thus translation covariance `D(p+g)` prohibits (0.1) only when the
translation action is the same jointly WAP action in all row variables.
Merely knowing every individual root slice is WAP is insufficient.  The
matrix `1_(m<n)` is separately eventually constant in both variables but
fails the joint double-limit test.

The R-046 sparse WAP marker does not contradict Theorem 2.1.  It retains a
coupled diagonal `delta_(ij)`, while Theorem 2.1 is free to choose the `d`
indices independently.  A translation-finite marker can prescribe isolated
bad synchronized tuples, but it cannot cover every independently chosen
tuple by an orientation tournament without creating a half-graph.

For the actual grid defects, the precise missing implication is

```text
fixed-face twofold correlations, separately WAP in each row
       => joint WAP on the whole d-row parameter group.       (6.1)
```

The implication is false for general moving observables.  Proving it for
the special additive off-diagonal graph field would be a genuine
origin-specific theorem; once proved, Theorem 2.1 supplies the common scale
without any rate or limit exchange.

---

## 7. Why independent Markov packings attenuate

The most direct attempt to turn the finite charts into one system is a
countable product.  It cannot retain a fixed defect.

### Proposition 7.1

Let `(X_s,mu_s,T_s)` be probability automorphisms mixing of all orders and
let

```text
(X,mu,T)=product_s(X_s,mu_s,T_s).                         (7.1)
```

Then `T` is mixing of all orders.

#### Proof

For cylinder observables depending on the first `N` factors, every multiple
correlation factors into a product of the corresponding correlations in
those finitely many systems, hence has the product limit on every
pairwise-separated tuple.  Bounded cylinder functions are dense in every
`L^p(X)`.  A telescoping estimate replaces arbitrary bounded observables by
cylinders with an error independent of the time tuple.  This proves every
finite mixing order.  QED.

More quantitatively, if `|f_i|<=1` and

```text
f_i^[N]=E(f_i | first N factors),                           (7.2)
```

then for every tuple of times

```text
|int product_i U^(n_i)f_i-
  int product_i U^(n_i)f_i^[N]|
 <=sum_i ||f_i-f_i^[N]||_1.                               (7.3)
```

The right side tends to zero with `N`, uniformly in all times.  Therefore a
chart installed in a fresh factor `s>N` has vanishing influence on every
fixed observable.  Weighted linear packaging gives the same conclusion as
the elementary `l^2` fact that infinitely many disjoint coordinate
influences cannot all be bounded below.

Every primitive finite-state Markov realization from Section 5 is mixing of
all orders.  Hence neither their countable product nor an inverse limit in
which fixed observables are approximable by finite-stage observables can
retain the lower bound (4.13) on an escaping family.

### 7.1 Compact limits of finite packings

For each `K`, one may ask R-188 to realize finitely many prescribed charts
in a finite-state mixing process.  Compactness of stationary measures on
the binary shift gives a subsequential limit realizing every fixed chart.
However, mixing is not closed under this limit.  The elementary two-state
Markov chains whose flip probabilities tend to zero are mixing at every
stage and converge to the nonergodic half-mixture of the two constant
processes.  In a chart packing, the interaction range and mixing time must
likewise escape.

If the limiting process retained twofold mixing while keeping a fixed
higher-order defect on a fully separated cofinal family, it would already
provide the forbidden same-`T` configuration.  Compactness alone supplies
no uniform twofold-mixing modulus with which to prove that retention.

There is no useful entropy obstruction to finite packing: the charts may be
placed on a superlacunary zero-density set of times.  The exact obstruction
for products is martingale/cylinder compactness (7.3); for compact limits it
is the possible loss of mixing, not a finite entropy budget.

---

## 8. Quantifier, sign, and provenance audit

1. Theorem 2.1 produces an ordinary finite tuple for every `epsilon,M`; a
   recursive choice with `epsilon=1/N,M=N` gives an ordinary cofinal
   sequence.  It does not replace convergence by Cesaro, density-one, or a
   subnet conclusion.
2. Distinct row indices are enforced by disjoint cofinal subsequences.
   Superlacunarity (2.9) gives full pairwise separation of all physical cell
   times, not merely separation inside each row.
3. All time entries may be negative.  Only absolute gaps are used, and a
   common translation normalizes each finite chart without changing its
   law.
4. The chamber stress (4.9) uses one positive full law; (4.11) consists of
   its literal conditional projections.  It does not assume that arbitrary
   pairwise-independent joinings are product.
5. The Markov realization is genuine same-`T` provenance at each fixed
   finite collection of charts.  It is not one fixed system along an
   unbounded cofinal family, and no such claim is made.
6. R-259 holds exactly at every finite chart, with the same coefficient in
   every orientation.  No phase limit, exceptional phase, or interchange
   of smoothing and row limits occurs.
7. The WAP common-scale theorem is strictly weaker than global
   Fourier--Stieltjes/Hilbert representation.  Its unavailable hypothesis
   is joint WAP only for the moving face defects; R-046 already proves that
   hypothesis for fixed order-`r` correlations at a least failed order.

The route should be reopened by proving (6.1), or by finding a phase/positive
defect of arity at most the least failed order which dominates every
complete-face defect and is jointly WAP.  Repeating scalar diagonalization,
finite-dimensional compactness, minimax, Ramsey, inversion, or the exact
one-row phase projector does not supply that missing cross-row property.

