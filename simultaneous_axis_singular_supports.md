# R-137: simultaneous-axis singular supports and a nonmedial inverse-limit stress model

## 0. Result

R-133 separates the actual infinite-replica law from the independent-role
law in one chosen orientation.  The ordered sum grids of R-104/R-109 contain
many orientations simultaneously: rows and columns share cells, every
finite set of axes has an iid open core, and proper slab families are
products.  This note tests whether intersecting all corresponding empirical
supports can restore a product-positive carrier or force a Latin/medial
operation.

It does not.  For `q=3` there is one probability law `P_infinity` on a
countable-axis field with all of the following properties.

1. Every finite `3^d` cube is projectively consistent under every face map.
   Every row, column, and higher-axis line has one fixed full-support
   pairwise-product law.  Every proper family of slabs is a product of
   lower-dimensional copies, the `{0,1}^d` core is iid, and intersecting
   lines share their cells literally.
2. For every cell `u`, the complete remote arms on infinitely many fresh
   axes have a nontrivial empirical directing factor.  The factor is exactly
   recoverable from both remote roles together and is independent of either
   one-role coalition, even when that role is observed on all fresh axes.
   These assertions hold simultaneously for all cells and all finite sets
   of previously used axes.
3. If `Q_infinity` is the iid product law with the same one-cell marginal,
   the intersection of all the empirical support events has

   ```text
   P_infinity-measure 1,             Q_infinity-measure 0.      (0.1)
   ```

   Thus adding orientations only intersects countably many product-null
   carriers.  It does not create a positive product domain on which a tail
   decoder has a canonical representative.
4. The visible one-line law has strictly positive density on the whole
   product alphabet, so it has no nonconstant deterministic common factor
   and no Latin graph or Latin quotient.  Its Markov kernel fails the
   row-first/column-first fresh-noise medial identity by the explicit
   `15/2048` discrepancy from R-109.  Hence arbitrary-depth support and
   shared-cell compatibility do not even force stochastic mediality, much
   less the deterministic full-Latin hypotheses of R-128.

The construction is static.  Its iid-time lift is Bernoulli, so separated
off-diagonal copies of any finite cube converge to the product, whereas the
prescribed next cube is nonproduct.  It therefore fails exactly R-109's
dynamic same-sequence cluster identity.  It is not a counterexample to the
`Z`-action conjecture; it shows that simultaneous singular supports, finite
axis compatibility, and literal shared cells still do not replace the
fixed-source cyclic tag.

## 1. A coherent parity boundary on countably many axes

First work for any integer `q>=3`.  Put

```text
[q]={0,...,q-1},
W={v in F_2^[q]: sum_i v_i=0}.                              (1.1)
```

For a finite axis set `A`, let

```text
C_A=W^(tensor A) subset F_2^([q]^A).                        (1.2)
```

If `B subset A`, restriction to the face whose coordinates in `A\B` are
zero is the tensor product of the coordinate functional `ev_0:W->F_2`
with the identity on `C_B`.  It is onto: choose, for example,
`w=e_0+e_1 in W`, for which `ev_0(w)=1`.  Hence

```text
res_(A,B):C_A -> C_B                                      (1.3)
```

is a surjective homomorphism, and it sends Haar measure to Haar measure.
The finite Haar laws therefore form a projective family.

Let

```text
I_q=[q]^(N)={u=(u_n):u_n=0 for all but finitely many n}.     (1.4)
```

The inverse limit is the compact metrizable group

```text
C_infinity={kappa in F_2^I_q:
             sum_(i in [q]) kappa_(u+i e_n)=0
             whenever n is outside supp(u)}.                (1.5)
```

Every finite compatible array extends one axis at a time by tensoring with
`e_0+e_1`, so its projection to `C_A` is onto.  Haar measure on
`C_infinity` consequently restricts to the uniform law on every `C_A`.
Finite permutations of the axis labels act by compact-group automorphisms,
so Haar measure is exchangeable in the unused axes.

Use sign notation

```text
K_u=(-1)^(kappa_u).                                         (1.6)
```

Then every axis line satisfies the pointwise boundary equation

```text
product_(i in [q]) K_(u+i e_n)=1.                            (1.7)
```

Let `(Z_u)_(u in I_q)` be iid signs, independent of `K`, with

```text
E Z_u=b,                       0<|b|<1,                       (1.8)
```

and define the visible sign field

```text
X_u=K_u Z_u.                                                 (1.9)
```

Write `P^par_infinity` for its law.

### Proposition 1.1 (all finite static grid identities)

For every finite axis set `A`:

1. every axis line of `X|_[q]^A` has law

   ```text
   2^(-q)(1+rho product_i x_i),          rho=b^q;             (1.10)
   ```
2. for an axis `n in A` and every proper `J proper [q]`, the
   `J`-indexed slabs are independent copies of the construction on
   `A\{n}`;
3. the open core `{0,...,q-2}^A` is iid fair;
4. all face restrictions are consistent, every finite axis permutation
   preserves the law, and all intersections of axis lines are literal
   shared coordinates.

#### Proof

Contraction of a uniform element of `W^(tensor A)` against fixed coordinate
functionals on all but one axis is uniform in `W`.  A uniform even-parity
sign vector has zero Fourier coefficient on every nonempty proper subset
and full coefficient one.  Multiplication by the independent noises in
(1.8) preserves the zero proper coefficients and changes the full
coefficient to `b^q`; this proves (1.10).

For proper `J`, restriction `W->F_2^J` is onto because one omitted
coordinate repairs the parity.  Tensoring gives

```text
C_A -> F_2^J tensor C_(A\{n})
      =(C_(A\{n}))^J                                      (1.11)
```

surjectively.  Haar pushforward on the right is product Haar, and the noise
slabs are disjoint iid families.  This proves item 2.

Restriction `W->F_2^{q-1}` to any fixed proper set of `q-1` coordinates is
an isomorphism.  Its tensor power identifies `C_A` with the unrestricted
coordinates on the corresponding `(q-1)^|A|` open core.  Hence the `K`
core is iid fair; multiplying by independent `Z` leaves it iid fair.  The
last item follows from the inverse-limit construction and the symmetry of
(1.1).  QED.

This is exactly the finite proper-slab and iid-core geometry retained by
the ordered grids, but so far it is one static field.

## 2. Every fresh-axis star has a simultaneous singular empirical support

Fix a cell `u in I_q`.  For every fresh axis `n` outside `supp(u)`, define
the remote arm and its parity by

```text
A_n(u)=(X_(u+i e_n))_(1<=i<=q-1),
R_n(u)=product_(i=1)^(q-1) X_(u+i e_n),                       (2.1)
```

and define the complete-line parity

```text
L_n(u)=X_u R_n(u).                                           (2.2)
```

Equation (1.7) gives the exact identities

```text
R_n(u)=K_u product_(i=1)^(q-1) Z_(u+i e_n),
L_n(u)=Z_u product_(i=1)^(q-1) Z_(u+i e_n).                  (2.3)
```

The remote noise sets for distinct fresh axes are disjoint.  Therefore the
ordinary strong law, conditionally on `(K_u,Z_u)`, gives

```text
lim_(N->infinity) N^(-1)sum_(n in F_N(u)) R_n(u)
       =K_u b^(q-1),
lim_(N->infinity) N^(-1)sum_(n in F_N(u)) L_n(u)
       =Z_u b^(q-1),                                      (2.4)
```

where `F_N(u)` denotes the first `N` axes outside `supp(u)`.  Thus all
remote roles recover `K_u`, and including the shared cell recovers `Z_u`
and hence `X_u=K_uZ_u`.

The unused-axis exchangeability also gives a full empirical directing
measure, not merely the two moments in (2.4).  The arms `(A_n(u))_n` are
exchangeable, so their empirical measures converge almost surely on a
countable determining family.  The integral of the arm-parity character
against that directing measure is `K_u b^(q-1)`, which already separates it
from the independent-arm law.

### Proposition 2.1 (proper-star privacy)

Let `J proper {1,...,q-1}`.  The entire family

```text
(X_(u+j e_n))_(j in J, n outside supp(u))                  (2.5)
```

is iid fair and independent of `K_u`.

#### Proof

It is enough to check finitely many fresh axes.  On the cube generated by
those axes, first contract all previously used coordinates at the fixed
values of `u`.  The resulting map from the corresponding finite tensor code
onto the fresh-axis code is surjective, because every coordinate functional
on `W` is nonzero.  It therefore sends Haar measure to uniform Haar on the
fresh cube.  Now retain only the coordinate values in `{0} union J` on
every fresh axis.  This is a proper coordinate set in `[q]`, so

```text
W -> F_2^({0} union J)                                     (2.6)
```

is onto.  Its tensor power says that all cells in
`({0} union J)^N`, including the base cell `u`, are uniform independent
bits under the Haar code law.  The selected star cells are a subset of
this product core.  Adding the independent noises preserves their fair
product law and independence from `K_u`.  Letting the finite fresh-axis set
increase proves the claim.  QED.

Thus (2.4) is a genuine perfect tail secret for every star: every proper
role coalition sees nothing, while the full coalition recovers `K_u`.

Let `Q^par_infinity` be the iid fair-sign law on `I_q`.  Under that law the
remote parities in (2.1) are iid fair, and the complete parities are iid
fair conditionally on the shared sign `X_u`.  Hence both empirical averages
in (2.4) are zero `Q^par_infinity`-almost surely.

There are only countably many cells and finite axis sets.  Intersecting the
simultaneous strong-law events gives one Borel event `B_par` satisfying

```text
P^par_infinity(B_par)=1,
Q^par_infinity(B_par)=0.                                  (2.7)
```

In particular, imposing the singular empirical support in every row,
column, and finite-axis orientation does not thicken the carrier.  It stays
product-null.

As in R-133, if `D` is any decoder defined on `B_par`, then for an arbitrary
Borel map `G` on the product-conull complement,

```text
D'(omega)=D(omega) on B_par,       D'(omega)=G(omega) off B_par
                                                                    (2.8)
```

has exactly the same value under `P^par_infinity` and arbitrary prescribed
behavior under `Q^par_infinity`.  Having many compatible orientations does
not change this representative fact.

## 3. A full-support nonmedial visible factor on the same inverse limit

The parity boundary in Sections 1--2 is useful for an exact simultaneous
tail calculation, but its hidden hard relation is affine XOR.  To ensure
that the visible static geometry does not accidentally impose mediality,
we now take an independent product with the R-109 coarse hidden-addition
field.

Set `q=3`, let `G=Z/12Z`, and let

```text
pi^(-1)(0)={1,4,6,7},
pi^(-1)(1)={0,9,10,11},
pi^(-1)(2)={2,3,5,8}.                                    (3.1)
```

Let

```text
J_2={0,1}^(N)
```

be the finite-support binary strings, and choose iid Haar variables
`(U_j)_(j in J_2)` in `G`.  For `i in I_3={0,1,2}^(N)`, define

```text
V_i=sum{U_j:
        j_n=i_n when i_n is 0 or 1,
        j_n is arbitrary when i_n=2,
        j_n=0 outside supp(i)},                              (3.2)
H_i=pi(V_i).                                                (3.3)
```

Every sum is finite.  On an axis line, the hidden values satisfy

```text
V_(u+2e_n)=V_u+V_(u+e_n).                                  (3.4)
```

For a finite axis set `A`, the cells indexed by `{0,1}^A` are the
independent visible leaves `pi(U_j)`.  The `0` and `1` slabs in any axis use
disjoint Haar leaf families, while the `2` slab is their group sum.  Since
`(a,b)->(a,a+b)` and its parastrophes preserve Haar product measure, every
proper family of the three slabs is a product of lower-dimensional copies.
All face restrictions and axis intersections are literal in the global
field (3.2).

The one-line visible law is the law of

```text
(pi(U),pi(V),pi(U+V))                                     (3.5)
```

for independent Haar `U,V`.  Every pair is independent uniform.  Its
conditional output table is

```text
K_00=(1/4,5/16,7/16)    K_01=(1/2,3/16,5/16)
K_02=(1/4,1/2,1/4)      K_10=K_01
K_11=(3/16,5/8,3/16)    K_12=(5/16,3/16,1/2)
K_20=K_02               K_21=K_12
K_22=(7/16,5/16,1/4).                                  (3.6)
```

Every entry is positive.  R-109 computes, on the input
`(a,b,c,d,z)=(0,0,1,1,0)`, the row-first and column-first fresh
compositions as

```text
671/2048                and                41/128,             (3.7)
```

with difference `15/2048`.

Now define the combined visible cell

```text
Y_u=(X_u,H_u) in A={+-1} x {0,1,2},                         (3.8)
```

using independent parity and hidden-addition fields.  Denote its law by
`P_infinity`, and let `Q_infinity` be iid uniform measure on `A^I_3`.

### Theorem 3.1 (all-orientation nonmedial stress model)

The law `P_infinity` has all four properties listed in Section 0.

#### Proof

Projective consistency, literal shared cells, proper-slab products, and iid
open cores hold in each independent factor and hence in their product.
Every axis line has the product of the noisy-parity law (1.10) and (3.5).
For `0<|b|<1`, both factors have strictly positive one-line density, so the
combined line law has strictly positive density on `A^3`.  Its every proper
marginal is product.

Strict positivity rules out deterministic common data.  Indeed, every
triple of atoms in `A^3` has positive probability.  Therefore if quotient
maps of the three coordinates obeyed a deterministic relation, every triple
of values in the three quotient supports would also occur; the relation can
hold only after one of the relevant quotient variables is constant.  In
particular the visible line is not the graph of a Latin operation and has
no nontrivial Latin quotient.

If its visible Markov kernel satisfied the fresh row/column medial identity,
projecting away the sign coordinate would give the same identity for the
factor kernel (3.6).  Equation (3.7) contradicts this.  Thus even stochastic
mediality fails.

Finally, the tail calculations (2.1)--(2.7) use only the sign coordinate.
Their simultaneous full-measure event lifts to an event `B` with

```text
P_infinity(B)=1,             Q_infinity(B)=0.                 (3.9)
```

The hidden-addition coordinate neither changes the recovery nor supplies a
product-positive representative.  Proper-star privacy also survives by
independence of the two factors.  QED.

The model is stronger than a collection of unrelated row counterexamples:
one countable field realizes every finite row/column/higher-axis cube, all
face intersections, all proper slab products, all empirical star supports,
and one fixed nonmedial visible line channel simultaneously.

## 4. Why the actual ordered-grid tag is still different

Let `P_A` be the law of a finite-axis cube in Theorem 3.1 and take iid
copies of the entire cube at ordinary times `t in Z`.  The resulting
diagonal system is Bernoulli.  Hence for every pairwise-separated integer
triple `p_0(m),p_1(m),p_2(m)`,

```text
Law_(P_A)((S_A^(p_i(m))z)_(i=0,1,2))
      -> P_A^tensor 3.                                      (4.1)
```

The prescribed cube on one additional static axis is not `P_A^tensor 3`:
an axis line has the nonproduct law of Theorem 3.1.  Thus (4.1) fails the
R-109 identity

```text
eta_(d+1)=cluster_m (Gamma_m^(d))_*eta_d                    (4.2)
```

along the same marked sequence for the preceding diagonal system.

There are two related provenance cautions.

1. The global static construction makes all face selections commute as
   point maps.  In an ordered sum-grid limit, the cells `(i,0)` and `(0,i)`
   arise from different orders of weak limits; identifying them is itself
   an unproved limit exchange.  A static model may consistently impose this
   stronger symmetry without making it available dynamically.
2. Finite permutations of the countably many tensor axes are independent
   symmetries of the static field.  They are not powers of one fixed
   infinite-order automorphism acting on one distinguished source copy.
   The iid-time lift makes this failure visible through (4.1).

Therefore Theorem 3.1 blocks only the proposed promotion from simultaneous
support/face identities to a product-positive Latin or medial structure.
It leaves open a mechanism using the literal fixed-source cyclic equation
(4.2).

## 5. Quantifier and circularity audit

1. **All orientations at once.**  The index set `I_3` is countable.  One
   intersection handles every cell, every finite used-axis set, every fresh
   axis star, and every finite face.  No orientation-dependent subsequence
   is selected.
2. **Ordinary empirical limits.**  Equations (2.4) are ordinary strong-law
   limits over the first `N` fresh axes.  They are not Cesaro statements in
   the original time variable and are used only inside the static stress
   model.
3. **Proper coalitions.**  Proposition 2.1 treats all replicas of every
   proper set of remote roles, not merely one finite arm.  Proposition 1.1
   treats every proper slab family, not only individual cells.
4. **Product carrier.**  The separating event in (3.9) is explicitly
   `Q_infinity`-null.  No equality on it is evaluated as an
   `L^0(Q_infinity)` identity.
5. **No hidden Latin inference.**  Although the parity boundary itself is
   affine, the combined visible line has full support, no deterministic
   quotient relation, and an explicitly nonmedial channel.  Tail recovery
   of the affine boundary remains confined to the product-null carrier.
6. **No multistochastic decomposition.**  No convex decomposition into
   Latin hypercubes is used.  The nonmedial factor is the explicit coarse
   hidden-addition table (3.6).
7. **No claimed `Z` counterexample.**  The Bernoulli lift calculation
   (4.1) records exactly why the model is not a separated off-diagonal
   hierarchy of one mixing generator.

The strongest conclusion is Theorem 3.1: even the simultaneous intersection
of every finite-axis empirical support, with iid proper cores and literal
shared cells, need not yield a product-positive decoder domain or any
visible Latin/medial operation.  A continuation must use the dynamic
same-sequence fixed-source identity (4.2), not another static orientation or
support compatibility.
