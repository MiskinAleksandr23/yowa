# R-424 — interaction cohomology, bar primitives, and the separated Rajchman boundary

**Status:** completed/registered obstruction audit (2026-07-15 UTC).

## 0. Verdict

The cohomological-dimension-one route does not by itself lower a
least-order interaction.  There is, however, a precise conditional proof
mechanism, and its failure can be located exactly.

Let `r>=3`, put `q=r-1`, and let `f_0,...,f_q` be fixed bounded centered
observables.  Their homogeneous top-cumulant array

```text
K(n_0,...,n_q)=kappa(U^(n_0)f_0,...,U^(n_q)f_q)          (0.1)
```

is a bounded diagonally invariant scalar `q`-cochain on `Z`.  If `d` is the
homogeneous bar coboundary and `s` is contraction by a translation-invariant
mean, then

```text
d s+s d=I,                  sK=0,                  K=s(dK).  (0.2)
```

The equality `sK=0` is a genuine use of twofold mixing: with all other
times fixed, the first centered role goes to infinity and the cumulant
tends to zero.  Consequently either of the following extra assertions
would prove order-`r` mixing for this tuple:

```text
dK=0;

or, more generally, dK is separated-Rajchman.             (0.3)
```

The second assertion is not a weaker induction hypothesis.  The separated
Rajchman cochains form a subcomplex preserved by `s`, and (0.2) proves

```text
K is separated-Rajchman  iff  dK is separated-Rajchman.   (0.4)
```

Thus the exact amenable homotopy transfers the unknown top defect to its
next bar coboundary; it does not turn it into a proper-order correlation.
The array (0.1) is not a cocycle.  Its bar coboundary is an alternating sum
of top `r`-cumulants on the `r`-faces of an `(r+1)`-point configuration.
Lower-order mixing controls none of those faces.

There are three independent degree/topology obstructions.

1. Naturally, `K` is a fixed vector in the dual configuration module
   `l^infinity(Z^r)` under common translation, hence a degree-zero class.
   Encoding the `r-1` relative gaps as bar variables changes notation, not
   this natural degree.
2. Ordinary `H^q(Z,M)=0` is algebraic and supplies no bounded primitive.
   Amenable bounded-cohomology vanishing supplies a bounded primitive only
   for a genuine cocycle in an appropriate dual module.  Boundedness is
   still insufficient: a fixed bounded primitive can have sparse spikes on
   separated tuples.  What the induction needs is one fixed primitive in
   the **sup-norm closed separated-Rajchman subspace**, or a uniform
   sup-norm approximation by fixed proper-order correlations.
3. Genuine cup-product cocycles can be made from orbit differences, but
   their explicit bar primitives retain all `r` tensor factors.  Bar degree
   drops by one while statistical arity does not.

The relative configuration group is `Z^(r-1)`, not one copy of `Z`.
The exact mixed-root coboundary already available there has bounded
potentials, root-box telescopes, and zero Følner mean, yet admits isolated
spikes on fully separated arithmetic rows.  This is the direct `Z^d`
counterstress to confusing a coboundary with pointwise decay.

Finally, finite cyclic one-`T` noisy-parity models show at every arity that
the top cumulant array need not satisfy the bar cocycle identity, even when
every proper marginal of the marked row is product.  Over
the reals finite cyclic groups have vanishing positive-degree cohomology as
well.  A fixed all-orders-mixing regenerative process gives the complementary
stress: every proper row cumulant is exactly zero and every prescribed top
row cumulant can be nonzero, but those coefficients tend to zero.  Hence a
successful proof must use cross-row consistency strongly enough to obtain a
separated-Rajchman primitive; no rowwise cohomological identity supplies it.

No unrestricted multiple-mixing conclusion is claimed.

---

## 1. Least-order arrays and the topology required by arbitrary tuples

Let `(X,B,mu,T)` be an invertible probability-preserving system and

```text
U^n f=f o T^n,                 n in Z.                  (1.1)
```

Suppose `T` is mixing at every order below `r`, where `r>=3`, and set
`q=r-1`.  For fixed real centered `f_0,...,f_q in L^infinity(mu)`, define
`K` by (0.1).  The moment array can be used instead; at a least failed order
it differs from the cumulant array by `o(1)` on separated tuples.

If `Pi_r` is the partition lattice, then

```text
|K(n_0,...,n_q)|
 <=C_r product_i||f_i||_infinity,
C_r=sum_(pi in Pi_r)(|pi|-1)!.                          (1.2)
```

Common translation invariance is exact:

```text
K(n_0+a,...,n_q+a)=K(n_0,...,n_q).                      (1.3)
```

For a tuple `n=(n_0,...,n_q)`, put

```text
sep(n)=min_(i!=j)|n_i-n_j|.                             (1.4)
```

Define the separated-Rajchman space

```text
J^q={F in C_b^q(Z;R):
       lim_(R->infinity) sup_(sep(n)>=R)|F(n)|=0},       (1.5)
```

where `C_b^q(Z;R)` denotes the bounded homogeneous diagonally invariant
scalar `q`-cochains with their sup norm.  This is the correct tail space:
ordinary `c_0` on all relative configurations would incorrectly demand
decay along collision tubes.

The space `J^q` is norm closed.  Moreover, for a fixed array, membership in
`J^q` is equivalent to decay along **every** pairwise-separated sequence.
Indeed, failure of the uniform tail in (1.5) selects a sequence with
`sep(n^(m))>=m` and values bounded away from zero.  Thus the sup-norm
topology in (1.5) loses none of the ordinary arbitrary-sequence quantifier.

At a least failed order, order-`r` mixing is equivalent to `K in J^q` for
every fixed centered tuple.  Every proper cumulant is already in its
corresponding separated-Rajchman space by the induction hypothesis.

### 1.1 The natural coefficient module puts the defect in degree zero

Before path coordinates are chosen, the natural coefficient module is

```text
M_r=l^infinity(Z^r)=(l^1(Z^r))^*,
(a.F)(n_0,...,n_(r-1))=F(n_0-a,...,n_(r-1)-a).          (1.6)
```

It has the sup norm, its canonical weak-star topology, and an isometric
weak-star continuous `Z`-action.  Stationarity says precisely

```text
K in M_r^Z=H^0(Z,M_r).                                  (1.7)
```

After quotienting common translations, `M_r^Z` is identified with bounded
arrays on

```text
Lambda_r=Z^r/Z(1,...,1) isomorphic to Z^(r-1).           (1.8)
```

A bad defect is a nonzero invariant vector in the quotient by the
separated-Rajchman subspace.  Vanishing of positive-degree cohomology does
not annihilate `H^0`.

This degree audit is not cosmetic.  Treating the `r-1` gaps as the arguments
of a scalar bar cochain is useful and will be done below, but the cocycle
identity must then be proved.  Stationarity supplies only equivariance
(1.3), not that identity.

---

## 2. Exact bar formulas: the top array is not a cocycle

For a left `Z`-module `M`, the inhomogeneous coboundary is

```text
(delta c)(g_1,...,g_(p+1))
 =g_1.c(g_2,...,g_(p+1))
  +sum_(i=1)^p(-1)^i
      c(g_1,...,g_i+g_(i+1),...,g_(p+1))
  +(-1)^(p+1)c(g_1,...,g_p).                            (2.1)
```

For trivial scalar coefficients the first action is trivial.  Normalize a
time path by

```text
s_0=0,                 s_j=g_1+...+g_j,
k(g_1,...,g_q)=K(s_0,...,s_q).                          (2.2)
```

Then the literal identity is

```text
(delta k)(g_1,...,g_(q+1))
 =k(g_2,...,g_(q+1))
  +sum_(i=1)^q(-1)^i
      k(g_1,...,g_i+g_(i+1),...,g_(q+1))
  +(-1)^(q+1)k(g_1,...,g_q).                            (2.3)
```

Each term is still an `r`-fold cumulant.  Geometrically the terms are the
`r`-vertex faces of the `(r+1)` path vertices
`0,s_1,...,s_(q+1)`, translated so their first vertex is zero.  Merging two
adjacent gaps deletes their common vertex.  If the original vertices are
pairwise `R`-separated, every face remains pairwise `R`-separated.

At `r=3`, (2.3) reads

```text
(delta k)(a,b,c)
 =k(b,c)-k(a+b,c)+k(a,b+c)-k(a,b).                      (2.4)
```

It is an alternating sum of four third cumulants, not a sum of covariances.
No term is licensed by twofold mixing when all three of its vertices move.

Equivalently, in homogeneous coordinates,

```text
(dF)(n_0,...,n_(p+1))
 =sum_(j=0)^(p+1)(-1)^j
      F(n_0,...,hat(n_j),...,n_(p+1)).                  (2.5)
```

The homogeneous and inhomogeneous complexes are isomorphic, and `d^2=0`.
Equation (2.5) is especially transparent for the same observable in every
role.  With different role observables, deleting a vertex also shifts the
assignment of the fixed role labels after the deletion.  That makes a
cocycle identity still less automatic; it never improves it.

Lower-order mixing says that every **proper cumulant inside one face**
vanishes asymptotically.  It gives no cancellation among the top cumulants
of different faces in (2.3) or (2.5).

---

## 3. The invariant-mean homotopy and the exact conditional proof

Fix a translation-invariant positive mean `m` on `l^infinity(Z)`.  For a
bounded homogeneous scalar `p`-cochain with `p>=1`, define

```text
(sF)(n_0,...,n_(p-1))=m_x F(x,n_0,...,n_(p-1)).          (3.1)
```

Translation invariance of `m` and diagonal invariance of `F` show that
`sF` is again a homogeneous cochain.  Direct expansion gives the exact
contracting identity

```text
d s+s d=I.                                               (3.2)
```

Indeed, in `(sdF)(n_0,...,n_p)` the face omitting `x` is
`F(n_0,...,n_p)`, while every other face cancels the corresponding term of
`dsF` with the opposite sign.  Also

```text
||sF||_infinity<=||F||_infinity.                         (3.3)
```

This is the scalar form of amenable bounded-cohomology contraction.  For a
dual Banach module `E^*`, the vector-valued mean is defined by pairing with
`E`; the same formula and norm bound hold.

### Lemma 3.1 (the homotopy preserves the separated-Rajchman complex)

For every `p>=1`,

```text
s(J^p) subset J^(p-1),             d(J^p) subset J^(p+1). (3.4)
```

#### Proof

The second inclusion follows because every face of an `R`-separated tuple
is `R`-separated.  For the first, fix an `R`-separated tuple
`n_0,...,n_(p-1)`.  The exceptional integers `x` lying within distance `R`
of one of these vertices form a finite set.  Every invariant mean gives
that set mass zero.  Outside it, the full tuple
`x,n_0,...,n_(p-1)` is `R`-separated.  Apply positivity of the mean and then
let `R` tend to infinity.  QED.

### Lemma 3.2 (twofold mixing kills the mean primitive)

For the cumulant array `K` in (0.1),

```text
sK=0.                                                    (3.5)
```

#### Proof

Fix `n_0,...,n_(q-1)`.  In every partition term defining

```text
kappa(U^x f_0,U^(n_0)f_1,...,U^(n_(q-1))f_q),           (3.6)
```

consider the block containing the first role.  If it is a singleton, its
moment is `int f_0=0`.  Otherwise its moment is

```text
int U^x f_0 . H dmu                                    (3.7)
```

for one fixed bounded product `H`; twofold mixing sends (3.7) to zero as
`|x|->infinity`.  All other block moments are fixed and bounded.  Hence
(3.6) is a `c_0(Z)` function of `x`.  Every invariant mean vanishes on
`c_0(Z)`, proving (3.5).  QED.

The same proof for the centered top moment is even shorter.

### Theorem 3.3 (exact bar criterion)

For every fixed centered tuple in a twofold mixing system,

```text
K=s(dK),                                                 (3.8)

K in J^q       iff       dK in J^(q+1).                 (3.9)
```

In particular, the exact cocycle identity `dK=0` forces `K=0` pointwise.

#### Proof

Equations (3.2) and (3.5) give (3.8).  If `dK in J^(q+1)`, Lemma 3.1 and
(3.8) give `K in J^q`.  The converse is the second inclusion in (3.4).
QED.

This is an actual proof mechanism, but (3.9) identifies its price exactly:
proving that `K` is an asymptotic bar cocycle is equivalent to proving the
desired separated decay.  Cohomological dimension does not supply
`dK in J^(q+1)` because it only applies after `dK=0` has been established.

### 3.1 The primitive that would genuinely close the induction

Suppose instead one could prove, for every fixed tuple,

```text
k=delta b+e,
b in J^(q-1),                 e in J^q.                 (3.10)
```

Then `k in J^q` because `J` is a subcomplex.  A sufficient dynamical form
of (3.10) is:

1. `b` is one fixed cochain depending on `T,f_0,...,f_q`, not a new
   primitive selected for each bad row;
2. `b` is a finite sum, or a **sup-norm** limit, of correlation/cumulant
   arrays of at most `r-1` fixed bounded observables; and
3. all padding, face, and coefficient maps preserve the separated tail.

The least-order hypothesis would then put `b` in `J^(q-1)`.  This is the
precise meaning of a fixed lower-order Rajchman primitive.

A pointwise, weak-star, or row-dependent representation is not enough.
On the relative lattice, finitely supported arrays lie in `J` and are
weak-star dense in `l^infinity`; hence `J` is not weak-star closed.  Only
sup-norm control preserves the quantifier over all moving separated rows.

---

## 4. What `cd(Z)=1` and amenable bounded cohomology actually give

Let `Z=<t>` and let `M` be an algebraic left module.  The length-one free
resolution

```text
0 -> R[Z] --(t-1)--> R[Z] --epsilon--> R ->0           (4.1)
```

gives

```text
0 -> M --(t-I)--> M ->0,
H^p(Z,M)=0                         for p>=2.             (4.2)
```

For a discrete group there is no continuity restriction on the arguments
of an ordinary cochain.  Nevertheless (4.2) is algebraic: it does not say
that a bounded bar cocycle has a bounded primitive, nor that a primitive
has a separated tail.

The comparison of a marked edge `t^n-1` with the unit edge is already

```text
t^n-1=(t-1)D_n,
D_n=1+t+...+t^(n-1)                         (n>0),       (4.3)
```

with the analogous negatively oriented sum for `n<0`.  In `l^1(Z)` and in
`L^infinity(T)` one has `||D_n||=|n|`; in `L^2(T)`,
`||D_n||_2=sqrt(|n|)`.  Thus the ordinary cyclic contraction is nonuniform
on moving gaps.  R-386 proves the corresponding normal/cb and Koopman
inverse obstructions in full.

If `M=E^*` is a dual Banach `Z`-module with an isometric weak-star
continuous action, amenability gives

```text
H_b^p(Z,E^*)=0                         for p>=1.         (4.4)
```

The mean homotopy (3.1), interpreted weak-star by pairing with `E`, is the
relevant contraction.  Thus a bounded cocycle has a fixed bounded
primitive.  Nothing in (4.4) says that this primitive:

- is a proper-statistical-arity correlation;
- lies in `J` rather than merely in `l^infinity`;
- is normal or support preserving in a crossed-product realization; or
- is a norm limit, rather than a weak-star construction, of fixed
  lower-order coefficients.

The quotient by the separated-Rajchman subspace has no natural dual-module
advantage: that subspace is norm closed but weak-star dense on the relative
lattice.  The standard dual-coefficient vanishing theorem therefore cannot
be invoked as a black box to manufacture a Rajchman lift.

### Proposition 4.1 (a bounded primitive can have separated spikes)

There is a fixed bounded scalar `2`-cocycle on `Z`, with a fixed bounded
primitive, which is nonzero on a fully separated sequence.

#### Proof

Choose positive integers `M_k->infinity` with `2M_k` outside
`S={M_j:j>=1}` and put `b(n)=1_S(n)`.  For trivial scalar coefficients,

```text
c(a,b)=(delta b)(a,b)=b(b)-b(a+b)+b(a).                 (4.5)
```

Then `delta c=0`, `||b||_infinity=1`, and

```text
c(M_k,M_k)=2,                                           (4.6)
```

while the path vertices `0,M_k,2M_k` are pairwise separated.  The
primitive is not Rajchman since `b(M_k)=1`.  QED.

The same construction works in every degree `q>=2`.  Choose positive
integers `a_1,...,a_q` so that the `q+1` bar face words

```text
(a_2,...,a_q),
(a_1,...,a_i+a_(i+1),...,a_q)          (1<=i<q),
(a_1,...,a_(q-1))                                      (4.7)
```

are distinct.  Choose a lacunary sequence `M_k` avoiding all cross-scale
equalities among these finitely many patterns, and let a bounded
`(q-1)`-cochain be the indicator of the last-face patterns
`M_k(a_1,...,a_(q-1))`.  Its coboundary is a bounded `q`-cocycle taking the
value `(-1)^q` on `M_k(a_1,...,a_q)`.  All partial-sum vertices separate at
scale `M_k`.

Therefore even **exact cocycle + fixed bounded primitive** is insufficient
for all orders.  The extra property required in (3.10) is precisely the
separated-Rajchman/lower-statistical-arity property.

---

## 5. Genuine cup-product cocycles do not lower statistical arity

There is a natural way to manufacture actual orbit cocycles, but it makes
the degree/arity mismatch explicit.  Put `E=L^infinity(mu)` with its norm
and Koopman action, and define

```text
beta_f(n)=U^n f-f.                                      (5.1)
```

Then

```text
beta_f(n+m)=beta_f(n)+U^n beta_f(m),                    (5.2)
```

so `beta_f` is a bounded `1`-cocycle (indeed a `1`-coboundary).  Give the
projective tensor product `E^(tensor_pi r)` the diagonal action.  With
`s_j=g_1+...+g_j`, the cup product

```text
B_r(g_1,...,g_r)
 =beta_(f_0)(g_1)
    tensor U^(s_1)beta_(f_1)(g_2)
    tensor ...
    tensor U^(s_(r-1))beta_(f_(r-1))(g_r)               (5.3)
```

is a bounded `r`-cocycle.  It has the explicit bounded primitive

```text
A_(r-1)(g_1,...,g_(r-1))
 =f_0
    tensor beta_(f_1)(g_1)
    tensor U^(s_1)beta_(f_2)(g_2)
    tensor ...
    tensor U^(s_(r-2))beta_(f_(r-1))(g_(r-1)),           (5.4)

delta A_(r-1)=B_r.                                      (5.5)
```

Equation (5.5) follows either by direct expansion or by the cup-product
Leibniz rule, since `delta f_0=beta_(f_0)` and all later factors are
cocycles.  Moreover,

```text
||A_(r-1)||_infinity
 <=2^(r-1) product_i||f_i||_infinity.                   (5.6)
```

The moment and cumulant are bounded invariant `r`-linear functionals on
this projective tensor product.  Applying either functional to (5.5)
therefore gives an exact scalar bar coboundary identity.  Its left side is
a full cubical difference of `r`-point correlations.  Its primitive (5.4)
still contains every one of the `r` observables.  Only bar degree has
dropped; statistical arity has not.

Inserting an anchored `f_0` before only `r-1` difference cocycles gives
(5.4), not a cocycle: its failure to be a cocycle is exactly the full
`r`-fold difference (5.3).  Thus the genuine cup-product construction
reproduces the known mixed-difference telescope and supplies no proper
cumulant.

This also explains why replacing `E^(tensor_pi r)` by a dual envelope does
not help.  Bounded-cohomology vanishing can alter the primitive inside the
same coefficient module, but it has no canonical operation deleting a
tensor role.  Marginalizing one role deletes the pure top interaction
itself, since every proper marginal of a least-order connected defect is
zero.

---

## 6. The relative `Z^(r-1)` configuration and its exact bounded coboundary

The physical relative-time lattice is

```text
Lambda=Z^r/Z(1,...,1) isomorphic to Z^d,      d=r-1,
rho_i=[e_i],                       sum_i rho_i=0.         (6.1)
```

Normalize the zeroth time to zero.  Then one may take

```text
rho_0=-(1,...,1),             rho_i=e_i  (1<=i<=d).      (6.2)
```

If `h_i=(I-U)g_i` and

```text
A_g([t])=int product_i U^(t_i)g_i dmu,                  (6.3)
```

the exact mixed-root identity is

```text
C_h=PA_g,
P=product_(i=0)^(r-1)(I-tau_(rho_i)).                   (6.4)
```

Every bounded centered observable is a uniform-`L^infinity`-controlled
`L^2` limit of such coboundaries, so actual top arrays are sup-norm limits
of arrays of the form (6.4).  For

```text
S_(N,i)=sum_(k=0)^(N-1)tau_(k rho_i),                   (6.5)
```

commutativity gives the exact root-box telescope

```text
sum_(0<=k_i<N) C_h(x+sum_i k_i rho_i)
 =product_i(I-tau_(N rho_i))A_g(x).                     (6.6)
```

Thus the normalized root-box average is bounded by
`2^r||A_g||_infinity/N^r`.  This is uniform Cesaro cancellation, not
ordinary pointwise cancellation.

There are two cohomological warnings here.

1. `cd(Z^d)=d`, and for trivial real coefficients
   `H^d(Z^d,R)` is the nonzero top exterior class.  Applying `cd(Z)=1`
   separately to each coordinate does not collapse the total complex; a
   product of degree-one directions has total degree `d`.
2. The particular array (6.4) is already exact in the Koszul sense.  For
   example, factor one root difference:

   ```text
   C_h=(I-tau_(e_1))D,
   D=product_(i!=1)(I-tau_(rho_i))A_g.                  (6.7)
   ```

   Hence it is a top divergence with a bounded potential.  Exactness still
   does not imply that the potential is separated-Rajchman.

This limitation is sharp.  Let `v=(1,2,...,d)`, choose superlacunary
`M_k`, put `S={M_kv}`, and take `A=1_S`.  Then `B=PA` has, after a fixed
root offset, nonzero values on the fully separated arithmetic configurations

```text
(0,M_k,2M_k,...,dM_k),                                  (6.8)
```

while every fixed root line and every fixed-width collision tube is
eventually zero.  It obeys (6.6), has zero uniform Følner mean, and can be
chosen weakly almost periodic as in R-052.  Thus even bounded potential,
all root-face boundary limits, WAP, and exact multivariate coboundary
identities do not force decay on an isolated separated row.

R-386 gives the complementary marked-group explanation.  A moving family
of `d` long powers of one generator can converge locally to genuinely
`d`-dimensional marked geometry.  The `Z` contraction distinguishes it
only by traversing a relation whose word length diverges, exactly the
Dirichlet cost (4.3).  The scalar argument above shows that even a norm-one
amenable mean does not repair the missing Rajchman/fixed-arity property.

---

## 7. Parity and regenerative stress tests

### 7.1 Pure top laws

For fair signs `Y_1,...,Y_r` and `theta in [-1,1]`, the law

```text
P(Y=y)=2^(-r)(1+theta product_i y_i)                    (7.1)
```

has product law on every proper coordinate set and

```text
E product_iY_i=kappa(Y_1,...,Y_r)=theta.                (7.2)
```

Thus no identity or estimate which constructs the top scalar from only the
proper cumulants of that same row can hold.  The next two tests distinguish
algebraic orbit provenance from asymptotic mixing provenance.

### 7.2 Finite cyclic one-`T` test: the bar cocycle identity is false

Fix `r>=3` and choose `r+1` distinct integers

```text
v_0<...<v_r.                                             (7.3)
```

Mark one `r`-face by choosing an interior index `1<=j<=r-1`, say

```text
S={v_0,...,hat(v_j),...,v_r}.                            (7.4)
```

The finite polynomial-quotient construction of R-421 gives a finite
probability-preserving permutation `T` and one fair sign observable `f`
such that on the whole interval `[v_0,v_r]` the only nonconstant Walsh
coefficient is `theta!=0` on `S`.  Consequently, for the homogeneous
cochain

```text
F(n_0,...,n_(r-1))
 =kappa(U^(n_0)f,...,U^(n_(r-1))f),                     (7.5)
```

one has

```text
(dF)(v_0,...,v_r)=(-1)^j theta !=0.                     (7.6)
```

Every other `r`-face in (7.6) is product.  Every family of fewer than `r`
coordinates, and every coordinate family omitting at least one site of
`S`, is product.  This is a direct all-arity counterexample to an algebraic
bar-cocycle identity for top correlations.

Let `L` be the finite order of `T`.  Replacing

```text
v_i by v_i+i mL                                         (7.7)
```

does not change any orbit read, while all pairwise differences tend to
infinity.  Hence one fixed finite one-`T` system has the same nonzero value
in (7.6) on fully separated `(r+1)`-tuples.  It is not mixing, and so is not
a counterexample to the target theorem.  Its role is algebraic: no identity
following only from being powers of one transformation, the bar formulas,
and proper-face product laws can force `dF=0`.

This test also removes a possible misunderstanding about cohomological
dimension.  Over `R`, every positive-degree cohomology group of the finite
cyclic quotient vanishes by averaging, and its bounded and ordinary
cochains coincide.  The top parity coefficient survives because it is not
a cocycle class in that complex (and naturally is a degree-zero invariant),
not because finite cyclic cohomology has retained a hidden class.

### 7.3 Fixed mixing regenerative test: rowwise lower data remain blind

Fix any sequence of distinct normalized separated shapes

```text
S_m={0=s_(m,1)<...<s_(m,r)},
min_(i!=j)|s_(m,i)-s_(m,j)| ->infinity.                 (7.8)
```

The stationary hyperedge-renewal construction of R-419 gives one fixed
stationary sign process, with one shift and one coordinate observable, such
that:

- the shift is absolutely regular and mixing of every finite order;
- every set of fewer than `r` distinct sites is iid fair; and
- the law on `S_m` is (7.1) with

  ```text
  theta=a_m=theta_m q_m/bar L !=0,        a_m->0.        (7.9)
  ```

Thus every proper cumulant on every selected row is exactly zero while the
top cumulant is nonzero.  This remains true for classical, free, Boolean,
and monotone top cumulants.  It rules out a pointwise construction of a
primitive from the proper data of the same row even under a fixed
all-orders-mixing `T`.

The decay in (7.9) is essential and consistent with multiple mixing.  It
shows exactly what a valid cohomological proof would have to exploit:
cross-row consistency sufficient to place one fixed primitive in `J`, not
a finite identity evaluated separately on each row.

The two provenance stresses can be summarized as follows.

| Stress | One fixed `T,f` | Proper row laws | Top coefficient | Mixing |
|---|---:|---:|---:|---:|
| finite cyclic parity | yes | product | fixed nonzero | no |
| regenerative noisy parity | yes | product | nonzero, tends to zero | all orders |

Neither is a counterexample to Rokhlin's problem.  Together they separate
the purely algebraic gap from the required asymptotic uniformity.

---

## 8. Signed tuples, all orders, and the exact frontier

No positive-time assumption occurred in the bar calculation.  Given an
arbitrary signed tuple `n_0,...,n_q`, keep the original role order and set
`g_i=n_i-n_(i-1)`.  Pairwise separation is exactly separation of the
partial-sum vertices in (2.2).  Every bar face deletes one vertex and hence
preserves the separation lower bound.  Therefore Lemmas 3.1--3.2 and
Theorem 3.3 apply verbatim to signed configurations.

If an ordered positive-gap presentation is preferred, any bad sequence has
a subsequence with one fixed permutation of its times.  Permute each
function together with its time and translate the first time to zero.  The
adjacent gaps are then positive and tend to infinity.  Proving decay on
every fixed order type proves decay on the original sequence, since a bad
sequence would otherwise have a bad fixed-order subsequence.

The degree ledger is uniform in arity:

```text
statistical arity r>=3          <-> scalar bar degree q=r-1>=2;
cd(Z)=1 applies only after      dK=0 has been proved;
amenable contraction gives     K=s(dK), not a proper cumulant;
lower-order descent requires   a fixed b in J^(r-2).     (8.1)
```

At `r=2`, the bar degree is one and `H^q=0` for `q>=2` is irrelevant; this
is the base mixing hypothesis.  For every `r>=3`, the finite cyclic and
bounded-coboundary stresses above are available.  No parity distinction,
choice of signs, or collision convention repairs the mechanism.

The strongest rigorous conclusion of this route is therefore:

> **Conditional descent criterion.**  Order-`r` mixing follows if the
> top cumulant cochain admits, modulo a separated-Rajchman error, one fixed
> separated-Rajchman bar primitive.  It is enough that this primitive be a
> sup-norm limit of fixed proper-order correlation cochains.  Ordinary
> `cd(Z)=1` gives an algebraic primitive only for a cocycle; amenability gives
> a bounded primitive only for a bounded cocycle in the named dual module;
> neither theorem supplies the cocycle identity, lowers statistical arity,
> or puts the primitive in the separated-Rajchman subspace.

By (3.9), the apparently weaker proposal to prove only that the top array is
an asymptotic bar cocycle is already equivalent to the order-`r` conclusion.
By Proposition 4.1, replacing Rajchman by bounded is false even for exact
cocycles.  By (7.6), the needed cocycle identity is not a universal
one-generator orbit identity.  The first unresolved input would therefore
have to be a new graph-origin/cross-row theorem producing the fixed
Rajchman primitive; no such theorem is obtained here.
