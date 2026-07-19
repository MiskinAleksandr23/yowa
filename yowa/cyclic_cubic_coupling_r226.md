# R-226: ordered orbit cubes, internal cyclicity, and a finite-field stress

## 0. Exact outcome

Let `r>=3`, put `s=r-1`, and start at a least failed order.  Thus, after
normalizing one time to zero and passing to a subsequence,

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
Law((T^(p_i(m))x)_(i<r)) -> lambda,                    (0.1)
```

where every proper marginal of `lambda` is product and `lambda` is allowed
to be nonproduct.

There are three conclusions.

1. All finite ordered sum-grid limits can be constructed simultaneously on
   one Ramsey-superdissociated subsequence.  They form an `S_d`-covariant
   *family indexed by orders of the axes*, not one exchangeable cubic
   coupling.  The proper-slab recursion is attached to the first axis in
   the chosen nested-limit order.  Permuting axes also permutes the order of
   the weak limits.  No Fubini identity equating the resulting measures is
   supplied by qualitative mixing.  A simultaneous Ramsey limit has the
   opposite problem: it retains the finite commutative sum geometry but
   lower-order mixing gives no estimate uniform in the other moving scales,
   so the proper-slab product law cannot be imported into that limit.
2. The literal one-orbit assertion has a precise surviving form in an
   ultrapower: all face maps are **internal hyperpowers** of one
   automorphism.  They commute, but an infinite hyperpower is not a standard
   integer power.  Standard cyclic-orbit membership is not a closed axiom
   of a coupling.  This is the exact point at which a proposed
   compact/nil-factor descent loses the original `Z`-action.
3. This loss is sharp.  For every finite depth `D` and every `0<rho<1`
   there is one finite-field algebraic `Z`-system, one scalar observable,
   and `D` rows of integer powers of its single generator whose entire
   sum-grid law is the soft tensor-parity tower

   ```text
   zeta_d = Law(H_alpha Z_alpha : alpha in [r]^d),
   1<=d<=D.                                             (0.2)
   ```

   Here `H` is Haar on `W^(tensor d)`,
   `W={x in F_2^r:sum_i x_i=0}`, and the `Z_alpha` are iid signs of mean
   `rho^(1/r)`.  Every proper family of slabs is a product, all axis and
   role permutations are exact, every axis line has the soft parity law
   `2^(-r)(1+rho product_i x_i)`, and all cells are literal powers of the
   same transformation.  The integer representatives can be made as
   separated and finitely superdissociated as desired.

The hard tower is an exact `r`-ary face-conditional-independent coupling.
Nevertheless every ordinary binary subcube is product.  The soft tower,
which is the relevant interior regime, fails adjacent-face conditional
independence by the exact identity

```text
E(RC)=rho^(2-2/r) != rho^2.                             (0.3)
```

Thus ordinary cubic-coupling/nilspace classification either sees only the
product binary cubes, or requires a conditional-independence axiom which
the soft off-diagonal package has not supplied.

Finally the finite-field models can be replaced by rare-reset finite-state
Markov chains.  Every approximating shift is then mixing of all orders.
The reset probability is chosen smaller than the reciprocal square of the
diameter of the requested sum grid, so its grid law converges in total
variation to the exact algebraic law.  Every fixed standard-time window is
Bernoulli, while all nonproduct cube laws persist at internal hyperinteger
powers.  Thus algebraic structure in every finite cyclic approximation
need not descend when the mixing rates are nonuniform.

This is a realizable algebraic stress for the proposed cyclic-cubic route,
not a counterexample to multiple mixing: the exact finite algebraic models
have a periodic factor; their mixing rare-reset replacements and their
observables change with the requested depth; and the limit hyperpowers are
not standard powers of one fixed mixing automorphism.

---

## 1. A simultaneous superdissociated extraction

For distinct scale indices `m_1,...,m_d`, define the honest `X`-valued
sum grid

```text
G_d(m_1,...,m_d)(x)_alpha
 =T^(sum_(a=1)^d p_(alpha_a)(m_a))x,
alpha in [r]^d.                                        (1.1)
```

The order of the summands in (1.1) is immaterial at every finite stage.
The order in which weak limits are taken is not.

### Lemma 1.1 (Ramsey-superdissociated subsequence)

There is a subsequence `(m_k)` with the following simultaneous properties.

1. For every `d`, every permutation of `d` scale assignments, and every
   finite measurable partition of `X`, the coded laws of (1.1) have a
   limit as

   ```text
   k_1<...<k_d,       k_1->infinity.                    (1.2)
   ```

   The assertion holds simultaneously on a countable generating family of
   finite partitions and therefore determines limiting probability laws.
2. For every finite integer coefficient array `c_(a,i)`, the integer
   expression

   ```text
   L_c(k_1,...,k_d)
    =sum_(a=1)^d sum_(i<r)c_(a,i)p_i(m_(k_a))           (1.3)
   ```

   is, on the tail of increasing `d`-tuples, either one fixed integer or
   tends to infinity in absolute value uniformly in the tuple.

The fixed alternatives in (1.3) are the stable affine relation type of the
rows.  In particular the extraction does not silently discard relations
such as `p_2(m)=2p_1(m)+1`.

#### Proof

Represent the standard probability algebra by a countable dense Boolean
algebra.  For a fixed depth, permutation, finite list of Boolean tests, and
`epsilon>0`, color increasing finite subsets according to an
`epsilon`-net cell containing the corresponding finite vector of
probabilities.  Infinite Ramsey gives a homogeneous infinite subset.
Diagonalize over the countable list of depths, permutations, tests, and
positive rational `epsilon`.

For (1.3), for each coefficient array and each `M`, color a tuple according
to whether `L_c` lies in each of the finitely many singleton classes
`{-M},...,{M}` or outside `[-M,M]`.  Ramsey followed by a diagonalization in
`M` gives either one persistent singleton or uniform escape.  Intersect the
two nested extractions.  QED.

The adjective superdissociated below always means item 2, including its
stable-relation alternative.  Declaring every nonzero formal expression to
escape would incorrectly exclude arithmetic-progression rows.

---

## 2. All nested limits form an ordered family, not one cube coupling

Fix a nonprincipal ultrafilter `omega` on the extracted indices.  This is
only notation for compatible nested subsequences; every finite collection
of identities below can be obtained with ordinary subsequences on the
countable determining algebra.

Let `a=(a_1,...,a_d)` be an ordering of the axes.  Starting with
`eta_empty=mu`, successively add axis `a_j` by the graph map using the row
`p(m)` and take the `omega`-limit in that new scale.  Denote the resulting
law on `X^([r]^d)` by

```text
eta_d^a.
```

Equivalently, its cylinder integrals are the nested limits of (1.1), with
the `a_1` scale innermost and the `a_d` scale outermost.

### Proposition 2.1 (exact ordered-coupling axioms)

For every `d` and every axis order `a`:

1. `eta_d^a` is invariant under the diagonal action
   `T^(times [r]^d)`.
2. Every coordinate has law `mu`; every axis line has law `lambda`; and a
   coordinate face has the lower-dimensional law with the induced axis
   order.
3. For every proper `J proper [r]`, the family of `a_1`-slabs indexed by
   `J` has the product law

   ```text
   (eta_(d-1)^(a_2,...,a_d))^(tensor J).                (2.1)
   ```

4. Adding the last axis retains the full dynamic graph identity: for
   bounded `F_i` on the preceding grid,

   ```text
   int product_(i<r)F_i(z_i)d eta_d^a
    =lim_(m->omega) int product_(i<r)
       F_i(S_(d-1)^(p_i(m))z)d eta_(d-1)^(a_1,...,a_(d-1)),
                                                               (2.2)
   ```

   after the harmless coordinate reordering which puts `a_d` last.
5. If `sigma in S_d` permutes axes, then

   ```text
   sigma_* eta_d^(a_1,...,a_d)
      =eta_d^(sigma(a_1),...,sigma(a_d)).               (2.3)
   ```

#### Proof

Invariance and the face and line assertions follow directly from the graph
maps and (0.1).  At depth one, proper role families are product by
minimality of `r`.  Suppose (2.1) holds at depth `d-1`.  At a finite new
scale, the graph map acts separately and identically on every `a_1`-slab.
The source slabs in a proper family are independent, hence their images are
independent.  Each image converges to the same lower-dimensional ordered
law.  Finite products commute with weak limits, proving (2.1).  Formula
(2.2) is the definition.  Finally (2.3) is the literal commutativity of the
integer sum in (1.1), with the scale variables permuted together with the
axes.  QED.

### 2.1 The missing Fubini axiom

Equation (2.3) does **not** say

```text
sigma_*eta_d^a=eta_d^a.                                (2.4)
```

It identifies the left side with a coupling obtained in a different order
of weak limits.  Even for a bounded scalar array, the two iterated limits
of `1_(k<l)` are zero and one.  Superdissociation controls integer
collisions in (1.1); it gives no uniformity estimate which exchanges weak
limits of higher correlations.

There is an exact opposite construction.  Lemma 1.1 gives simultaneous
Ramsey limits along (1.2), and the finite sum geometry relates all axis
permutations.  But proving a proper-slab product in such a limit would
apply mixing of order `<r` to functions depending on all the other moving
scales.  Qualitative mixing is pointwise in fixed functions and supplies no
such uniform estimate.  Thus:

```text
nested limits:       proper-slab recursion, no Fubini symmetry;
simultaneous limit:  commutative finite geometry, no slab factorization.
                                                               (2.5)
```

Averaging the ordered measures over `S_d` creates an exchangeable measure,
but product and conditional-independence identities are nonlinear in the
measure and do not follow for that mixture.

Consequently Proposition 2.1 is an ordered pre-coupling.  Calling it a
cubic coupling would add precisely the unproved Fubini and
conditional-independence statements.

---

## 3. What survives of the one-cyclic-orbit origin

At every finite stage put

```text
V_(a,i,m)=T^(p_i(m_a)).                                 (3.1)
```

All maps in (3.1) commute and belong to the same cyclic group generated by
`T`.  In a metric ultrapower they become

```text
V_(a,i)=T^[p_i(m_a)],                                   (3.2)
```

where the exponent is a hyperinteger.  Equation (3.2) is the precise
cyclic axiom retained by the graph construction.

It is not standard cyclicity.  If `A` is nontrivial, `|q(m)|->infinity`,
and `N=[q(m)]`, then for every fixed `k in Z`, mixing gives

```text
d(T^N A,T^k A)
 =lim_(m->omega)mu(T^(q(m))A triangle T^kA)
 =2mu(A)(1-mu(A))>0.                                   (3.3)
```

Thus `T^N A` is not any standard orbit point of `A`.  The assertion
"there exists `k in Z` with `B=T^kA`" is a countable union of closed
conditions, not one closed probability-algebra predicate.  It is lost on
passing from finite graph joinings to a standard limiting coupling.

This distinction also defeats a direct nil-factor descent.  A compact
coordinate recovered from the family of hyperpower copies is a factor in
the enlarged/internal direction.  To contradict mixing one would need a
nonconstant projection of it to the original standard `T`-algebra.  That
projection is not supplied by (2.1)--(2.3) or by internal cyclicity.

---

## 4. The tensor-parity tower and its exact cube audit

Put

```text
W={x in F_2^r:sum_(i<r)x_i=0},
C_d=W^(tensor d) subset F_2^([r]^d).                    (4.1)
```

Let `K^(d)` be Haar-uniform on `C_d`, write
`H_alpha=(-1)^(K^(d)_alpha)`, and independently take iid signs `Z_alpha`
with mean

```text
b=rho^(1/r),                 0<rho<1.                   (4.2)
```

Set

```text
X_alpha=H_alpha Z_alpha,
zeta_d=Law((X_alpha)_(alpha in [r]^d)).                 (4.3)
```

### Proposition 4.1 (complete static package)

The laws `(zeta_d)` are projectively consistent and invariant under
permuting axes and under an independent permutation of the `r` labels on
each axis.  Moreover:

1. every axis line has law

   ```text
   P_rho(x_0,...,x_(r-1))
    =2^(-r)(1+rho product_i x_i);                       (4.4)
   ```

2. along any axis, every proper family `J proper [r]` of complete slabs
   has law `zeta_(d-1)^(tensor J)`;
3. every finite atom has positive probability.

#### Proof

For proper `J`, restriction `W->F_2^J` is surjective.  Tensoring this map
with `W^(tensor(d-1))` shows that Haar measure on `C_d` projects to
independent Haar copies of `C_(d-1)` in the `J` slabs.  The site noises in
different slabs are independent as well.  This proves item 2 and face
projectivity.  Restriction to one line gives Haar measure on `W`; all its
proper Fourier coefficients vanish and its full sign product is one.
Multiplication by the independent noises changes only the full line
coefficient to `b^r=rho`, proving (4.4).  The noise has both signs with
positive probability, proving item 3.  The symmetries are literal tensor
symmetries.  QED.

### 4.1 The hard endpoint is face-conditionally independent

Let `B={0,...,r-2}`.  Restriction

```text
C_d -> F_2^(B^d)                                       (4.5)
```

is an isomorphism.  Hence Haar `C_d` is generated by iid fair core bits on
`B^d`.  For two faces in distinct axes, use independent role permutations
to move their fixed labels into `B`.  The sigma-algebra of either complete
face is exactly the sigma-algebra of the corresponding core slice.  Two
core slices of an iid array are conditionally independent over their
intersection.  Therefore the hard laws `H` satisfy the natural `r`-ary
adjacent-face conditional-independence axiom in every dimension.

This still does not create a nontrivial ordinary cubic coupling.  If two
labels are selected on each axis, then `W->F_2^2` is surjective because
`r>=3`; its tensor power maps `C_d` onto all of `F_2^(2^d)`.  Thus every
ordinary binary subcube is iid product.  Standard binary cubic-coupling or
Host--Kra classification sees only the product coupling.

### 4.2 Exact failure of soft face conditional independence

At depth two define the row and column parity signs

```text
R=product_(j<r)X_(0,j),
C=product_(i<r)X_(i,0).                                 (4.6)
```

The hard row and column products are both one.  In `RC` the common site
`(0,0)` cancels, leaving `2r-2` independent noise factors.  Hence

```text
E(RC)=b^(2r-2)=rho^(2-2/r).                             (4.7)
```

The line law (4.4) gives

```text
E(R|X_(0,0))=E(C|X_(0,0))=rho.                         (4.8)
```

If the complete row and column faces were conditionally independent over
their intersection, (4.8) would imply `E(RC)=rho^2=b^(2r)`, contrary to
(4.7) for `0<b<1`.

Thus even the all-direction, exchangeable, full-support proper-slab tower
does not satisfy the CI axiom needed for a nilspace classification.  This
is a numerical violation, not a missing regularity argument.

---

## 5. Exact realization by powers of one cyclic generator

The tower in Section 4 is not merely a formal array stress.

### Theorem 5.1 (finite-field cyclic realization)

Fix `D`, `r`, and `0<rho<1`.  There are

* a finite field `K=F_(2^h)` and a primitive element `theta`;
* the invertible measure-preserving transformation

  ```text
  S(A,w)=(theta A, shift(w))                            (5.1)
  ```

  on `K times {+-1}^Z`, with uniform measure on `K` and iid noise of mean
  `b=rho^(1/r)`;
* one observable

  ```text
  G(A,w)=(-1)^(Tr(A))w_0;                               (5.2)
  ```

* integer rows `(n_(j,i))_(i<r)`, `0<=j<D`, with
  `n_(j,0)=0`;

such that, for every `d<=D`,

```text
(G o S^(sum_(j<d)n_(j,alpha_j)))_(alpha in [r]^d)
 has law zeta_d.                                       (5.3)
```

The representatives `n_(j,i)` may additionally be chosen to satisfy any
prescribed finite separation bound and any prescribed finite list of
superdissociation inequalities.

#### Proof

Put `k=r-1`, `Q=2^D`, choose `h>Q^k`, and let `theta` be primitive in
`F_(2^h)`.  Define

```text
x_a=theta^(Q^a),                    0<=a<k,
v_i=x_i,                            i<k,
v_(r-1)=sum_(a<k)x_a,
u_i=v_i/v_0.                                           (5.4)
```

The powers `1,theta,...,theta^(h-1)` are linearly independent.  Therefore
the `x_a` are independent, `v_(r-1)!=0`, and

```text
u_0=1,                 sum_(i<r)u_i=0.                 (5.5)
```

For axis `j` put `q_j=2^j`.  Frobenius gives

```text
sum_(i<r)u_i^(q_j)=0.                                  (5.6)
```

For a core word `beta in [k]^D`, the unnormalized product
`product_j v_(beta_j)^(q_j)` is the power `theta^E`, where

```text
E=sum_(a<k)Q^a e_a,
e_a=sum_(j:beta_j=a)2^j,       0<=e_a<Q.               (5.7)
```

Base-`Q` uniqueness makes all `k^D` exponents in (5.7) distinct and less
than `Q^k<h`; the corresponding field elements are linearly independent.
It follows that the multiplication map from the tensor product of the
`d` spans in (5.6) has kernel exactly the sum of the one-axis relation
spaces generated by `(1,...,1)`.  Equivalently, for

```text
w_alpha=product_(j<d)u_(alpha_j)^(q_j),                (5.8)
```

the complete space of `F_2`-linear relations among the `w_alpha` is
`(W^(tensor d))^perp`.

Choose integers `n_(j,i)` with

```text
theta^(n_(j,i))=u_i^(q_j).                             (5.9)
```

Take `n_(j,0)=0`.  Adding arbitrary multiples of
`N=2^h-1` to the other representatives does not change (5.9), so the
finite separation and superdissociation requests can be met recursively.

For uniform `A in K`, nondegeneracy of the trace pairing shows that

```text
((-1)^(Tr(Aw_alpha)))_alpha                            (5.10)
```

is Haar-uniform on `W^(tensor d)`.  Distinct cells in (5.8) have distinct
nonzero labels: equality of two decomposable tensors over `F_2` would make
all their role factors equal.  Hence their integer times are distinct, and
the Bernoulli variables `w_(sum_j n_(j,alpha_j))` are iid.  Combining
(5.1)--(5.2), (5.8), and (5.10) proves (5.3).  QED.

The construction is literally recursive.  Adding one more row in (5.3)
is composition by another row of powers of the same `S`, and fixing role
zero deletes that axis because `n_(j,0)=0`.

The finite system is not mixing: multiplication by `theta` on the finite
additive group supplies a compact periodic factor.  This is exactly why
Theorem 5.1 is a stress for a proposed *axiomatic descent*, rather than a
counterexample to the conjecture.

---

## 6. Process-window limit: standard Bernoulli dynamics, internal bad cubes

The compact factor in Theorem 5.1 can escape every fixed standard-time
window.

### Proposition 6.1 (window-separated realization)

For every maximum depth `D` and window radius `K`, Theorem 5.1 can be
arranged so that, for every `d<=D`, the joint law

```text
(G o S^(ell+sum_(j<d)n_(j,alpha_j)))
   _(alpha in [r]^d, |ell|<=K)                         (6.1)
```

is the product, over `ell`, of `2K+1` independent copies of `zeta_d`.

#### Proof

In (5.4) replace `x_a` by

```text
x_a=theta^(R Q^a),             R>2K,                  (6.2)
```

and choose

```text
h>R Q^k+2K.                                           (6.3)
```

After multiplying by one harmless common power of `theta`, every core
label in the window (6.1) is one of

```text
theta^(R E+ell+K),       0<=E<Q^k, |ell|<=K.          (6.4)
```

These exponents are distinct: equality would give
`R(E-E')=ell'-ell`, whose right side has absolute value less than `R`.
They all lie below `h` and are therefore linearly independent.  Expanding
the last role in each axis shows that the relation space in (6.1) is the
direct sum, over `ell`, of `(W^(tensor d))^perp`.  The hard arrays at
different `ell` are independent.  The time representatives can be
separated by more than `2K`; alternatively, equality of two noise sites
would already contradict the distinct field labels in (6.4).  Hence the
noise arrays are independent as well.  QED.

### Proposition 6.2 (mixing rare-reset approximation)

Let `M` be the diameter of all integer times occurring in (6.1).  Replace
the deterministic field orbit by the stationary Markov chain on `K` with
transition

```text
P_epsilon(a,b)
 =(1-epsilon)1_(b=theta a)+epsilon/|K|.                (6.5)
```

On its two-sided path space let `S_epsilon` be the shift and put

```text
G_epsilon((A_t)_t,w)=(-1)^(Tr(A_0))w_0.               (6.6)
```

Then `S_epsilon` is an invertible mixing finite-state Markov shift (after
including the independent Bernoulli noise), and the total-variation
distance between its grid-window law and that of Proposition 6.1 is at
most

```text
epsilon M.                                             (6.7)
```

#### Proof

The uniform law on `K` is stationary for (6.5), and every transition
probability is positive.  Its stationary two-sided shift is therefore
mixing of all orders.

Realize (6.5) by independent reset indicators.  With probability
`1-epsilon` put `A_(t+1)=theta A_t`; on a reset replace `A_(t+1)` by an
independent uniform field element.  If there is no reset between the
minimum and maximum requested time, the entire field path there is a
deterministic `theta`-orbit of one uniform `A`, so its grid-window law is
exactly Proposition 6.1.  A union bound gives reset probability at most
`epsilon M`; coupling on the no-reset event proves (6.7).  QED.

There is also an exact standard-window check.  Conditional on the reset
locations, each reset-free segment starts from an independent uniform field
element.  If its length is less than `h`, its trace bits use linearly
independent labels `1,theta,...,theta^(h-1)` and hence are iid fair.
Different segments are independent.  Thus every fixed root-process window
shorter than `h` is exactly iid even before `epsilon` tends to zero.

Now take `D,K,R,h->infinity`.  Let `M_D` be the requested grid-window
diameter, choose, for example,

```text
0<epsilon_D<M_D^(-2),                                  (6.8)
```

and form a metric ultraproduct of the mixing Markov shifts in Proposition
6.2.  For each fixed finite depth and standard-time window, (6.7)--(6.8)
give exactly in the limit the law

```text
(zeta_d)^(tensor Z_window).                            (6.9)
```

The separable probability algebra generated by all these standard-window
variables is therefore the Bernoulli shift whose one-time alphabet is the
projective spatial law `zeta_infinity`.  Its standard shift is mixing of
all orders.

On the other hand, for every axis and role the coordinatewise powers

```text
U_(j,i)=[S_(epsilon_D)^(n_(j,i,D))]                    (6.10)
```

are commuting internal powers of the one ultraproduct automorphism, and
their finite sum grids retain every law `zeta_d`.  The exponents in (6.6)
are infinite hyperintegers.  They are not standard powers on the separable
Bernoulli factor, by the metric calculation (3.3).

Thus the same limit contains both of the following exact statements:

```text
standard Z-direction:       Bernoulli, hence all-orders mixing;
internal hyperpower array:  nonproduct r-ary tensor-parity cubes.       (6.11)
```

There is no contradiction because the second line is not an off-diagonal
sequence of standard powers inside the first standard system.  It is the
ultralimit of cyclic origins whose exponents and compact factors escape.

Every finite approximating system in this last construction is mixing; its
mixing modulus deteriorates as `epsilon_D->0`.  This is a concrete descent
stress without leaving the class of mixing approximants.  A nilspace or
compact group extracted from the limiting spatial coupling lives across
the internal-copy coordinate.  Under standard time its successive slices
are iid; it supplies no eigenfunction, compact factor, or nilfactor.

---

## 7. Quantifier and circularity audit

1. **Signed times.**  Every formula uses integer powers.  Normalizing
   `p_0=0` is a common translation.  Adding multiples of the finite period
   in Theorem 5.1 permits arbitrary signed representatives.
2. **Pairwise separation versus all times escaping.**  All proper-slab
   uses come from the least-order product marginal, and no assertion is
   inferred merely from each individual time tending to infinity.
3. **Order of limits.**  Proposition 2.1 never interchanges two weak
   limits.  Equation (2.3) changes the order label together with the axes.
4. **Ramsey extraction.**  Lemma 1.1 is simultaneous only for fixed finite
   tests.  It gives no estimate uniform in a moving observable and hence no
   hidden use of multiple mixing.
5. **Cubic terminology.**  The actual output is called an ordered
   pre-coupling.  Conditional independence is proved only for the hard
   tensor code and explicitly disproved for its soft version.
6. **Binary versus `r`-ary cubes.**  Every binary restriction of the stress
   is product.  No Host--Kra theorem for binary cubes is applied to the
   nonproduct `r`-ary top interaction.
7. **Cyclic origin.**  The finite-field cells are literal powers of one
   generator, not independent labelled copies.  In the limit they are
   explicitly called internal hyperpowers, not standard powers.
8. **Mixing.**  The exact cyclic model of Theorem 5.1 is not mixing.
   Proposition 6.2 replaces it, to vanishing total-variation error on every
   requested finite grid, by a genuinely mixing finite-state Markov shift.
   The system, observable, grid diameter, and mixing modulus vary with
   depth.  The ultralimit hyperpowers are not standard time maps of the
   Bernoulli separable factor; treating them as such is the invalid uniform
   descent audited here.
9. **No circular PID step.**  Pairwise or proper-slab independence is never
   upgraded to joint independence.  The top moment in (4.4) remains
   `rho!=0` throughout.

## 8. Exact frontier for this route

The additional structure peculiar to literal off-diagonal grids is not a
standard cubic-coupling axiom; it is internal cyclic provenance plus the
dynamic ordered graph identity (2.2).  Static cube classification loses
the former, while symmetrizing limits loses the latter.  The finite-field
and rare-reset process-window models show that every finite commutative,
face, proper-slab, Frobenius, cyclic-power, and qualitative-mixing test can
coexist with a fixed nonzero soft top coefficient when the system and its
mixing modulus may vary with the finite request.

Therefore a successful continuation of this family would have to prove a
uniform **standardization/descent theorem**: a nontrivial compact or nil
coordinate built from the internal hyperpower copies must have a nonzero
conditional expectation in one fixed standard `T`-coordinate.  Neither
cubic coupling classification nor finite cyclic ancestry proves that
statement, and the Bernoulli window model (6.11) is its exact algebraic
stress test.
