# R-233: exact audit of minimal-order block reduction to a triple failure

## 0. Outcome

Let `r>=4` be the least failed mixing order of an invertible probability
preserving transformation `T`.  Thus `T` is already mixing of order three.
This note tests whether the bad `r`-tuple can be converted into a genuine
bad triple for one fixed mixing auxiliary `Z`-automorphism by products,
coordinate shifts, cyclic extensions, random clocks, graph mixtures, or
inducing.

The main new positive theorem about these constructions is a closure result.
On a finite or countable Cartesian power of `T`, allow one time step to
permute the coordinates and to apply a fixed (coordinate-dependent) integer
power of `T`.  If this monomial lift is mixing, then it is mixing of order
three whenever `T` is.  The same holds for every factor of the lift.  This
includes all fixed product powers, finite cyclic coordinate rotations,
countable coordinate multiplexers with product measure, and independent
product/factor padding.  Consequently none of them can lower a least failed
order `r>=4` to three, regardless of how the three fixed observables are
chosen.

There are four further exact conclusions.

1. An external finite role clock has a root-of-unity eigenfunction and is
   not mixing.  A countable atomic role clock cannot be mixing unless it is
   trivial.
2. Mixing a countable family of invariant moving graph measures produces an
   invariant component label and is not ergodic.  Letting an iid clock
   refresh the label removes the invariant label, but ordinary nonnegative
   iid cocycle clocks preserve every mixing order already possessed by `T`;
   exact anchoring events have probability `O(n^(-1/2))` in the binary-clock
   model.
3. Inducing does not preserve mixing: for every nontrivial mixing `T` one can
   choose a positive-measure set `A` such that `T_A` has eigenvalue `-1`.
   Moreover induced correlations contain state-dependent return sums, not
   the prescribed deterministic tuple.
4. Pinsker localization preserves the least failed order; it does not lower
   it.  Grouping the limiting `r`-joining into three blocks gives an
   invariant pairwise-independent joining, but not an off-diagonal triple.
   A Haar XOR joining shows that even when the joining action itself is
   Bernoulli and mixing of all orders, this static grouping need not yield a
   failed separated triple.

Thus no exact reduction to a triple failure is obtained.  The quantified
failure is not merely that a known theorem is unavailable: Sections 2--7
give closure theorems or literal countermodels for each standard
product/clock/mixture/inducing implementation.  Any genuine order-lowering
construction must use a dependent extension outside these classes and must
prove its twofold mixing and its fixed-observable triple defect directly.

## 1. Least-order normalization and the fixedness requirement

Use `U^n f=f o T^n`.  If order `r` fails and all lower orders hold, the
usual finite multilinear expansion and a subsequence give centered bounded
`f_0,...,f_(r-1)`, a number `delta>0`, and integer tuples `n_i(m)` such that

```text
min_(i!=j)|n_i(m)-n_j(m)| -> infinity,                 (1.1)
| integral product_(i<r) U^(n_i(m))f_i dmu | >=delta. (1.2)
```

A common translation permits `n_0(m)=0`.  This is valid for signed and
interlaced tuples.  Relabeling the roles, if desired, is made only after
passing to one of the finitely many order-type subsequences.

An order-lowering reduction must produce one standard probability space
`(Y,nu)`, one fixed mixing automorphism `S`, three fixed bounded functions
`F,G,H`, and integers `a_m,b_m` satisfying

```text
min(|a_m|,|b_m|,|a_m-b_m|) -> infinity                (1.3)
```

for which the separated triple correlation has a nonzero centered limit.
Changing `nu`, `S`, `F`, `G`, or `H` with `m` does not meet this condition.

The exact moving-measure identity from the elementary block grouping is
worth retaining.  On `Y=X^(r-2)` put `S=T^(times(r-2))`, let

```text
nu_m=Law(x,T^(n_3(m)-n_2(m))x,...,
             T^(n_(r-1)(m)-n_2(m))x),                 (1.4)
F(y)=f_0(y_0),
G(y)=f_1(y_0),
H(y)=f_2(y_0) product_(i=3)^(r-1)f_i(y_(i-2)).        (1.5)
```

Then, with `a_m=n_1(m)` and `b_m=n_2(m)`, one has term by term

```text
integral product_(i<r)U^(n_i(m))f_i dmu
 =integral F (G o S^(a_m)) (H o S^(b_m)) dnu_m.       (1.6)
```

Lower-order mixing gives `nu_m -> mu^(r-2)` weakly.  It does not allow the
moving test in (1.6) to be integrated against the limiting measure.  For a
Bernoulli shift and `nu_m=Law(x,T^(d_m)x)`, a centered coordinate sign `e`
satisfies

```text
nu_m -> mu^2,qquad
integral e(T^(d_m)x)e(y)dnu_m(x,y)=1,
integral e(T^(d_m)x)e(y)dmu^2(x,y)=0.                 (1.7)
```

This is the exact moving-anchor defect to be avoided by any proposed fixed
construction.

## 2. Monomial Cartesian lifts cannot lower the order

Let `I` be finite or countable, let `pi:I->I` be a permutation, and choose
integers `c_i`, `i in I`.  On `(X^I,mu^I)` define

```text
(Sx)_i=T^(c_i)x_(pi(i)).                               (2.1)
```

This is an invertible measure-preserving automorphism.  It covers a fixed
coordinate permutation combined with arbitrary coordinatewise powers.

### Theorem 2.1 (order-three closure of every mixing monomial lift)

If `T` is mixing of order three and the automorphism `S` in (2.1) is
twofold mixing, then `S` is mixing of order three.  Every factor of `S` is
also mixing of order three.

#### Proof

Decompose `I` into the cycles of `pi`.  First consider a finite cycle

```text
C=(i_0,...,i_(L-1)),qquad pi(i_j)=i_(j+1 mod L),
q_C=sum_(j<L)c_(i_j).                                  (2.2)
```

On its coordinate factor,

```text
S_C^L=(T^(q_C))^(times L).                             (2.3)
```

If `q_C=0` and `X` is nontrivial, this factor has a nontrivial periodic
power and is not mixing.  Since a factor of the assumed mixing `S` is
mixing, every finite cycle has `q_C!=0`.

Every nonzero power `T^q` is mixing of order three.  Indeed, given a
separated tuple for `T`, pass on a hypothetical bad subsequence to fixed
residues modulo `|q|`, absorb those fixed residue powers into the three
observables, and divide the times by `q`; separation is preserved.  The
converse direction is immediate.  Finite Cartesian products preserve
order-three mixing, first on rectangles and then by `L^1` approximation.
Thus (2.3) is mixing of order three.

If `R^L` is mixing of order three, so is `R`.  To prove this, start with any
separated triples `n_j(m)`.  A bad subsequence has a further subsequence on
which all three residues `n_j(m) mod L` are fixed.  Write

```text
n_j(m)=Lk_j(m)+a_j.
```

Then the correlation for `R` is the correlation for `R^L` at the separated
times `k_j(m)` with the fixed observables `f_j o R^(a_j)`, a contradiction.
Therefore every finite-cycle system `S_C` is order-three mixing.

Now consider an infinite cycle, index it by `Z` so that
`pi(i_j)=i_(j+1)`.  Choose integers `b_j` recursively by

```text
b_(j+1)=b_j+c_(i_j),qquad j in Z.                      (2.4)
```

The coordinatewise measure isomorphism

```text
y_j=T^(b_j)x_(i_j)                                     (2.5)
```

conjugates `S_C` to the plain two-sided coordinate shift
`(Sy)_j=y_(j+1)` on `(X^Z,mu^Z)`.  This Bernoulli shift is mixing of every
finite order by the disjoint-cylinder argument.

Finally `S` is the countable Cartesian product of its finite- and
infinite-cycle systems.  A fixed measurable set is approximable in measure
by a cylinder using only finitely many cycle factors.  On finite rectangular
cylinders the three-point correlation factors into finitely many
order-three limits.  The invariant symmetric-difference estimate extends
the result to all measurable sets.  This proves order-three mixing of `S`.
A factor inherits it by pulling its three sets back.  QED.

### Corollary 2.2

Suppose `r>=4` is the least failed order of `T`.  No mixing system obtained
from `T` by a finite or countable monomial Cartesian lift, followed by an
arbitrary factor, has a failed separated triple.  In particular the bad
row (1.2) cannot be lowered by:

* fixed products of powers of `T`;
* cyclic permutations of finitely many product coordinates;
* a bilateral coordinate multiplexer with product measure;
* countably many independently padded copies followed by a factor.

This is independent of any termwise formula for `F,G,H`; it applies to all
fixed measurable observables on the auxiliary system.

### Shape audit for a termwise finite-coordinate encoding

There is also a direct arithmetic obstruction.  On a fixed finite set of
cycles, after fixing the residues of `a_m,b_m` modulo all cycle lengths,
every original `T`-exponent visible in a cylinder at the three auxiliary
times `0,a_m,b_m` has one of the forms

```text
gamma,qquad gamma+alpha a_m,qquad gamma+beta b_m,     (2.6)
```

with fixed rational `alpha,beta,gamma`.  Hence all encoded exponent
sequences, modulo constant sequences, lie in the two-dimensional rational
span of `a=(a_m)` and `b=(b_m)`.

The fully separated shape

```text
(0,m,m^2,m^3)                                          (2.7)
```

cannot have this form on any infinite subsequence: the restrictions of
`m,m^2,m^3` to an infinite set are linearly independent modulo constants,
because a nonzero cubic polynomial has only finitely many roots.  Thus even
termwise finite-coordinate multiplexing cannot cover arbitrary shapes.
Theorem 2.1 is stronger: it excludes a hidden nonlinear encoding as well.

## 3. External role clocks and invariant graph mixtures

### Lemma 3.1 (a finite role clock destroys mixing)

On `X times Z/LZ`, consider

```text
R(x,j)=(T^(c_j)x,j+1).                                (3.1)
```

For `L>1`, the function `chi(x,j)=exp(2 pi i j/L)` obeys

```text
chi o R=exp(2 pi i/L)chi.                              (3.2)
```

Thus `R` has a nonconstant unit-modulus eigenfunction and is not weakly
mixing, hence not mixing.  This differs from rotating product coordinates:
the latter has no observable external role label and is covered by Theorem
2.1.

More generally, an invertible measure-preserving map of a countable atomic
probability space is mixing only when that space is a single atom.  Along
one orbit all atoms have equal mass, so every positive-mass orbit is finite;
ergodicity leaves one finite cycle, and mixing forces its length to be one.

### Lemma 3.2 (a countable mixture of moving graphs is not ergodic)

Assume `T` is nontrivial and mixing.  For distinct vectors
`d in Z^(s-1)`, put

```text
Gamma_d={ (x,T^(d_1)x,...,T^(d_(s-1))x):x in X },
nu_d=(x -> (x,T^(d_1)x,...,T^(d_(s-1))x))_*mu.         (3.3)
```

After choosing a Borel model of the standard automorphism on a conull
invariant set, these are measurable modulo completion.  Distinct graph
sets are mutually singular.  Indeed, an intersection of `Gamma_d` and
`Gamma_e` implies `T^k x=x` for some nonzero `k`; the set of such points is
null for a nontrivial mixing transformation.

Every `Gamma_d` is invariant under the diagonal action `T^(times s)`.
Consequently, if at least two weights in

```text
nu=sum_d p_d nu_d                                      (3.4)
```

are positive, each graph label is a nontrivial invariant event of measure
`p_d`.  The system `(X^s,nu,T^(times s))` is not ergodic and therefore not
mixing.  This rules out replacing the moving measures `nu_m` in (1.6) by a
fixed convex mixture.

Attempting to permute the graph labels deterministically reduces to the
atomic-clock obstruction in Lemma 3.1.  A nonatomic random label can mix,
but it necessarily refreshes anchors; the next section quantifies the
standard iid implementation.

## 4. Iid random clocks preserve the known mixing order

Let `(Omega,P,sigma)` be a two-sided Bernoulli shift, let
`phi:Omega_0->Z_+` depend on the coordinate at zero, and assume

```text
P(phi>0)>0.                                             (4.1)
```

Define the invertible skew product

```text
S(x,omega)=(T^(phi(omega_0))x,sigma omega).             (4.2)
```

For `n>0`, write

```text
Phi_n(omega)=sum_(k=0)^(n-1)phi(omega_k),               (4.3)
```

and use the corresponding negative sum for `n<0`.  Then the fiber part of
`S^n` is `T^(Phi_n(omega))`.

### Theorem 4.1 (random-clock closure)

For every finite `q>=2`, if `T` is mixing of order `q`, then the skew
product `S` in (4.2) is mixing of order `q`.

#### Proof

For fixed bounded `f_1,...,f_q`, order-`q` mixing is automatically uniform
over all tuples beyond a prescribed separation:

```text
epsilon_f(D)=sup_{min|k_i-k_j|>=D}
 | integral product_i U^(k_i)f_i dmu-product_i integral f_i dmu |
 ->0.                                                     (4.4)
```

Otherwise one could choose one bad tuple for each `D` and contradict the
sequential definition of mixing of order `q`.

If `|n_i-n_j|=L`, then

```text
|Phi_(n_i)(omega)-Phi_(n_j)(omega)|
```

is the sum of `L` iid nonnegative increments.  By (4.1), for every fixed
`D` the probability that this sum is below `D` tends to zero as
`L->infinity` (it is bounded by the probability that a binomial
`Bin(L,P(phi>0))` variable is below `D`).  A finite union bound shows that
for pairwise-separated `n_i(m)`, the random fiber exponents are pairwise
`D`-separated with probability tending to one.

It remains to include observables of the Bernoulli clock.  First take
`F_i(x,omega)=f_i(x)g_i(omega)`, with each `g_i` a bounded cylinder
function.  Condition on `omega`.  On the high-probability event just
described, (4.4) replaces the fiber correlation by `product_i integral f_i`
with error at most `epsilon_f(D)`; on its complement use the uniform bound
`2 product_i||f_i||_infinity`.  First let the auxiliary-time separation tend
to infinity and then let `D` tend to infinity.  The remaining clock factor

```text
E product_i g_i(sigma^(n_i(m))omega)                   (4.5)
```

tends to `product_i E g_i` by Bernoulli mixing of all orders.  Finite sums
of tensor cylinders are dense in `L^1(mu times P)`.  The usual telescoping
bound, unchanged by the moving powers of `S`, extends the conclusion to
indicators of arbitrary measurable sets.  QED.

Thus a standard random clock which removes the invariant graph label still
cannot turn an order-three-mixing `T` into a failed triple.

There is also a literal dilution estimate.  If `phi` is Bernoulli with
values `0,1` and parameter `p in (0,1)`, Stirling's estimate gives

```text
sup_d P(Phi_n=d) <= C_p/sqrt(n).                        (4.6)
```

Hence any bounded correlation contribution supported on the exact
alignment event `Phi_n=d_n` is `O(n^(-1/2))`, uniformly in the prescribed
target `d_n`.  Two or more exact alignment constraints only decrease this
bound.  A marker construction that retains the old graph correlation only
on such an iid alignment event therefore has vanishing signal.

## 5. Inducing: exact return-sum formula and an explicit mixing failure

Let `A` have positive measure and let `T_A` be the first-return map.  With
`r_A(x)=min{k>=1:T^kx in A}`, define

```text
R_k(x)=sum_(j=0)^(k-1)r_A(T_A^j x),qquad k>0.           (5.1)
```

Then

```text
T_A^k x=T^(R_k(x))x.                                   (5.2)
```

Consequently a separated induced triple is exactly

```text
integral_A F(x)G(T^(R_(a_m)(x))x)
                 H(T^(R_(b_m)(x))x)dmu_A(x).          (5.3)
```

The exponents in (5.3) depend on `x`; (5.3) is not a correlation at the
prescribed deterministic original times.  If an encoding keeps the desired
identity only on an alignment set `E_m`, its bounded contribution is at
most

```text
||F||_infinity||G||_infinity||H||_infinity mu_A(E_m).  (5.4)
```

If `R_k` is constant almost everywhere, integration of (5.1) and Kac's
formula force

```text
R_k=k integral_A r_A dmu_A=k/mu(A),                    (5.5)
```

so deterministic return clocks supply only one fixed linear scale, not an
arbitrary tuple shape.

Most importantly, mixing of `T` does not imply mixing of `T_A`.

### Proposition 5.1

For every nontrivial mixing automorphism `T`, there is a positive-measure
set `A` for which `T_A` has eigenvalue `-1`.

#### Proof

By the height-two Rokhlin lemma choose `B` of positive measure with
`B` disjoint from `TB`, and put

```text
A=B union TB.                                           (5.6)
```

For `x in B`, the first return to `A` occurs after one step and lies in
`TB`.  For `y=Tx in TB`, let `r_B(x)` be the first positive return of `x`
to `B`.  It is at least two and finite almost everywhere.  For
`1<=ell<r_B(x)-1`, `T^ell y` lies in neither `B` nor `TB`; at
`ell=r_B(x)-1` it lies in `B`.  Hence `T_A` maps `TB` into `B` almost
everywhere.  Thus `T_A` interchanges the two equal-measure sets `B` and
`TB`, and

```text
h=1_B-1_(TB),qquad h o T_A=-h.                         (5.7)
```

So `T_A` is not weakly mixing.  QED.

Any induced order-lowering construction must therefore separately prove
mixing of its chosen induced map and must replace the random return sums in
(5.3) by a fixed-observable identity.  Neither follows from mixing of `T`.

## 6. Grouping the cluster joining is static, not off-diagonal

Let `lambda` be a nonproduct cluster law of the bad `r`-fold graph joinings.
At a least failed order every proper marginal of `lambda` is product.  If
the roles are partitioned into three nonempty blocks `I_0,I_1,I_2`, then
`lambda` is a pairwise-independent joining of the three product systems

```text
(X^(I_j),mu^(I_j),T^(times I_j)).                      (6.1)
```

After independent padding it becomes a pairwise-independent triple
self-joining of one common product system.  This is an exact joining-level
statement, but order-three mixing tests only cluster points of

```text
Law(y,S^(a_m)y,S^(b_m)y),                               (6.2)
```

not arbitrary invariant pairwise-independent joinings.

The distinction persists even if the diagonal action on the joining is
itself as mixing as possible.  Let

```text
K=({0,1}^Z,Haar),qquad S=the bilateral shift.
```

For independent Haar trajectories `A,B`, put `C=A+B` coordinatewise modulo
two.  Then

```text
theta=Law(A,B,C)                                        (6.3)
```

is invariant, every pair marginal is Haar product, and it is nonproduct
because `A+B+C=0`.  Nevertheless the joining system `(K^3,theta,S^3)` is
isomorphic to the product Bernoulli system `(A,B)` and hence is mixing of
all orders.  Its nonproduct same-time coupling does not produce a bad
separated triple of its diagonal action.

Using `(X^r,lambda,T^r)` itself as the auxiliary system has two independent
unproved requirements: its diagonal action need not be mixing, and even if
it is mixing, nonproductness of `lambda` at one time does not imply a
failure of (6.2).  Example (6.3) defeats the second implication exactly.

## 7. What the Pinsker/relative-K reduction actually gives

The standard relative Pinsker--K theorem says that the extension of `T`
over its Pinsker factor `P` is relatively mixing of every finite order.  In
the form needed here, for every fixed finite `q` and separated time tuples,

```text
|| E(product_i U^(n_i)f_i | P)
   -product_i U^(n_i)E(f_i|P) ||_2 ->0.                (7.1)
```

Therefore, if `T` has least failed order `r`, its Pinsker factor is mixing
through order `r-1` and fails order `r`: factors inherit all established
lower orders, while order-`r` mixing of `P` together with (7.1) would imply
order-`r` mixing of `T`.  The factor has entropy zero, but its least failed
order remains `r`; no arity has been removed.

For `r>=4`, the Pinsker factor is in particular mixing of order three.
Theorem 2.1 and Theorem 4.1 show that monomial product lifts and iid clocks
built from it remain order-three mixing.  Grouping its `r`-cluster gives
only the static joining of Section 6.  Thus a Thouvenot/Pinsker localization,
by itself, supplies a zero-entropy counterexample at the same least order,
not a triple counterexample.

## 8. Quantifier audit and exact surviving gap

All closure statements above use the full sequential definition.  In
particular:

* signed auxiliary times are handled either directly or by fixed residue
  subsequences;
* convergence is ordinary convergence, not Cesaro or density-one;
* cylinder approximation errors are uniform under every moving time because
  the transformations preserve measure;
* no observable, probability measure, or auxiliary automorphism varies with
  `m`;
* arbitrary tuple shapes are retained, and (2.7) explicitly tests the
  absence of an affine-shape assumption.

The exact remaining possibility is a genuinely dependent fixed extension
`S` of a system already mixing of order three such that:

```text
S is twofold mixing but not threefold mixing,                          (8.1)
```

and such that its bad triple is proved by a fixed-observable identity with
the original order-`r` row.  Product, factor, monomial-coordinate,
external-clock, graph-mixture, iid-clock, and automatic inducing arguments
do not construct (8.1).  Merely postulating such a dependent extension is
already a new instance of the twofold-versus-threefold problem and is not an
order reduction.

