# R-266: ordered cyclic tangents and finite-diagram local universality

## 0. Scope and outcome

Let `T` be one fixed invertible mixing probability-preserving
transformation and suppose that order `r` is the least order at which a
separated correlation can fail.  This note extracts the countable tangent
field at **every fixed integer linear form** in a bad row, while retaining
the fixed internal powers of `T`.

After a diagonal subsequence, the linear forms which stay bounded form a
primitive subgroup `L`.  Removing its fixed graph cocycle gives a free
quotient

```text
G=Z^(r-1)/L = Z^k,                 1<=k<=r-1,
```

and homomorphisms `alpha_m:G->Z` such that every fixed nonzero `g` escapes.
There is one further exact datum which is sometimes omitted: after another
diagonal subsequence, the signs of all `alpha_m(g)` stabilize.  They define
a translation-invariant total order on `G`,

```text
g>0  iff  alpha_m(g)->+infinity.                       (0.1)
```

The tangent carries commuting `G`-shifts and the internal diagonal copy of
`T`; distinct site algebras are pairwise independent, and at a least bad
order every family of fewer than `r` distinct site algebras is jointly
independent.  Every finite cylinder moment is a limit of powers of the
**same** Koopman operator acting on the same fixed observables.

The order and the cyclic origin do not by themselves force the bad cell to
be product.  The main new stress theorem below is deliberately general:

> Every finite marginal of every stationary finite-alphabet `Z^k` field,
> with any prescribed finite part of any total order on `Z^k`, is
> approximable along arbitrarily separated powers of an invertible mixing
> finite-state Markov `Z`-system.

The periodic model used in the construction is perturbed by an explicit
reset kernel, so no root-of-unity eigenfactor remains.  Diagonalizing the
finite models and taking their countable product gives one fixed standard
mixing (indeed all-orders mixing) transformation whose **moving**
observables realize the entire ordered field.  Thus order, positive
matrices, adjoints, finite same-index word identities, and even one fixed
ambient Koopman operator do not distinguish Ledrappier/tensor-parity fields
unless the fact that the original observables are constant across the row
index is used.

The exact surviving frontier is a constant-observable, cross-scale descent
statement.  Section 7 quantifies why summing or marker-coding the moving
factor observables cannot make them fixed with nonvanishing top
coefficient.

## 1. Full tangent with the internal integer coordinate

Translate the first time of a least-order bad row to zero.  Put `d=r-1`
and

```text
a_i(m)=n_i(m)-n_0(m),
ell_m(v)=sum_(i=1)^d v_i a_i(m),       v in Z^d.       (1.1)
```

Pairwise separation gives

```text
|a_i(m)|->infinity,
|a_i(m)-a_j(m)|->infinity              (i!=j).         (1.2)
```

No positivity or common ordering of the original times is assumed.

For `(v,q) in Z^d x Z`, consider the point coordinate

```text
Y_(v,q)^(m)(x)=T^(ell_m(v)+q)x.                         (1.3)
```

Choose a countable `L1`-determining family in the unit ball of
`L-infinity(mu)`, closed under every fixed power of `T`.  Diagonalizing all
finite cylinder moments, and using

```text
|int product_j f_j - int product_j f'_j|
 <=sum_j ||f_j-f'_j||_1                               (1.4)
```

for unit-bounded functions under every joining, gives consistent laws of
all finite families in (1.3).  Kolmogorov extension gives a standard
probability law `lambda` on `X^(Z^d x Z)`.  Its coordinates satisfy

```text
Y_(v,q)=T^q Y_(v,0)                      a.s.,          (1.5)
Law((Y_(v+u,q))_(v,q))=Law((Y_(v,q))_(v,q)),           (1.6)
```

and the lattice shifts commute with the diagonal action of `T`.  More
precisely, for every fixed finite list,

```text
int product_j f_j(Y_(v_j,q_j)) dlambda
 =lim_m int_X product_j U^(ell_m(v_j)+q_j)f_j dmu,     (1.7)
```

where `U^n f=f o T^n`.  This is the exact fixed-Koopman provenance.

At the same time, diagonalize the integer sequences `ell_m(v)`, `v in
Z^d`, so that each is either eventually constant or tends to infinity in
modulus.  This is possible because the set of `v` is countable and each
integer sequence has either a constant subsequence or a subsequence which
escapes every bounded interval.

Define

```text
L={v in Z^d: ell_m(v) is bounded}.                     (1.8)
```

On the chosen subsequence, `ell_m(v)=c(v)` eventually for `v in L`.

### Lemma 1.1 (bounded-relation ledger)

The subgroup `L` is primitive, `c:L->Z` is a homomorphism, and

```text
Y_(v+l,q)=Y_(v,q+c(l))                 a.s.            (1.9)
```

for `l in L`.  In the enlarged coefficient group `Z^d x Z`, the bounded
forms are exactly `L x Z`, with eventual-value homomorphism

```text
(l,q) |-> c(l)+q.                                      (1.10)
```

**Proof.**  Bounded integer sequences add and negate, and after the chosen
subsequence their eventual constants do the same.  If `sv in L` for a
nonzero integer `s`, then `s ell_m(v)` is bounded, hence `ell_m(v)` is
bounded and `v in L`; this is primitivity.  Equation (1.9) is the limit of
an exact equality which holds at every sufficiently large stage.  Adding a
fixed `q` cannot turn an escaping integer sequence into a bounded one,
which proves (1.10).  QED.

Extend `c` to a homomorphism `c_tilde:Z^d->Z`; this is possible because a
primitive subgroup of a finite-rank free abelian group is a direct
summand.  Set

```text
G=Z^d/L,
Z_([v],q)=Y_(v,q-c_tilde(v)).                          (1.11)
```

Equation (1.9) makes this well-defined.  After deleting one finite prefix,

```text
alpha_m([v])=ell_m(v)-c_tilde(v)                       (1.12)
```

is a homomorphism `G->Z`, and

```text
|alpha_m(g)|->infinity       for every fixed g!=0.    (1.13)
```

The group `G` is free and torsion-free.  By (1.2), the `r` sites represented
by `0,e_1,...,e_d` are in distinct `L`-cosets.  Their original coordinates
are recovered from (1.11) by fixed internal shifts `c_tilde(e_i)`, so the
nonzero bad correlation is not changed.

## 2. The induced total order

Enumerate `G\{0}` and thin once more so that, for every fixed nonzero `g`,
the escaping sequence `alpha_m(g)` has a constant eventual sign.  Put

```text
P={g in G: alpha_m(g)->+infinity}.                     (2.1)
```

### Proposition 2.1 (ordered quotient)

One has

```text
G=P disjoint_union {0} disjoint_union (-P),
P+P subset P.                                         (2.2)
```

Consequently `g<h` iff `h-g in P` is a translation-invariant total order
on `G`.  For fixed `g,h` and fixed internal offsets `q,s`,

```text
g<h  => alpha_m(h)+s-alpha_m(g)-q ->+infinity.         (2.3)
```

**Proof.**  Trichotomy follows from stabilized signs and
`alpha_m(-g)=-alpha_m(g)`.  If `g,h in P`, the sum of two sequences tending
to positive infinity also tends to positive infinity, and
`alpha_m(g+h)=alpha_m(g)+alpha_m(h)`.  Fixed offsets do not affect the
limit in (2.3).  QED.

Thus signed times and negative configurations are retained exactly; the
order is produced only after translating by one common time and passing to
a subsequence.

There is no hidden restriction in the mere existence of this order.

### Lemma 2.2 (finite integer separation of an ordered group)

Let `G=Z^k` have any translation-invariant total order and let
`E subset {g:g>0}` be finite.  There is a primitive homomorphism
`b:G->Z` such that

```text
b(g)>0        for every g in E.                        (2.4)
```

**Proof.**  The rational polyhedral cone generated by `E` is pointed.  If
it contained a line, rational polyhedrality would give nonnegative rational
coefficients, not all zero, whose integer multiple expresses zero as a sum
of positive elements.  Such a sum is positive in an ordered group, a
contradiction.  Strict finite-dimensional separation supplies a rational
linear functional positive on every generator.  Clear denominators and
divide the coefficients by their gcd.  QED.

Applying the lemma to an exhaustion of the positive cone and multiplying
the resulting homomorphisms by growing integers shows conversely that every
order on `Z^k` is a pointwise sign limit of integer homomorphisms.  One may
also recover the usual lexicographic flag description by taking the finite
chain of convex subgroups and embedding each Archimedean quotient in `R`.
Neither description excludes lexicographic, irrational-slope, or mixed
orders.

## 3. Tangent action, proper marginals, and cyclic operator identities

Let `S^h` be the shift of the quotient field by `h in G`, and let `D` be
the internal action:

```text
(S^h Z)_(g,q)=Z_(g+h,q),
(D Z)_(g,q)=Z_(g,q+1)=T Z_(g,q).                      (3.1)
```

The law is invariant under both actions and they commute.  Formula (1.7)
becomes

```text
int product_j f_j(Z_(g_j,q_j)) dlambda
 =lim_m int product_j U^(alpha_m(g_j)+q_j)f_j dmu.    (3.2)
```

### Proposition 3.1 (independence ledger)

If `g_1,...,g_s` are distinct, then their stage-time differences all tend
to infinity in modulus.  Hence:

1. twofold mixing makes the site algebras at distinct `g` pairwise
   independent;
2. if `r` is the least failed order, every `s<r` distinct site algebras
   are jointly independent, including arbitrary fixed internal offsets;
3. the selected `r` distinct sites retain the nonproduct correlation.

**Proof.**  A difference is
`alpha_m(g_i-g_j)+q_i-q_j`, which escapes by (1.13).  Apply mixing of order
`s` when `s<r` to (3.2).  QED.

On `H=L^2_0(mu)`, define at stage `m`

```text
V_m(g)=U^(alpha_m(g)).                                 (3.3)
```

These are not approximate representations: exactly,

```text
V_m(g+h)=V_m(g)V_m(h),
V_m(-g)=V_m(g)^*.                                     (3.4)
```

For fixed nonzero `g`, `V_m(g)->0` weakly on `H`.  Every finite block Gram
matrix therefore converges to the regular one:

```text
<V_m(g)xi,V_m(h)eta> -> 1_(g=h)<xi,eta>.              (3.5)
```

There is in fact no extra polynomial spectral constraint.

### Proposition 3.2 (universal cyclic functional calculus)

For every Laurent polynomial `Q` on `T^k`,

```text
||Q(V_m(e_1),...,V_m(e_k))|| -> ||Q||_infinity.       (3.6)
```

Thus the moving powers define a faithful copy of `C(T^k)` in the norm
sequence quotient, and all matrix polynomial positivity constraints are
the universal constraints for commuting unitaries.

**Proof.**  The joint functional calculus gives the upper bound.  Fix a
unit vector `xi in H`.  For an integer `N`, write
`Q(z)^N=sum_g d_g z^g`.  Mixing and (1.13) give

```text
||Q(V_m)^N xi||_2^2 -> sum_g |d_g|^2=||Q^N||_2^2.    (3.7)
```

Hence

```text
liminf_m ||Q(V_m)|| >= ||Q^N||_2^(1/N).
```

Let `N->infinity`.  The right side tends to `||Q||_infinity`.  Faithfulness
and complete isometry follow from the standard `C*` functional calculus.
QED.

The same conclusion holds for Gram matrices of finite cylinder products.
If `Phi_a` are finite cylinder functions of the tangent field, then

```text
K_((a,g),(b,h))
 =int conjugate(Phi_a o S^g) (Phi_b o S^h) dlambda    (3.8)
```

is positive semidefinite and translation covariant.  Conversely (3.8) is
just ordinary Koopman positivity for the stationary `G`-field.  Same-index
inverse words give (3.4), and compatibility with fixed internal powers is
already (3.2).  Thus these identities do not distinguish the tangent from
an abstract stationary higher-rank field.

## 4. Ordered cyclic local universality

The following theorem makes the preceding negative conclusion precise.

### Theorem 4.1 (finite ordered diagrams have primitive mixing cyclic models)

Let

* `G=Z^k` carry a translation-invariant total order;
* `A` be a finite alphabet and `nu` a stationary probability law on
  `A^G`;
* `F subset G` and `E subset G\{0}` be finite;
* `R<infinity` and `epsilon>0`.

There are an integer homomorphism `alpha:G->Z`, an invertible mixing
finite-state Markov shift `(Omega,S,P)`, and an `A`-valued observable `z`
such that

```text
|alpha(g)-alpha(h)|>R             (g!=h in F),         (4.1)
sign alpha(e)=sign_order(e)       (e in E),            (4.2)
d_TV(Law((z o S^(alpha(g)))_(g in F)),nu_F)<epsilon.  (4.3)
```

The Markov transition matrix is primitive even if `nu_F` has zeros.

#### Step 1: an order-compatible mixed-radix homomorphism

Apply Lemma 2.2 to the positive elements among `E`, together with the
negatives of the negative elements.  Obtain a primitive `b:G->Z` with the
required strict signs.  Extend `b` to an integral coordinate isomorphism

```text
psi:G->Z^k,             psi_1=b.                       (4.4)
```

For an integer base `B`, define

```text
q_B(g)=B^(k-1)psi_1(g)+sum_(i=2)^k B^(i-2)psi_i(g),
N=B^k.                                                   (4.5)
```

For `k=1`, this reads `q_B=psi_1` and `N=B`.  For all sufficiently large
`B`, the highest digit in (4.5) makes the signs on `E` correct.  Also
`q_B(g-h)!=0` for distinct `g,h in F`: for each nonzero difference it is a
nonzero integer polynomial in `B`, and there are only finitely many such
polynomials.

Choose a positive integer `Q` so large that

```text
alpha=Q q_B
```

satisfies (4.1).  Multiplication by `Q` does not change signs.

#### Step 2: a locally faithful cyclic quotient

Put `F_0=F union {0}`.  Adding zero is harmless and makes the boundary
estimate invariant under translating the original finite pattern.  Every
`t in Z_N` has unique base-`B` digits

```text
t=d_0+d_1B+...+d_(k-1)B^(k-1),       0<=d_i<B.
```

Define the section

```text
s(t)=psi^(-1)(d_(k-1),d_0,d_1,...,d_(k-2)).           (4.6)
```

Then `q_B(s(t))=t mod N`.  If all digits of `s(t)+g`, `g in F_0`, remain in
the digit box, there is no carry and

```text
s(t+q_B(g))=s(t)+g             for every g in F_0.     (4.7)
```

For uniform `t`, the bad proportion is at most

```text
beta_B <= (1/B) sum_(i=1)^k
  (max_(g in F_0) psi_i(g)-min_(g in F_0) psi_i(g)).   (4.8)
```

Increase `B` until `beta_B<epsilon/3`, while retaining the conclusions of
Step 1.

Sample `y` with law `nu` and form the cyclic word

```text
w_y(t)=y_(s(t)),          t in Z_N.                    (4.9)
```

Average its law over all `N` cyclic shifts; call the resulting
shift-invariant word law `Pi_B`.  Equations (4.7)--(4.8) and stationarity of
`nu` give

```text
d_TV(Law_(Pi_B)((w(q_B(g)))_(g in F)),nu_F)<=beta_B.  (4.10)
```

#### Step 3: enlarge all physical gaps

Put `L=QN`.  Repeat each symbol of an `N`-word exactly `Q` consecutive
times, obtaining an `L`-word, and average also over all `L` cyclic phases.
Let `Pi_hat` be the resulting shift-invariant law on `A^(Z_L)`.  If a phase
is written `Qt+r`, `0<=r<Q`, then adding `Qq_B(g)` preserves `r` and adds
`q_B(g)` to `t`.  Therefore

```text
Law_(Pi_hat)((w(alpha(g)))_(g in F))
 =Law_(Pi_B)((w(q_B(g)))_(g in F)).                    (4.11)
```

This is why arbitrary separation in (4.1) costs no local-law accuracy.

#### Step 4: destroy the periodic eigenfactor explicitly

Let `D` be cyclic shift on the finite support of `Pi_hat`.  For
`0<eta<1`, define the Markov kernel

```text
K(v,v')=(1-eta)1_(v'=Dv)+eta Pi_hat(v').              (4.12)
```

The distribution `Pi_hat` is stationary for `K`.  On its support,

```text
K(v,v')>=eta Pi_hat(v')>0.                             (4.13)
```

Thus `K` is irreducible and aperiodic (indeed strictly positive on its
support), regardless of zeros outside the support.  Its two-sided
stationary Markov shift is invertible and mixing.  Use the output
`z(v)=v(0)`.

Let

```text
H=max_(g in F)alpha(g)-min_(g in F)alpha(g).
```

Couple (4.12) to deterministic cyclic motion by using an independent reset
coin at each transition.  After translating the smallest sampled time to
zero, the two output diagrams agree whenever no reset occurs in the next
`H` steps.  Hence their total-variation distance is at most

```text
1-(1-eta)^H <= eta H.                                  (4.14)
```

Choose `eta H<epsilon/3`.  Equations (4.10)--(4.14) prove (4.3), with room
to spare.  QED.

## 5. Exhaustion and one fixed ambient Koopman operator

Enumerate `G` and its positive cone, and let `F_m` exhaust `G`, always
containing zero and the first `m` enumerated elements.  Apply Theorem 4.1
with

```text
epsilon_m->0,       R_m->infinity,
E_m={first m nonzero ordered elements}.                (5.1)
```

It gives mixing finite-state Markov systems
`(Omega_m,S_m,P_m)`, observables `z_m`, and homomorphisms `alpha_m` such
that

```text
|alpha_m(g)|->infinity                  (g!=0),
sign alpha_m(g)=sign_order(g) eventually,
Law((z_m o S_m^(alpha_m(g)))_(g in F))->nu_F          (5.2)
```

for every fixed finite `F`.

Now take the countable product

```text
(Omega,P,T)=product_m (Omega_m,P_m,S_m).               (5.3)
```

Regard `z_m` as the observable on the `m`th factor.  Equation (5.2) is now
realized by powers of the **same** Koopman operator `U_T` in one fixed
standard probability space.

### Proposition 5.1 (the ambient product is mixing of all orders)

The transformation `T` in (5.3) is mixing of every finite order.

**Proof.**  Observables depending on finitely many product factors live in
a finite product of primitive finite-state Markov shifts.  Cylinder
correlations in each factor split at pairwise-diverging gaps by the
primitive transition matrix limit, and hence the finite product is mixing
of every order.  For arbitrary unit-bounded observables, conditional
expectation onto the first `M` product factors converges in `L1`.  The
telescoping estimate (1.4) is uniform in every time tuple.  First let the
time differences diverge for the finite-factor approximants, then let
`M->infinity`.  QED.

Consequently, Theorem 4.1 is not secretly exploiting a residual cyclic
eigenvalue or a nonmixing ambient product.  What moves in (5.2) is exactly
the observation window `z_m`.

## 6. Stress tests

### 6.1 Ledrappier/XOR

Let `G=Z^2` and let `nu_L` be Haar measure on

```text
x_g x_(g+e_1) x_(g+e_2)=1,          x_g in {+-1}.      (6.1)
```

Distinct sites are pairwise independent, every primitive line is iid, and
the elementary triangle has top moment one.  Give `Z^2` any total order,
for instance a lexicographic order.  Theorem 4.1 produces order-compatible,
arbitrarily separated cyclic samples in primitive finite-state mixing
chains whose triangle moment tends to one.  Proposition 5.1 puts all these
models in powers of one fixed all-orders-mixing `T`, with moving signs.

Thus Ledrappier satisfies all order, adjoint, positive-matrix, and finite
same-index cyclic tests derived above.  This does **not** claim that it is a
fixed-observable tangent of one mixing `Z`-automorphism.

### 6.2 General tensor-simplex and hard codes

For `d=r-1`, the Haar algebraic field defined by

```text
1+u_1+...+u_d                                           (6.2)
```

has a full `r`-bit parity constraint on
`{0,e_1,...,e_d}` and product law on every proper subcell.  Theorem 4.1
applies without using algebraicity.  It therefore applies equally to hard
tensor codes, finite-depth secret-sharing fields, and their noisy soft
versions.  Any objection based only on a finite list of affine diagrams is
met by primitive mixing cyclic models.

### 6.3 Gaussian systems

If the entire tangent field and the chosen observables are jointly
Gaussian, pairwise independence already implies joint independence, so no
higher Gaussian cumulant survives.  This is a genuine special-class
positive fact.  It does not apply to nonlinear observables of a Gaussian
system, and it supplies no restriction on an arbitrary probability
algebra.  The ordered cyclic identities in Sections 2--3 themselves are
shared by the non-Gaussian XOR fields.

### 6.4 Lexicographic and superlacunary rows

For a reverse lexicographic order one may take explicitly

```text
alpha_m(g)=Q_m sum_(i=1)^k B_m^(i-1)g_i,
Q_m,B_m->infinity.                                    (6.3)
```

For every fixed nonzero `g`, the highest nonzero coordinate determines the
eventual sign and the modulus diverges.  No bounded nonzero fixed linear
combination remains.  Formula (6.3) includes signed coordinates and can be
made superlacunary from row to row.  Hence lex/superlacunary thinning does
not strengthen the finite tangent identities.

## 7. The fixed-observable barrier, quantified

In the model (5.3), the target field may be chosen to have centered fair
sign marginals.  The construction preserves the one-site marginal
exactly: carries affect only joint diagrams, while cyclic averaging and
the reset kernel preserve `Pi_hat`.  Thus the `z_m` may be centered unit
vectors on mutually independent factors.  They form an orthonormal
sequence in `L2(P)`.  For every fixed `h in L2(P)`, Bessel's inequality (or
finite-factor martingale approximation) gives

```text
<z_m,h>->0,
||z_m-h||_2^2 -> 1+||h||_2^2.                         (7.1)
```

So the moving witnesses have no strongly convergent fixed representative.

If one tries a linear encoding

```text
f=sum_m c_m z_m in L2,
```

then `sum |c_m|^2<infinity`, hence `c_m->0`; the contribution in which all
`r` roles use the `m`th hard cell is weighted by `c_m^r` and vanishes.  A
bounded linear encoding is even more restrictive.  For disjoint marker
events `M_m`, boundedness makes the contribution of the `m`th marked cell
at most `P(M_m)`, and disjointness forces `P(M_m)->0`.

Nonlinear encodings do not evade this conclusion in the product model.
For a fixed bounded `f` let

```text
f^(M)=E[f | first M factors].                          (7.2)
```

Then `||f-f^(M)||_1->0`.  Every finite-factor system is mixing of all
orders, and (1.4) controls the replacement uniformly in arbitrary moving
times.  Therefore every fixed bounded observable of (5.3) has product
correlations along all pairwise-separated tuples.  This is a direct proof,
not an invocation of the conjecture.

The distinction is therefore exact:

```text
actual bad tangent:     one fixed T, fixed observables, moving powers;
local-universal stress: one fixed T, moving observables, moving powers.  (7.3)
```

Turning the second line into the first while retaining a nonzero top
coefficient would itself construct a multiple-mixing counterexample, and
Proposition 5.1 proves that the present product construction cannot do so.

## 8. Approach registry ledger

### Proposed mechanism

Use the one-dimensional order inherited from all fixed linear forms, plus
the fact that every finite tangent diagram factors through powers of the
same Koopman operator, to exclude higher-rank parity fields.

### Strongest proved lemmas

1. The bounded forms, including the internal integer coordinate, are
   exactly `L x Z`; `L` is primitive and has the exact graph cocycle
   (1.9)--(1.10).
2. The quotient `G=Z^k` has an induced total order determined by the
   stabilized signs of every nonzero fixed linear combination,
   Proposition 2.1.  All signed-time quantifiers are retained.
3. The tangent has commuting `G` and internal `Z` actions, pairwise product
   site algebras, least-order proper product marginals, and the exact
   fixed-Koopman moment formula (3.2).
4. Same-index group/adjoint identities and all finite polynomial positive
   matrices give the universal regular `Z^k` constraints, Proposition 3.2.
5. Every finite ordered stationary higher-rank diagram has an explicitly
   primitive mixing finite-state cyclic approximation at arbitrary physical
   separation, Theorem 4.1.
6. Every entire ordered stationary finite-alphabet field occurs through
   moving observables and moving powers of one fixed standard
   all-orders-mixing transformation, Proposition 5.1.

### Exact unresolved step and theorem strength

One needs a consequence of the **constant observable across all row
indices**, necessarily involving unboundedly many scales or a compactness
descent, which produces a lower-order fixed-observable witness.  Any
statement formulated only with finitely many tangent laws, the order,
positive matrices, adjoints, same-index cyclic words, or a fixed ambient
Koopman operator but moving witness vectors is refuted by Theorem 4.1 and
Section 5.

A conclusion which merely declares the selected `r`-cell product is the
original order-`r` assertion.  A useful new lemma would be weaker in its
conclusion but would have to exploit cross-scale constancy in a way that
survives arbitrary slow mixing.  The product stress shows why a changing
factor cannot be silently replaced by a fixed observable.

### Concrete examples tested

* rank-one quotient and homothetic configurations;
* arbitrary total orders on `Z^k`, including lexicographic and dense orders;
* signed and superlacunary rows;
* Ledrappier/XOR and general tensor-simplex fields;
* hard and noisy finite-alphabet codes;
* Gaussian fields;
* periodic cyclic models with their root-of-unity factor removed by the
  primitive reset kernel;
* countable products and linear, marker, martingale, and nonlinear attempts
  to fix the moving observable.

### Remaining adversarial objection

The actual tangent uses the same measurable functions at every stage.  The
universal construction changes the finite-state memory and hence changes
the factor observable with the stage.  All finite and operator-level
cyclic identities are locally universal; the only untested datum is the
global compatibility of one constant observation window across the whole
sequence.  No order or positive-definite identity derived here converts
that compatibility into a lower-order correlation.

**Status:** completed ordered extraction, cyclic/PSD audit, primitive local
universality theorem, same-ambient-product stress, and fixed-observable
barrier.  Reopen this family only with a genuinely cross-scale
constant-observable identity, not with another finite cyclic, order, shear,
or positive-matrix constraint.
