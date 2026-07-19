# R-617: divisible ultrapower bundles, coinduced rational roots, and the scalar-origin boundary

## 0. Verdict

Let `T` be mixing and suppose, at a least failed order `r>=3`, that one
signed pairwise-separated row has a nonzero limiting `r`-point correlation.
There are two exact divisible enlargements, and neither supplies an order
drop.

1. In the metric ultrapower, `*Z/Z` does **not** act pointwise on the
   constant algebra.  It canonically indexes translated copies of that
   algebra.  Distinct classes give independent pairs, and at a least failed
   order every proper collection of the marked copies is independent.  The
   standard subgroup `Z` acts inside each copy as `T`; it is not a kernel.
   A section of `*Z->*Z/Z` therefore gives a projective action with an
   integer, hence `T`-valued, two-cocycle.

2. The standard coinduction of `T` from `Z` to `Q` is completely explicit.
   On `Y=X^(Q/Z)`,

   ```text
   (S^g x)_c=T^(alpha(g,c))x_(c+g),
   alpha(g,c)=sigma(c)+g-sigma(c+g) in Z.              (0.1)
   ```

   It satisfies

   ```text
   S^n=(T^n)^(x(Q/Z)),       (S^(1/q))^q=S^1.          (0.2)
   ```

   The `Q`-action is mixing exactly when `T` is mixing.  For every finite
   order `k`, it is mixing of order `k` exactly when `T` is, and every
   nonzero rational time map `S^g` has exactly the same least failed order
   as `T`.

The exact rational-site moment formula is the decisive audit.  Roles are
partitioned by their classes modulo `Z`; different classes factor as
independent coinduced coordinates, while one class gives one ordinary
`T`-correlation.  For `q_i=a n_i/b`, the partition is precisely by
`n_i mod b`, and the within-class times are
`a(n_i-n_j)/b`.  Thus coinduction packages every residue compression in one
coherent action but imposes no relation between the different residue or
dilation coefficients.  In particular it adds no identity beyond the
elementary equivalence of multiple mixing for `T` and `T^b`.

Several exact stresses make the boundary sharp.

* A primitive finite-state renewal process is iid on every set of fewer
  than `r` sites but has a full-support noisy-parity law on one consecutive
  `r`-block.  Its coinduced `Q`-field is proper-face independent at every
  set of distinct rational sites, nonproduct at `{0,1,...,r-1}`, and product
  at every integer dilation `{0,q,...,(r-1)q}` with `|q|>1`.  Coherent roots
  do not propagate even this fixed-site coefficient.  The cell is fixed,
  not an escaping group configuration, so this is not a multiple-mixing
  counterexample.
* Every nonzero finite Laurent polynomial in `F_p[Q]` divides a binomial.
  Hence a proper finite-field algebraic `Q`-subshift has a periodic
  character and is not mixing.  This is a genuine rank-one special-class
  no-go, including repeated/nilpotent factors.
* Rank at least two reverses that conclusion.  A dilation-saturated ideal
  in `F_2[Q^s direct_sum Z]`, `s>=2`, gives a mixing algebraic action with
  coherent rational roots, an observable-fixing spatial dilation, proper
  simplex faces product, and a hard parity relation at **every** dyadic
  rational scale.  Independent noise makes the observed field full support
  with a constant soft top coefficient.  Thus even adding an honest affine
  self-similarity does not force product in an abstract higher-rank tangent.
* A finite nonmedial quasigroup gives a full-support soft pairwise-
  independent renewal cell and hence the same coinduced stress.  By
  contrast, an exact finite-quasigroup recurrence on one rational line is a
  finite reversible recurrence and is periodic, hence nonmixing.

The coinduced time-one graph cluster is the countable product `lambda^(Q/Z)`.
Finite coordinate permutations form a large ergodic **diagonal**
centralizer, but they are not homoclinic and the joining is not invariant
under a permutation in only one role.  Rational roots commute with time one
and likewise add no homoclinic motion.  This prevents an invalid promotion
of centralizer size to rolewise invariance.

The exact remaining datum is scalar cyclic provenance.  A genuine row is
represented at stage `m` by one homomorphism from its finite rational
direction lattice to `Z`, all roles use one fixed prelimit `T` and fixed
observables, and the kernels of those homomorphisms move with `m`.  Abstract
`Q^s` actions remember every static root, dilation, positivity, and origin
identity after the limit but forget that shared moving scalar map.  No
identity derived here recovers it.

---

## 1. The least-failed signed row

Choose centered bounded functions `f_0,...,f_(r-1)` and arbitrary signed
integer rows such that

```text
n_0(m)=0,
min_(i!=j)|n_i(m)-n_j(m)|->infinity,
c_m=int_X product_(i<r) f_i(T^(n_i(m))x)dmu(x)->c!=0. (1.1)
```

Common translation gives `n_0=0`; no ordering or positivity is assumed.
Least failure means that `T` mixes through order `r-1`.  Hence every proper
subrow in (1.1) converges to the product law.

Fix a nonprincipal ultrafilter and put

```text
H_i=[n_i(m)] in *Z.                                   (1.2)
```

All differences `H_i-H_j` are unlimited.  The metric probability-algebra
ultrapower, or equivalently its `L2` function ultrapower, retains (1.1)
exactly.

## 2. What `*Z/Z` actually does to the constant algebra

Let `Delta M` be the constant probability algebra in the ultrapower.  On
functions use

```text
calU_H[f_m]=[f_m o T^(h_m)],       H=[h_m].            (2.1)
```

Then `calU_H calU_K=calU_(H+K)` and, for standard `n`,

```text
calU_n Delta f=Delta(U_T^n f),     U_Tf=f o T.         (2.2)
```

Put

```text
A=*Z/Z.                                                (2.3)
```

Euclidean division shows that `A` is torsion-free and divisible.  Indeed,
for every standard `q`, the remainder of a hyperinteger modulo `q` is one
standard value on the ultrafilter, so `H=qK+a` and `[H]=q[K]` in `A`.
If `q[H]=0`, then `qH` is standard, whence `H` is standard.  Thus `A` is a
`Q`-vector space.

For `a=H+Z in A`, define the translated constant algebra

```text
calD_a=calU_H(Delta M).                                (2.4)
```

This is well-defined: replacing `H` by `H+n` only applies the standard
automorphism `T^n` inside `Delta M`.

### Theorem 2.1 (the constant-algebra bundle)

The family `(calD_a)_(a in A)` has the following properties.

1. `calU_K calD_a=calD_(a+[K])`.
2. If `a!=b`, then `calD_a` and `calD_b` are independent sigma-fields.
3. If `T` mixes through order `k`, every collection of at most `k` copies
   with distinct indices is jointly independent.
4. The quotient `A` acts canonically on the **index set** of the copies, but
   not pointwise on their fixed identifications with `M` unless `T` is
   trivial.

#### Proof

The first assertion is the group law.  If `a!=b`, a representative of
`a-b` is not standard.  A hyperinteger which is not standard leaves every
fixed finite interval on the ultrafilter; otherwise one of finitely many
bounded values would be selected.  For standard events `B,C`, twofold
mixing gives

```text
mu_omega(calU_H Delta B intersect calU_K Delta C)
 =lim_omega mu(T^(-h_m)B intersect T^(-k_m)C)
 =mu(B)mu(C).                                         (2.5)
```

A monotone-class argument gives independence of the complete translated
algebras.  The same argument with pairwise-separated representatives and
order-`k` mixing proves assertion 3.

For assertion 4, note that `H` and `H+n` represent the same element of `A`
but

```text
calU_(H+n)Delta f=calU_H Delta(U_T^n f).               (2.6)
```

They define the same target algebra, not the same pointwise identification.
Were `Z` a pointwise kernel, (2.2) would make every `T^n` act trivially.
QED.

Thus the phrase "the `*Z/Z` action on the constant algebra" must mean a
bundle or projective action.  Treating it as an ordinary action silently
erases the standard `T`-process inside every fiber.

### 2.2 The type-safe projective action

Let `a_i=H_i+Z`, let

```text
V=span_Q{a_0,...,a_(r-1)},
E={H in *Z:H+Z in V}.                                 (2.7)
```

Both groups are countable, and

```text
0 -> Z -> E -> V ->0.                                 (2.8)
```

The separable factor generated by `calU_H Delta M`, `H in E`, is invariant
under the genuine `E`-action.  Choose a section `s:V->E`, `s(0)=0`, and put

```text
J_v f=calU_(s(v))Delta f,
d(w,v)=s(w)+s(v)-s(w+v) in Z.                         (2.9)
```

Then the exact type-correct covariance is

```text
calU_(s(w))J_v f=J_(v+w)(U_T^(d(w,v))f).              (2.10)
```

The symmetric integer cocycle satisfies

```text
d(w,v)+d(w+v,z)=d(v,z)+d(w,v+z).                     (2.11)
```

Changing the section changes `d` by an integer coboundary.  A split section
makes `d=0`, but split examples already admit the higher-rank stresses in
Section 8.

For the moment functional

```text
M((v_i,f_i)_i)=int product_i J_(v_i)f_i,              (2.12)
```

the genuine simultaneous-translation identity is

```text
M((v_i,f_i)_i)
 =M((v_i+w,U_T^(d(w,v_i))f_i)_i).                    (2.13)
```

It is not `M(qv_i,f_i)=M(v_i,f_i)`.  Rational roots are identities of the
transformations, not of the nonlinear moment functional.

For the marked row, the `a_i` are distinct.  Theorem 2.1 makes every proper
family of `calD_(a_i)` independent, while (1.1) makes their full joining
nonproduct.  This is the exact pairwise-independent constant-algebra field
supplied by a hypothetical least failure.

## 3. The coinduced `Q`-action

Put

```text
C=Q/Z,
Y=X^C,       nu=mu^C,                                 (3.1)
```

and let `sigma:C->Q` take the representative in `[0,1)`.  Define

```text
alpha(g,c)=sigma(c)+g-sigma(c+g) in Z,
(S^g x)_c=T^(alpha(g,c))x_(c+g).                      (3.2)
```

For the representative `0<=c<1`, `alpha(g,c)=floor(c+g)`.  The identity

```text
alpha(g+h,c)=alpha(g,c)+alpha(h,c+g)                  (3.3)
```

gives `S^gS^h=S^(g+h)`, including negative `g,h`.  The maps preserve the
product probability.  A new section `sigma'(c)=sigma(c)+b(c)` changes
`alpha` by the coboundary `b(c)-b(c+g)` and is conjugated by the coordinate
gauge `x_c->T^(b(c))x_c`.

For `n in Z`, `c+n=c` and `alpha(n,c)=n`, so

```text
S^n=(T^n)^(xC).                                       (3.4)
```

In particular, `S^1` is a countable Cartesian power of `T`.  For every
`q>=1`,

```text
(S^(1/q))^q=S^1,
(S^(1/(qr)))^r=S^(1/q),                               (3.5)
```

with all roots commuting because they belong to one `Q`-action.

On each `q`-cycle of translation by `p/q` in `C`, a coordinate gauge turns
`S^(p/q)` into

```text
(x_0,...,x_(q-1)) |->
 (x_1,...,x_(q-1),T^p x_0).                           (3.6)
```

There are countably many such cycles.  Gauges chosen separately for
different denominators need not be compatible; the global cocycle (3.2),
not the block displays, is the coherent object.

### Theorem 3.1 (mixing and every fixed order)

Regard `Q` as discrete.

1. The `Q`-action `S` is mixing if and only if `T` is mixing.
2. For every finite `k>=2`, `S` is mixing of order `k` if and only if `T`
   is mixing of order `k`.
3. For every `g=p/q!=0` in lowest terms, the transformation `S^g` is mixing
   of order `k` if and only if `T` is mixing of order `k`.

#### Proof

For cylinder functions, a translated coordinate window either becomes
disjoint from the other windows, in which case product independence is
exact, or some coordinates collide.  Only finitely many fractional residues
of the translating parameters can cause a collision.  Along one such
residue, write `g_m=n_m+delta`; escape in the discrete group forces
`|n_m|->infinity`.  Every collided coordinate then contains an ordinary
`T`-correlation whose time differences are the corresponding differences
of the `n_m`, plus fixed carries.  Mixing, or order-`k` mixing, of `T`
makes it product.  Cylinder density completes sufficiency.  Necessity is
obtained by testing one coordinate along integer parameters.

For assertion 3,

```text
(S^(p/q))^q=S^p=(T^p)^(xC).                           (3.7)
```

Mixing of any fixed finite order is equivalent for a transformation and
each nonzero power.  It passes to countable Cartesian products and to
factors.  Equation (3.7) proves both directions.  QED.

Consequently, if `T` has least failed order `r`, every nonzero rational time
map has that same least failed order.  Coinduction is an invariance package,
not an order-improving extension.

## 4. Exact residue-class factorization

Let

```text
F_i(x)=f_i(x_0),       q_i in Q.                       (4.1)
```

Partition the roles by

```text
i~j  iff  q_i-q_j in Z.                               (4.2)
```

For each class `B`, choose an anchor `i_B`.  Independence of the product
coordinates and invariance under one common standard shift give the exact
formula

```text
int_Y product_i F_i o S^(q_i) dnu
 =product_B int_X product_(i in B)
     f_i o T^(q_i-q_(i_B)) dmu.                      (4.3)
```

All exponents on the right are integers.  Formula (4.3) is independent of
the section used in (3.2).

For

```text
q_i=a n_i/b,       gcd(a,b)=1,                        (4.4)
```

the classes in (4.2) are precisely the residue classes of the signed
integers `n_i mod b`, and within one class the exponents are

```text
a(n_i-n_(i_B))/b.                                    (4.5)
```

Thus:

* `b=1` recovers the original integer `T`-correlation exactly;
* several residues produce a product of lower-cardinality `T`-correlations;
* one residue gives exactly the usual compressed-power row.

At a least failed order, pass to a fixed residue partition for each fixed
`b`.  If there is more than one block, every block is proper and lower-order
mixing makes (4.3) converge to the product of the means.  If there is one
block, (4.5) is the elementary power-compression case.  This is not a new
cross-denominator restriction.

The root identity demonstrates the quantifier difference:

```text
(S^(1/q))^(q n_i)=S^(n_i)                             (4.6)
```

retains the old coefficient after multiplying iteration labels by `q`.
Using the same labels `n_i` under `S^(1/q)` invokes (4.3) and generally
splits the roles.  Transformation roots do not root moments.

### 4.1 Relation to the R-606 dilation catalogue

Apply coinduction to the one fixed R-606 system and lift its sign from
coordinate zero.  For every positive integer `s`,

```text
E_Y product_(i<r) F o (S^1)^(s n_i(m))
 =E_X product_(i<r) f o T^(s n_i(m)).                 (4.7)
```

Hence all separate positive dilation biases of R-606 coexist with one
countable coherent root action.  Equations (4.3)--(4.6) add no products,
inequalities, or common lower bound among those biases.  In particular,
coherent rational roots do not repair the scale-dependent `l1` loss in the
R-606 cyclic-root lift.

## 5. Finite windows, chaos tags, and the false centralizer shortcut

For finite coordinate sets `A,B subset C`, the joint law of

```text
(x_A,(S^g x)_B)                                      (5.1)
```

is a disjoint matching of ordinary two-point graph joinings of `T`.
Unmatched coordinates are independent, and a matched pair has the form

```text
(z,T^(alpha(g,b))z).                                  (5.2)
```

Distinct `b` cannot match the same `a`.  If `g=n+delta`, all base exponents
are `n` plus a carry in `{0,1}`.  Bare coinduction therefore never merges a
fixed pair of windows into one connected `r`-fold common-root cell.

The product-chaos decomposition makes the infinite-tag alternative exact:

```text
L2(Y)=direct_sum_(E finite subset C) calK_E,
calK_E=tensor_(c in E)L2_0(X).                        (5.3)
```

The Koopman map of `S^g` sends `calK_E` to `calK_(E+g)` and applies a tensor
of common-ray powers `U_T^(n+carry)` inside it.  If infinitely many rows are
put in pairwise distinct source and destination tag pairs, fixed `F,G in L2`
obey the Bessel bound

```text
sum_m |<F_(E_m+g_m),U_(g_m)G_(E_m)>|
 <=||F||_2||G||_2.                                   (5.4)
```

If only one tag family is distinct, the coefficients still tend to zero.
Reusing finitely many tags leaves only finitely many residues and the common
integer ray above.  General nonmonomial coordinate maps are not classified;
(5.4) is the exact coinduced-tag architecture ledger.

For the time-one action, every finite coordinate permutation commutes with
`S^1=(T)^C`.  The finite permutation group is ergodic on the product
coordinate space.  Nevertheless, if the `T` graph joinings along (1.1)
converge to `lambda`, then the `S^1` graph joinings converge to

```text
Lambda=lambda^C.                                      (5.5)
```

It is invariant under the same coordinate permutation in every role.  It
is not invariant under a permutation in only one role: move coordinate zero
of one centered witness to another product coordinate and its nonzero top
coefficient becomes zero.  Thus diagonal centralizer ergodicity does not
give rolewise invariance.

The permutations commute with `S^1`, so

```text
(S^1)^(-n)P(S^1)^n=P,                                 (5.6)
```

and a nontrivial one is not homoclinic.  Rational roots commute for the same
reason.  Finite-support coordinate actions from the two-sided homoclinic
group of `T` do embed in the `Q`-homoclinic group, but coinduction does not
manufacture them when the base group is trivial or nonergodic.

## 6. Dilation is a groupoid, not an automatic affine normalizer

For `a in Q^x`, put `H_a=aZ` and let `an in H_a` act on `X` as `T^n`.
Coinduce this action to `Q` on

```text
Y_a=X^(Q/aZ).                                         (6.1)
```

Multiplication by `a` is a bijection `Q/Z->Q/aZ` and gives a canonical
conjugacy

```text
J_a S^g J_a^(-1)=S_a^(ag).                            (6.2)
```

The systems on the two sides have different subgroup lattices.  Equation
(6.2) is a dilation-covariant **groupoid** of coinduced systems, not an
automorphism `D_a` of one `Y` satisfying

```text
D_a S^g D_a^(-1)=S^(ag).                              (6.3)
```

There is no canonical coordinate relabeling for (6.3).  Multiplication by a
nonintegral rational is not well-defined on `Q/Z`; multiplication by an
integer `|a|>1` is not injective, since `0` and `1/a` collide.  An internal
normalizer would additionally require coherent isomorphisms between
`T^C` and `(T^a)^C`, which coinduction does not provide.

Even if supplied separately, affine reads give only fixed-slope rows

```text
d_i(m)=a_i q_m+b_i,                                   (6.4)
```

not an arbitrary row such as `(0,m,m^2)`.  Section 8 gives a stronger
stress: an abstract higher-rank action can possess an actual spatial
dilation fixing the origin observable and still retain every pure-top
defect.

## 7. A full-support mixing `Q`-field separating all dilation biases

Fix `0<p<1` and `|rho|<=1`.  Concatenate iid blocks whose lengths are `r`
and `r+1`, with probabilities `p` and `1-p`.  Conditional on length `r`,
give the sign payload the law

```text
P(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_(j<r)x_j).                     (7.1)
```

Conditional on length `r+1`, use iid fair signs.  Take the stationary
random-origin renewal law.  The finite state consisting of block length,
payload, and age is irreducible; its possible return lengths `r,r+1` are
coprime, so its shift `T` is primitive and mixing of all orders.

Every set of fewer than `r` sites is iid fair.  Conditional on all renewal
boundaries, each block meets such a set in a proper subset of an `r`-payload
or in an iid payload; averaging preserves the product law.

The mean block length is

```text
bar L=r+1-p.                                          (7.2)
```

The window `{0,...,r-1}` contains one complete special block only when the
origin is the start of a length-`r` block, an event of stationary mass
`p/bar L`.  Every other boundary pattern gives zero centered product.
Therefore

```text
E X_0...X_(r-1)=beta:=rho p/(r+1-p).                  (7.3)
```

Coinduce this `T` to `Q` and let `F` be its time-zero sign in product
coordinate zero.  Formula (4.3) proves that every proper collection at
distinct rational sites is iid fair.  It also gives

```text
E product_(j=0)^(r-1) F o S^(qj)
 = beta,       q=1 or -1,
   0,          q in Z, |q|>1.                         (7.4)
```

For `|q|>1`, the selected sites have diameter greater than a block and no
one block contains all `r` sites; every block sees a proper subset.  For a
nonintegral rational `q`, (4.3) first splits the sites by cosets and gives
the corresponding product of lower-cardinality moments.

This one fixed, full-support, all-orders-mixing `Q`-field has coherent roots
and the common coordinate-origin read, yet its dilation profile is isolated.
It refutes every static moment-root or observable-free dilation identity.
It does not refute multiple mixing: (7.3) is one fixed finite cell, and the
`Q`-action is mixing of all orders along every escaping group configuration.

### 7.1 Soft nonmedial quasigroup stress

For a finite quasigroup `(K,*)`, let `U,V` be independent uniform elements.
The law of `(U,V,U*V)` has uniform product marginals on every pair.  In a
length-three block use

```text
(1-theta)Unif(K^3)+theta Law(U,V,U*V),                 (7.5)
```

and use iid uniform length-four blocks.  The same `3/4` renewal construction
and coinduction give a full-support mixing `Q`-field with a soft
pairwise-independent nonproduct consecutive triple.  Choosing a nonmedial
quasigroup shows that roots impose no medial or affine law on a soft cell.

The hard rank-one recurrence behaves differently.  If a stationary finite
field satisfies

```text
X_(t+2h)=X_t*X_(t+h)        for every t in Q,          (7.6)
```

then the pair state evolves by the permutation

```text
Phi(a,b)=(b,a*b).                                     (7.7)
```

Some finite power of `Phi` is the identity, so `X_(t+Ph)=X_t` for one
`P>0`.  A nondegenerate `h`-subaction is periodic and not mixing.  The same
state-permutation proof applies to every finite-window quasigroup recurrence.

## 8. Algebraic `Q` fields: a rank-one no-go and a saturated higher-rank stress

### Theorem 8.1 (every finite rank-one relation produces a period)

Let

```text
R_1=F_p[Q].                                           (8.1)
```

Every nonzero finite-support `f in R_1` divides a binomial
`u^q-1`, up to a Laurent monomial unit, for some `q in Q\{0}`.  Consequently
every nonzero ideal of `R_1` contains a nonzero binomial.

#### Proof

Clear the finitely many exponent denominators and remove the smallest
monomial.  With `v=u^(1/N)`, write

```text
f=u^a P(v),       P in F_p[v],       P(0)!=0.          (8.2)
```

Every root of `P` lies in the multiplicative group of a finite extension of
`F_p`, hence has finite order.  Choose `M`, coprime to `p`, divisible by all
those orders.  The square-free part of `P` divides `v^M-1`.  If the largest
irreducible multiplicity in `P` is `e_0`, choose `p^e>=e_0`.  Frobenius gives

```text
(v^M-1)^(p^e)=v^(M p^e)-1,                            (8.3)
```

which is divisible by `P`, including every repeated factor.  This proves
the claim with `q=M p^e/N`.  QED.

Let `X` be a proper closed shift-invariant subgroup of `F_p^Q`.  Its
annihilator is a nonzero ideal, hence contains `u^q-1`.  The corresponding
nonzero character is fixed by translation through `q`, so the Haar `Q`
action is not mixing.  If distinct coordinate characters are required to
be independent and nondegenerate, this period is impossible; the only Haar
field is the full Bernoulli product.  This theorem is restricted to
finite-field rank-one algebraic fields.  It does not classify arbitrary
probability `Q`-fields or moving asymptotic relations.

### Theorem 8.2 (dilation-saturated rational simplex stress)

Let `s=r-1>=2`,

```text
G=Q^s direct_sum Zc,
R=F_2[G],
g_n=1+sum_(i=1)^s u_i^(2^(-n)),
J=union_(n>=0) R g_n = union_(n>=0)(g_n),
M=R/J.                                                (8.4)
```

Here `(g_n)=R g_n` denotes the principal ideal, not the singleton
`{g_n}`.  These principal ideals are nested because
`g_(n+1)^2=g_n`; their union is a proper ideal.  Let `X=dual(M)` with Haar
probability and the translation `G`-action.
Then:

1. the `G`-action is mixing;
2. the coordinate sign `F=chi_[1]` satisfies

   ```text
   product_(i=0)^s F o S^(2^k e_i)=1
                         for every k in Z, e_0=0;      (8.5)
   ```

3. every proper family of the complete central `Zc` process-lines in (8.5)
   is independent;
4. exponent dilation by `2` on `Q^s`, fixing `c`, descends to an automorphism
   `D` of `X` such that

   ```text
   D F=F,       D S^v D^(-1)=S^(2v)                  (8.6)
   ```

   up to the harmless dual-action orientation.

#### Proof

Properness follows because membership in the nested union is membership in
one nonunit principal ideal.  Exponent dilation sends `g_(n+1)` to `g_n`
and sends `g_0` to `g_0^2`, so it preserves `J` in both directions.

If a nonzero character `[P]` were fixed by `h!=0`, then

```text
(z^h-1)P in J,                                        (8.7)
```

hence the left side belongs to `(g_N)` for some `N`.  Put all finite
supports in one ordinary Laurent UFD.  The Newton polytope of `g_N` is an
`s`-simplex.  It has no segment Minkowski summand, so `g_N` is coprime to
every binomial.  Equation (8.7) makes `g_N` divide `P`, contradicting
`P notin J`.  Trivial character stabilizers and character density prove
mixing.

For `k=-n<=0`, (8.5) is `g_n=0`; for `k>=0`, it is the Frobenius relation
`g_0^(2^k)=0`.  A character relation supported on a proper collection of
the simplex lines would, at some finite denominator level, be divisible by
one full-dimensional `g_N`; projecting its Newton polytope to `Q^s` makes
this impossible because the proper-face support has dimension at most
`s-1`.  Character orthogonality gives proper-line independence.  QED.

Tensor this action with an iid sign field `(B_g)` of mean `theta`, where
`|theta|<1`, and read

```text
H=F B_0.                                              (8.8)
```

The observed field has full finite support, remains fair and proper-face
independent, the dilation extends and fixes `H`, and every top moment in
(8.5) becomes the same soft value

```text
theta^(s+1).                                          (8.9)
```

This strengthens the R-284 stress by adding inward as well as outward
dyadic scales and an actual observable-fixing spatial dilation.  It is
still a higher-rank abstract tangent, not the diagonal constant-algebra
tangent of one scalar prelimit `T`.

### 8.3 Affine interpolation without mixing

Let `K=dual(Q_discrete)` and take Haar-independent `A,B in K`.  The field

```text
X_t=B+tA,             t in Q,                         (8.10)
```

is pairwise independent: the two-coordinate linear map has determinant
`t-s in Q^x`.  Every triple has its affine linear dependence, and the law
is invariant under the full rational affine group.  But translation fixes
the nonconstant slope `A`, so the action is not ergodic.  This is the sharp
reason affine interpolation alone cannot replace the mixing hypothesis.

## 9. What survives and what does not

The following implications are exact.

```text
least failed signed row of one T
 -> proper-independent *Z/Z bundle with a T-valued cocycle
 -> countable rational tangent factor with coherent roots.              (9.1)
```

Also, for every `T`,

```text
T
 -> CoInd_Z^Q(T),
S^1=T^(x(Q/Z)),
same mixing order for S and every nonzero S^g.         (9.2)
```

What does not follow is any of

```text
moment at v        = moment at v/q;
moment at v        = moment at qv;
root of action     = root of joining/channel;
diagonal centralizer invariance = one-role invariance;
dilation groupoid  = internal affine normalizer;
abstract Q^s origin = one fixed scalar prelimit origin.                 (9.3)
```

The renewal and saturated-algebraic stresses refute the first five as
abstract implications.  R-606's separate dilation biases therefore remain
separate after adjoining every coherent rational root.

For a genuine row, a finite rational direction lattice at stage `m` is sent
to integers by one scalar homomorphism

```text
ell_m(v)=sum_j v_j n_j(m).                             (9.4)
```

Its kernel and ordering change with `m`; every bounded rational diagram is
cyclic, but there need be no fixed binomial relation in the limit.  The
R-284/R-287 higher-rank stresses realize all static limiting identities and
even weak cyclic ultralifts, while their coordinate generator is not a
constant diagonal observable of one standard source.  Recovering (9.4)
together with the fixed prelimit observables is the exact unresolved
provenance theorem.  It is not supplied by roots, coinduction, dilation, or
affine symmetry.

## 10. Quantifier and checker audit

1. All original rows and all rational parameters may be negative.  Euclidean
   fractional parts and common translation make (3.2)--(4.5) sign-safe.
2. Distinct `*Z/Z` classes give independent **algebras**, not merely
   orthogonal centered functions.
3. The quotient action is not silently made pointwise; (2.10) retains its
   standard `T` gauge.
4. Order equivalence is proved for the full discrete `Q`-action and for each
   nonzero rational time map, not inferred from twofold mixing alone.
5. Formula (4.3) is stronger bookkeeping than a one-denominator residue
   argument, but its dynamical content on every residue block is exactly the
   elementary power theorem.
6. The renewal nonproduct cell is fixed.  It tests root identities but is
   not advertised as an escaping bad row.
7. The algebraic rank-one theorem assumes finite support and a finite base
   field.  Frobenius in (8.3) explicitly pays every repeated factor.
8. The higher-rank algebraic stress is used only to refute a tangent-action
   rigidity statement.  No scalar `Z` counterexample is inferred.
9. Dilation fixes the stress observable in Theorem 8.2; no hidden moving
   observable is used there.  What remains absent is diagonal scalar
   prelimit provenance.
10. The centralizer and homoclinic groups are kept distinct.

`verify_r617_divisible_qaction.py` checks the finite exact algebra used in
the report: cocycle/root identities, signed residue factorization, renewal
moments, one-role permutation failure, finite-field binomial divisibility
including multiplicities, quasigroup pair marginals, and the saturated
simplex/dilation relations.  It does not infer infinite mixing or an
ultrapower theorem from finite computation.
