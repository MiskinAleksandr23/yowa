# R-134: affine-limit fields, moving shears, and cyclic local models

## 0. Scope and verdict

Let `T` be an invertible mixing automorphism of a standard probability
space.  Start with a separated `r`-tuple, translate its first time to zero,
and put `d=r-1`.  This note extracts, simultaneously, the laws at **all
fixed integer affine forms** in the remaining `d` times.

There is a useful exact normal form.  After a subsequence, the fixed linear
forms which remain bounded form a primitive subgroup `L<=Z^d`, with a fixed
power-of-`T` graph cocycle on `L`.  Removing that cocycle gives a stationary
field on

```text
G=Z^d/L = Z^k,                  1<=k<=d,               (0.1)
```

whose finite-stage fields are

```text
Z_g^(m)=T^(alpha_m(g))x,        alpha_m:G -> Z,         (0.2)
```

where

```text
|alpha_m(g)| -> infinity for every fixed g!=0.         (0.3)
```

Distinct sites are therefore pairwise independent in the limit.  If `r`
is the least failed order, every set of fewer than `r` distinct sites is
product.  The original bad cell survives as `r` distinct sites of `G`.

This normal form supplies three exact pieces of provenance beyond an
arbitrary pairwise-independent joining:

1. every primitive line is an ordinary arithmetic-progression cluster of
   the **same** `T`;
2. every fixed lattice homomorphism, affine offset, or shear is functorial;
3. at stage `m` the field is fixed by the rank-`k-1` moving kernel
   `ker(alpha_m)` and, after a moving Smith shear, is literally a
   one-dimensional orbit field.

None of the corresponding static consequences forces the bad cell to be
product.  In particular:

* the Ledrappier Haar field has iid restriction to every primitive line;
* a fixed sequence of `SL_2(Z)` shears sends its law locally to the product
  field, so compactness/minimal-set selection can erase the bad cell;
* every prescribed finite collection of its affine/sheared diagrams can be
  approximated by orbit diagrams of an **invertible mixing finite-state
  Markov `Z`-automorphism**, with arbitrarily separated sampling powers.

The last assertion strengthens the usual finite-cycle approximation audit:
mixing at each finite approximant is not enough.  What it deliberately does
not provide is one fixed `T` and one fixed observable for all growing
diagrams.  That cross-stage constant-generator condition is exactly the
information lost by the affine-field limit.

The first true unresolved assertion in this family is therefore:

> Derive a closed, fixed-test identity from the fact that all maps
> `alpha_m` in (0.2) use powers of one fixed automorphism on one fixed
> probability algebra, an identity which is not shared by the Ledrappier
> field or its soft tensor-code variants, and which forces the selected bad
> cell to be product.

Saying merely that the selected cell is product is the original order-`r`
assertion.  Passing to a Smith shear depending on `m`, composing two Ellis
limits, or evaluating a decoder/test depending on `m` is not a proof of the
displayed assertion.  Sections 5--8 give exact exchange-of-limits audits.

## 1. Full affine extraction

Translate the tuple by `n_0^(m)` and write

```text
a_i(m)=n_i^(m)-n_0^(m),       1<=i<=d,
ell_m(v)=sum_(i=1)^d v_i a_i(m),       v in Z^d.       (1.1)
```

The separation assumption says

```text
|a_i(m)| -> infinity,
|a_i(m)-a_j(m)| -> infinity            (i!=j).         (1.2)
```

No sign or ordering of the times is assumed.

### Proposition 1.1 (simultaneous fixed-affine field)

After passage to a subsequence there are consistent laws `nu_F`, for every
finite `F subset Z^d`, such that

```text
nu_F = lim_m Law_mu((T^(ell_m(v))x)_(v in F)).         (1.3)
```

They define a law `nu` on `X^(Z^d)`.  If `Y_v` denotes the coordinate at
`v`, then:

```text
(Y_(v+u))_v  =_law (Y_v)_v                             (1.4)
(T Y_v)_v    =_law (Y_v)_v.                            (1.5)
```

The lattice shifts and the diagonal copy of `T` commute.  Moreover, for
every fixed finite list `(v_j,c_j)` and bounded measurable `f_j`,

```text
int product_j f_j(T^c_j Y_v_j) dnu
 = lim_m int product_j f_j(T^(ell_m(v_j)+c_j)x) dmu.   (1.6)
```

Thus constants in integer affine forms are included without adding a new
uncontrolled limit.

**Proof.**  Choose a countable subset of the unit ball of `L-infinity(mu)`
which is dense in `L1(mu)`, contains constants, and is closed under every
fixed power of `T`.  Diagonalize the integrals of every finite product of
functions from this set at every finite list of lattice sites.  Marginal
`L1` approximation is uniform over all joinings:

```text
|int product_j f_j - int product_j g_j|
 <= sum_j ||f_j-g_j||_1                               (1.7)
```

when all functions are bounded by one.  Hence the limiting cylinder
functional extends uniquely to consistent standard-Borel probability laws;
Kolmogorov extension gives `nu`.  Adding `u` to every site in (1.3) adds the
common time `ell_m(u)`, which is removed by invariance of `mu`.  Applying
`T` to every coordinate similarly adds one.  Closure of the determining
family under fixed powers gives (1.6).  This proof avoids any assumption
that a measurable graph of `T` is topologically closed.  QED.

### Proposition 1.2 (dichotomy for every fixed linear form)

The subsequence in Proposition 1.1 may simultaneously be chosen so that,
for every `v in Z^d`, exactly one of the following holds:

```text
ell_m(v)=c(v) eventually,       or
|ell_m(v)| -> infinity.                                 (1.8)
```

**Proof.**  Enumerate `Z^d`.  For one integer sequence, either it has a
bounded subsequence, from which an integer-constant subsequence may be
selected, or it has a subsequence tending to infinity in modulus.  Apply
this recursively and take the usual diagonal subsequence.  Every earlier
alternative is hereditary under further subsequences.  QED.

The phrase `fixed affine form` is essential: (1.8) says nothing about
vectors `v_m` whose coefficients depend on `m`.

## 2. The stabilized-relation subgroup and quotient normal form

Define

```text
L={v in Z^d : ell_m(v) is eventually constant}.       (2.1)
```

### Lemma 2.1 (primitive graph subgroup)

`L` is a primitive subgroup of `Z^d`, and the eventual value

```text
c:L -> Z,             c(v)=lim_m ell_m(v),             (2.2)
```

is a homomorphism.  For all `u,v`:

```text
u-v in L     => Y_u=T^(c(u-v))Y_v a.s.;               (2.3)
u-v notin L  => Law(Y_u,Y_v)=mu tensor mu.             (2.4)
```

Here the sign in (2.3) follows the convention `Y_v=T^(ell_m(v))x`.

**Proof.**  Eventual constants add and negate, so `L` is a subgroup and
`c` a homomorphism.  If `qv in L` for a nonzero integer `q`, then
`q ell_m(v)` is eventually constant.  Since `ell_m(v)` is integer-valued,
it too is eventually constant; hence `v in L`.  This is primitivity.
Equation (2.3) is an exact constant graph identity from some stage onward.
If `u-v notin L`, (1.8) and twofold mixing give (2.4), first on rectangles
and then on the whole product sigma-algebra.  QED.

By (1.2), none of `e_i` or `e_i-e_j` belongs to `L`.  Therefore the sites

```text
0,e_1,...,e_d                                           (2.5)
```

are in distinct `L`-cosets.  Also `rank(L)<=d-1`.

Since a primitive subgroup of a finitely generated free abelian group is a
direct summand, `G=Z^d/L` is free.  Extend `c` to a homomorphism
`c_tilde:Z^d -> Z`, and set

```text
Z_[v] = T^(-c_tilde(v))Y_v.                            (2.6)
```

This is well-defined on `G`: if `l in L`, (2.3) and
`c_tilde(l)=c(l)` give the same value.  Although the coordinate change
(2.6) conjugates a lattice shift to a shift followed by a fixed diagonal
power of `T`, invariances (1.4)--(1.5) imply separately that the quotient
law is invariant under the ordinary shifts of `G` and under diagonal `T`.

Choose a basis of `L`.  After deleting one finite prefix,

```text
q_m(v)=ell_m(v)-c_tilde(v)                              (2.7)
```

vanishes on all of `L`, and hence factors through a homomorphism

```text
alpha_m:G -> Z.                                        (2.8)
```

For every nonzero `g in G`,

```text
|alpha_m(g)| -> infinity.                              (2.9)
```

We have proved the promised normal form.

### Theorem 2.2 (relation-free quotient field)

Let `k=rank(G)`.  There is a stationary `G=Z^k` field `Z`, invariant under
diagonal `T`, such that

```text
Law((Z_g)_(g in F))
 = lim_m Law((T^(alpha_m(g))x)_(g in F))               (2.10)
```

for every finite `F`, with (2.9).  Every two distinct sites are independent.
The original `r`-cell becomes `r` distinct sites `g_0,...,g_(r-1)` of `G`,
with only fixed coordinate powers of `T` inserted; therefore its
nonproductness is unchanged.

If `r` was chosen as the least failed order, then for every
`s<r` and every `s` distinct sites `h_1,...,h_s in G`,

```text
Law(Z_h_1,...,Z_h_s)=mu^s.                             (2.11)
```

**Proof.**  Everything except (2.11) was proved above.  For distinct sites,
all pairwise differences of their stage times are
`alpha_m(h_i-h_j)` and tend to infinity by (2.9).  Mixing of every order
`s<r`, which is part of the least-failed-order hypothesis, gives (2.11).
QED.

### Rank-one warning

The quotient rank `k` may equal one.  Then, after choosing a generator,

```text
alpha_m(g)=h_m g,             |h_m| -> infinity,       (2.12)
```

and the bad cell is a fixed finite set of distinct integer multiples of
`h_m` (plus the already removed fixed coordinate powers).  Hence any shear
argument requiring `k>=2` misses an allowed branch.  Even the homothetic
triangle `(0,h_m,2h_m)` is within the unrestricted conjecture; it is not
settled by twofold mixing alone.

## 3. Primitive lines and fixed affine functoriality

### Proposition 3.1 (every line is an AP cluster of the same `T`)

Fix `g,u in G` with `u!=0`, distinct integers `j_1,...,j_s`, and bounded
measurable `f_1,...,f_s`.  Put `h_m=alpha_m(u)`.  Then

```text
int product_l f_l(Z_(g+j_l u)) dnu
 = lim_m int product_l f_l(T^(j_l h_m)x) dmu,          (3.1)
|h_m| -> infinity.                                    (3.2)
```

**Proof.**  At stage `m`, the common power `alpha_m(g)` is removed by
`T`-invariance of `mu`.  Then take the already extracted limit.  QED.

For `s=2`, (3.1) is product by mixing.  At a least failed order `r`, it is
product for `s<r`.  For `s=r`, claiming it is product would already include
the arithmetic-progression subcase of order-`r` mixing.  Thus a theorem
about two-coordinate spectra of each primitive subaction is insufficient.

For a homomorphism `A:Z^h -> G`, let `A^*nu` be the law of
`(Z_(Az))_(z in Z^h)`.  Then

```text
A^*nu = lim_m Law((T^(alpha_m(Az))x)_z),               (3.3)
(A B)^*nu = B^*(A^*nu).                                (3.4)
```

For an affine map `z |-> Az+g`, stationarity removes `g`.  Fixed internal
offsets are governed by (1.6).  These identities hold jointly for every
finite family of **fixed** maps because there are only countably many
integer matrices and cylinder tests.

### Fixed shears

For `A in GL_k(Z)`, the relabeling `A^*` is continuous in the cylinder
joining topology, and

```text
A^*nu = lim_m nu_(alpha_m A).                          (3.5)
```

There is no assertion that `A^*nu=nu`.  A shear changes the marked time
sequences from `alpha_m` to `alpha_m A`; it does not create a symmetry of
the limiting field.

## 4. Moving Smith shears and escaping stabilizers

Write `alpha_m` as an integer row vector and let

```text
delta_m=gcd(alpha_m(e_1),...,alpha_m(e_k)) >0.         (4.1)
```

Smith normal form supplies `B_m in SL_k(Z)` and a sign
`epsilon_m in {+-1}` such that

```text
alpha_m B_m(z)=epsilon_m delta_m z_1.                  (4.2)
```

For `k>=2` the sign can be absorbed by changing a zero column while
preserving determinant one.  For `k=1`, however, `SL_1(Z)={1}`, so the
explicit sign is necessary when `alpha_m(e_1)<0` (or one may reverse the
chosen generator using `GL_1(Z)`).

Consequently the relabeled stage field is exactly

```text
(B_m^*Z^(m))_z=T^(epsilon_m delta_m z_1)x.             (4.3)
```

it is constant in the other `k-1` directions.  Equivalently, the original
stage law is fixed by

```text
H_m={A in SL_k(Z): alpha_m A=alpha_m},                 (4.4)
```

and by translations from the primitive subgroup `ker(alpha_m)`.

This looks stronger than arbitrary `Z^k` stationarity, but the symmetry is
moving.  In the relation-free quotient, if one fixed matrix `A` belongs to
`H_m` eventually, then every column of `A-I` is a fixed vector killed by
`alpha_m` eventually.  By (2.9), `A=I`.  Thus

```text
liminf_m H_m={I}.                                      (4.5)
```

For `k=2`, if the primitive row proportional to `alpha_m` is `(a_m,b_m)`,
an explicit nontrivial stabilizer is generated by the unipotent matrix

```text
I + (b_m,-a_m)^t (a_m,b_m)
 = [[1+a_m b_m, b_m^2],[-a_m^2,1-a_m b_m]].           (4.6)
```

Its entries escape whenever the marked direction escapes.  Formula (4.6)
makes clear why no fixed local shear invariance follows.

### Exchange-of-limits rule

The safe statement is

```text
A fixed:       lim_m A^*nu_m = A^*(lim_m nu_m).        (4.7)
```

The moving statement

```text
lim_m B_m^*nu_m ?= lim_m B_m^*nu                      (4.8)
```

has no basis.  The test on the left of (4.8) is a fixed transverse
two-coordinate equality after normalization; before normalization it is a
test at a vector `k_m in ker(alpha_m)` whose location tends to infinity.
Weak cylinder convergence controls no such moving test.

## 5. Ledrappier stress: all lines iid and shears erase the defect

Let

```text
Omega_L={y in F_2^(Z^2):
         y_v+y_(v+e_1)+y_(v+e_2)=0 for all v},         (5.1)
```

with Haar measure `lambda_L`.  Its dual module is

```text
F_2[u^+-1,v^+-1]/(1+u+v).                             (5.2)
```

Every two distinct sites are independent, while the elementary triangle
has one exact XOR relation.

### Lemma 5.1 (iid on every lattice line)

For every nonzero `w=(p,q) in Z^2` and every `g`, the sequence

```text
(y_(g+n w))_(n in Z)                                  (5.3)
```

is iid Haar on `F_2`.

**Proof.**  A finite character relation on the line would give a nonzero
Laurent polynomial `Q` for which

```text
Q(u^p v^q) in (1+u+v).                                (5.4)
```

In the quotient, `v=1+u`, so (5.4) says
`Q(u^p(1+u)^q)=0` in `F_2(u)`.  The rational function
`u^p(1+u)^q` is nonconstant unless `p=q=0`; a nonconstant rational function
of the transcendental `u` is transcendental over `F_2`.  Hence no nonzero
`Q` vanishes.  Haar duality gives the full iid law.  QED.

Thus even the strongest possible conclusion for every primitive line does
not kill a two-dimensional bad triangle.

### Lemma 5.2 (a fixed shear sequence converges to product)

Let

```text
A_N(i,j)=(i+Nj,j),             A_N in SL_2(Z).         (5.5)
```

Then

```text
A_N^*lambda_L -> (Haar F_2)^(Z^2)                     (5.6)
```

in all finite-dimensional distributions.

**Proof.**  For a fixed nonzero Laurent polynomial
`C(u,v)=sum_j c_j(u)v^j`, its character expectation under
`A_N^*lambda_L` is one exactly when

```text
1+u+v divides C(u,u^N v),                             (5.7)
```

or, after putting `v=1+u`, when

```text
sum_j c_j(u) u^(Nj)(1+u)^j =0.                        (5.8)
```

Clear a fixed Laurent denominator.  For sufficiently large `N`, the degree
intervals belonging to the finitely many distinct `j` in (5.8) are
disjoint at their extreme terms, so the sum cannot vanish.  Therefore every
fixed nontrivial character has expectation zero eventually.  Character
convergence on each finite binary cube proves (5.6).  QED.

The product field is an `SL_2(Z)`-fixed point in the shear-orbit closure of
`lambda_L`.  Hence taking a minimal subset or an Ellis idempotent in the
shear orbit can select the product point and forget the original nonzero
triangle coefficient.  Compactness supplies no recurrence of that
coefficient at `lambda_L`.

### Internal diagonal dynamics

To include the exact diagonal copy of the original `T`, take independently
for every `t in Z` a Ledrappier field `y^(t)`, put

```text
X=(F_2)^Z,       mu=Haar,       T=shift,
Z_v=(y_v^(t))_(t in Z) in X.                           (5.9)
```

The resulting law on `X^(Z^2)` is invariant under lattice shifts and
diagonal `T`; every two sites are independent Bernoulli `T`-systems; every
lattice line is iid in the site variable; and

```text
Z_v+Z_(v+e_1)+Z_(v+e_2)=0                             (5.10)
```

coordinatewise.  It satisfies every static conclusion in Sections 1--3.
It is not an off-diagonal cluster of this Bernoulli `T`, which is mixing of
all orders.

## 6. Mixing cyclic approximation of every finite Ledrappier diagram

The next theorem is an adversarial local-realizability result.  Unlike a
finite-cycle approximation, every approximating `Z`-system is invertible
and mixing.

### Theorem 6.1 (mixing recurrence approximation)

Let `F subset Z^2` be finite, let `epsilon>0`, and let `R>0`.  There exist
integers `0<A<B` and an invertible mixing finite-state Markov shift
`(Sigma,sigma,mu_p)` with a binary coordinate `z_0` such that

```text
min_{v!=w in F}|ell(v)-ell(w)| > R,
ell(i,j)=Ai+Bj,                                        (6.1)
```

and

```text
d_TV(Law_mu_p((z_(ell(v)))_(v in F)),
     (lambda_L)_F) < epsilon.                          (6.2)
```

The same choice approximates any prescribed finite collection of fixed
lattice shears and lattice-translated diagrams: replace `F` by their finite
union.

**Proof.**  Put

```text
P(u,v)=1+u+v,          P_(A,B)(z)=1+z^A+z^B.           (6.3)
```

For a character polynomial `C` supported in `F`, Haar duality says its
expectation under `lambda_L` is one iff `P|C`.  In the quotient by `P`, set
`v=1+u`.  For the finitely many `C` supported in `F`, clear a common
denominator in the nonzero rational functions

```text
C(u,1+u).                                              (6.4)
```

Their resulting nonzero polynomial numerators have some common degree
bound `D`.

Choose `A>R` and then `B` so large that

```text
B>A D                                                   (6.5)
```

and so that `Bj` dominates `Ai` for every nonzero difference
`(i,j) in F-F` with `j!=0`.  This gives (6.1).  If `P` does not divide `C`,
then after substituting `u=z^A`, `v=z^B` and reducing by `P_(A,B)`, a unit
multiple of the character becomes the nonzero polynomial numerator from
(6.4), evaluated at `z^A`.  Its degree is below `B` by (6.5), so it cannot
be divisible by the degree-`B` polynomial `P_(A,B)`.  The converse follows
by substituting a factorization `C=PD`.  Hence, on the finite character
space supported in `F`,

```text
P|C iff P_(A,B)|C(z^A,z^B).                            (6.6)
```

Let `Omega_(A,B)` be the finite compact group of binary sequences obeying

```text
z_(t+B)=z_t+z_(t+A).                                  (6.7)
```

The initial word `(z_0,...,z_(B-1))` is arbitrary, so Haar measure on this
group is uniform on `F_2^B`; its character annihilator is exactly the
Laurent ideal `(P_(A,B))`.  Thus (6.6) proves that the deterministic Haar
law at the sampled sites in (6.1) is **exactly** `(lambda_L)_F`.

Now replace (6.7) by the noisy recurrence

```text
z_(t+B)=z_t+z_(t+A)+xi_t,                              (6.8)
```

where `xi_t` are iid Bernoulli(`p`) with `0<p<1`.  The `B`-bit state moves
by a companion shift-register transition.  For either value of `xi_t` the
state map is a permutation, so the uniform law on `F_2^B` is stationary.
The input at the newest bit is controllable.  More explicitly, if `L` is
the zero-noise linear state map and `e_(B-1)` is the input vector, then
`L^j e_(B-1)` equals `e_(B-1-j)` plus a combination of basis vectors with
larger index, for `0<=j<B`; this triangular family is a basis.  Hence the
finite Markov chain is irreducible.  The zero state has a self-loop when
`xi_t=0`, so it is aperiodic.  Its two-sided stationary shift is therefore
invertible and mixing.

As `p` decreases to zero, every fixed finite path law of (6.8) converges to
the stationary deterministic law (6.7); the stationary state law remains
uniform for all `p`.  Choose `p` small enough for (6.2).  QED.

For the elementary triangle this can be read without duality.  Under the
uniform stationary state, `z_0` and `z_A` are independent fair bits and

```text
z_0+z_A+z_B=xi_0.                                    (6.9)
```

Thus all three pair marginals are exactly product and the top sign
coefficient is `1-2p`, even though the Markov shift is mixing.  The system
depends on `(A,B,p)`; (6.9) at one fixed shape is not a separated sequence
inside one fixed system.

### Moving-kernel audit inside the theorem

The pullback field `z_(Ai+Bj)` at a deterministic stage is invariant under
the primitive kernel vector `(B/g,-A/g)`, `g=gcd(A,B)`.  These kernel
vectors escape every fixed window as `A,B` grow.  In the Ledrappier limit,
the two sites at any nonzero such vector are independent, whereas at the
corresponding cyclic stage they are equal.  This is an explicit moving test
on which convergence fails, and it is precisely the test made fixed by the
moving Smith shear in (4.2).

The noisy stages retain exact kernel periodicity of the pullback field; only
the one-dimensional recurrence constraint is softened.  Therefore replacing
finite cycles by mixing Markov chains does not license (4.8).

## 7. General-order tensor-simplex version

Let `d=r-1>=2` and consider the principal binary algebraic field with

```text
P(u_1,...,u_d)=1+u_1+...+u_d.                          (7.1)
```

At the cell `{0,e_1,...,e_d}` its Haar law has exactly the one displayed
`r`-bit parity relation; every proper marginal of that cell is product.
There is no two-site relation.  Indeed, in the quotient one has
`u_d=1+u_1+...+u_(d-1)`.  A monomial identity would say

```text
product_(i<d) u_i^q_i (1+sum_(i<d)u_i)^q_d=1;         (7.2)
```

the valuations at the distinct irreducibles `u_i` and
`1+sum_(i<d)u_i` force every `q_i=0`.  Also, a relation supported inside
the elementary simplex must be a scalar monomial multiple of `P`: Newton
polytopes add under multiplication, so its other factor has point Newton
polytope.  Such a multiple uses the full cell.  This proves the proper-cell
product assertion.  Tensoring independently over an internal temporal
coordinate gives an `X`-valued field with diagonal Bernoulli `T`, exactly
as in (5.9).

For completeness, the mixing approximation in Theorem 6.1 extends to every
fixed finite diagram.  Given a finite set of character polynomials:

1. eliminate `u_d` by
   `u_d=1+u_1+...+u_(d-1)` and clear the finitely many Laurent denominators;
2. choose positive `A_1,...,A_(d-1)` successively superincreasing, so
   Kronecker substitution sends every nonzero numerator in the finite list
   to a nonzero one-variable polynomial and makes all required site
   differences large;
3. choose `A_d` above all resulting degrees.

Then, on the selected finite character space,

```text
P|C iff 1+sum_i z^(A_i) divides C(z^A_1,...,z^A_d).   (7.3)
```

The deterministic recurrence

```text
z_(t+A_d)=z_t+sum_(i<d) z_(t+A_i)                     (7.4)
```

has a uniform `A_d`-bit state.  Adding one iid full-support binary innovation
to the right side makes the companion state chain irreducible and aperiodic,
while preserving the uniform stationary state.  Letting the innovation
probability tend to zero gives mixing cyclic approximants to the prescribed
finite tensor-simplex diagram.

This is only a finite-diagram theorem.  The recurrence length, the Markov
system, and the sampling homomorphism vary with the diagram.  A single fixed
mixing system with one fixed observable realizing all growing diagrams would
be a candidate failure of multiple mixing and is not constructed here.

## 8. Ellis composition and the exact limit-order obstruction

At every stage the powers satisfy the algebraic identities

```text
T^(alpha_m(g+h))=T^(alpha_m(g))T^(alpha_m(h)),
T^(-alpha_m(g))=(T^(alpha_m(g)))^-1.                  (8.1)
```

On `L2_0(mu)`, mixing gives

```text
U_T^(alpha_m(g)) -> 0 weakly             (g!=0).       (8.2)
```

Thus all nonzero directions have the same ordinary weak-operator limit.
The bad coefficient is not a matrix coefficient of a product of these weak
limits: it evaluates multiplication on a moving singular diagonal.

Likewise, an Ellis product is an iterated limit.  For two independently
indexed copies of the sequence, mixing may evaluate expressions of the form

```text
lim_m lim_l T^(alpha_m(g)+alpha_l(h)).                 (8.3)
```

The affine field records instead the same-index expression

```text
lim_m T^(alpha_m(g)+alpha_m(h))
 = lim_m T^(alpha_m(g+h)).                             (8.4)
```

No separate continuity theorem changes (8.3) into (8.4).  The Ledrappier
and noisy-recurrence models retain a top correlation exactly on such
same-index cells while every fixed two-point operator obeys (8.2).

The same warning applies to inverse pairs: (8.1) at each stage only gives a
same-index inverse identity.  Taking the weak limit first evaluates both
nonzero directions as the constant projection; evaluating a moving graph
test first can retain a singular cell.  No equality at a zero-mass diagonal
point follows from almost-everywhere Ellis compatibility.

## 9. Approach registry ledger

### Precise mechanism

Extract the full fixed-affine field, quotient all stabilized relations,
then try to use primitive-line restrictions, moving kernel stabilizers,
`SL_k(Z)` shears, recurrence/minimal sets, or Ellis composition to turn the
bad simplex into a product cell.

### Strongest proved lemmas

1. The quotient normal form (2.10) with pointwise escape (2.9), including
   exact graph relations and all fixed affine offsets.
2. Every primitive line is an AP cluster of the same `T`, (3.1).
3. Every finite stage is a moving Smith shear of a one-dimensional orbit
   field, (4.2)--(4.4), while no fixed nontrivial stabilizer survives.
4. Ledrappier has iid laws on every primitive line and has product in its
   fixed-shear orbit closure, Lemmas 5.1--5.2.
5. Every finite Ledrappier or tensor-simplex affine diagram has mixing
   finite-state cyclic approximants with arbitrary sampling separation,
   Theorem 6.1 and Section 7.

### First unresolved step and strength

One needs a fixed-test, cross-stage identity forced by the **constant**
generator `T`, not merely by stagewise cyclicity, and strong enough to kill
the selected top cell.  The finite-diagram approximation theorem proves
that no identity involving only finitely many affine laws plus stagewise
mixing can do this.  An identity whose conclusion is simply productness of
the bad cell is equivalent to the target at order `r`.  A genuinely useful
identity would be weaker in statement and would have to survive ordinary
fixed tests while distinguishing constant-generator provenance from the
mixing recurrence approximants.

### Concrete tests

* rank-one quotient and fixed homothetic configurations;
* the exact and noisy Ledrappier fields;
* the general binary tensor-simplex principal field;
* moving Smith kernels and their fixed-test/moving-test discrepancy;
* fixed shears tending to product;
* same-index versus iterated Ellis sums and inverses.

### Unanswered adversarial objection

All fixed affine, line, shear-functorial, graph-cocycle, diagonal-`T`,
pairwise-product, and least-order proper-face identities are static laws of
the limit field and are met by the algebraic stress models.  Moving-kernel
provenance is met locally by mixing cyclic recurrence models.  The only
feature not met is coherence of all stages inside one fixed probability
algebra under one fixed `T`; every attempted use of it above becomes a
moving-test or diagonal/iterated-limit exchange.

**Status:** the extraction, quotient, line, shear, stabilizer, Ledrappier,
mixing-approximation, general-order, signed-time, and exchange-of-limits
claims above are complete.  This approach family is blocked at the stated
constant-generator fixed-test lemma; reopen it only with a new identity of
that type, not by assuming moving shears or Ellis diagonal continuity.
